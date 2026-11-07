# Zone optimizer

`zone_opt.py` implements feasible Newton path following with exact first and second
derivatives. It calls `zone_certify.build_instance(..., stream=True)` once, packs
the resulting **stored arrays** into compact host blocks, and streams one block to
the selected NumPy/SciPy or CuPy backend. It does not change either the certifier
or `schur_probe.py`. The default initialization is the existing shell solution.
`--lam` supplies a warm start; infeasible starts are repaired by **addition** of
`zone_certify.anchor_dir(inst)`.

Every accepted step passes full-matrix Cholesky on **every** `m`. There is no
eigenvalue cut, approximate barrier Hessian, quasi-Newton update, mixed precision,
or clipping of negative eigenvalues. Cholesky acceptance is floating-point
feasibility; the separate certifier remains responsible for a proved margin.

The default `--barrier-blocks adaptive` starts with the excited block, checks the
active blocks first during line search, and permanently adds an omitted block if
it prevents a trial step. That iteration stays at its old feasible multiplier
and recomputes the exact barrier derivatives with the enlarged set. **Unexcited
blocks have positive barrier weights when included**, although their objective
multiplicity is zero. `--barrier-blocks all` includes all blocks from the start.
Both modes check every block before accepting a point or reporting convergence.

The adaptive strategy can substantially reduce derivative work if only `m=0,1`
become active. It can also activate extra blocks conservatively. Its worst case
is the full barrier; the trace records the actual set. An optimum of the relaxed
problem that satisfies every omitted constraint is also an optimum of the full
problem. Thus the relaxed barrier gap is meaningful at an exactly centered,
fully feasible point; the finite numerical stopping test is not a rigorous gap
certificate.

## Derivatives and cost

Write `N=nrad`, `R=rzones`, `B=bands*number_of_weights`, `A=angular_dimension(m)`,
`n=A*N`, and `p=2*B*R`. There are 384 real multipliers for 4 bands, 16 radial
zones and `diag`; 8 bands, 32 radial zones and `sym` have **2560**, since `sym`
has five weights. The layout is the existing `[l1.ravel(), l2.ravel()]`, each
half shaped `(bands * weights, radial_zones)`.

For an active block the objective is

```text
F_t = D - t sum_active logdet Q_m.
```

Let `y=Q^-1 r`, `A_i=partial_i Q`, `b_i=partial_i r`, and `V_i=b_i-A_i y`.
The exact objective contributions are

```text
g_i    = mult/4 * Re(2 b_i^H y - y^H A_i y)
H_ij   = mult/2 * Re(V_i^H Q^-1 V_j).
```

Apply every zone to `y` and `U y` using angular products and radial masks.
Apply `U^H` in its small diagonal blocks. Whiten the resulting `n x p` matrix
`V` with one triangular solve, then form its Gram matrix. Cost per excited
block: `O(n^2 p + n p^2 + n N p + B A^2 N)` after Cholesky; working storage
`O(n p)`. In particular, no `p x n x n` derivative tensor is built.

For the log determinant, form

```text
X = Q^-1,  Y = U X,  W = U X U^H,
d_bi   = tr(O_b Y_ii),
T_bcij = tr(O_b Y_ij O_c   Y_ji),
V_bcij = tr(O_b W_ij O_c^H X_ji).
```

Here `i,j` label **cells**, and each matrix subblock is `A x A`. The conjugate
transpose on `O_c` in `V` matters: the stored overlaps are not assumed exactly
Hermitian. Sum cells into their radial zones, preserving the existing multiplier
ordering. The exact gradient is `[Re(d), Im(d)]` and the Hessian is

```text
1/2 [ Re(T+V)   Im(T-V) ]
    [ Im(T+V)   Re(V-T) ].
```

The implementation tiles the cell pairs, performs batched small matrix products,
and projects onto all angular weights with a matrix product. Zone aggregation
uses ordinary binary64 products, with no scatter-add atomics. `--tile-mib 128`
controls the main batched intermediates. The costs per active block are:

* Cholesky plus inverse: `O(n^3)`.
* `U X` and `U X U^H`: `O(n^2 N)`, exploiting the `3N` diagonal blocks in `U`.
* Barrier Hessian: `N^2 (4 B A^3 + 2 B^2 A^2)` complex multiply-adds, before any
  symmetry savings. This implementation processes all ordered cell pairs.
* Peak array storage: `O(n^2 + n p + N^2 B^2 + p^2 + tile_workspace)`.

Assembly itself is cheaper: form `(L1-iL2)` as `N` angular matrices and multiply
only the nonzero angular columns of `U`. This costs `O(B N A^2 + 3 n^2)` and
does not allocate dense `L`. Inactive blocks only need assembly, Cholesky and
the small eigenvalue diagnostic. Each trial in the line search repeats the
feasibility/value pass, without inverses or Hessians. The real `p x p` Newton
system is equilibrated, factored, and refined; its solve costs `O(p^3)` once per
iteration.

The barrier schedule multiplies `t` by 0.3 after
`decrement_squared / t <= 0.01` and a satisfactory Newton solve residual.
Convergence additionally requires `t * sum_active n_m <= gap_tol * max(1,D)`;
the default `gap_tol` is `1e-8`. At an exact center, this is the usual barrier
suboptimality scale. This follows the log-det path-following construction in
[Boyd and Vandenberghe, chapter 11](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf).
The result calls it `barrier_gap_scale`, not a certified gap. Limits, failed
centering and line-search stalls return a nonzero exit status and preserve
feasible checkpoints. A regularized step is identified by `newton_ridge`;
the trace also reports its residual against the original Newton system.

## Cost predictions, not H100 measurements

`--dry-plan` prints the arithmetic model without building an instance or loading
CuPy. One complex multiply-add is counted as eight real FLOPs. The estimates
below include one all-block Cholesky pass, active inverses and Hessians, objective
curvature and the multiplier solve. They exclude line-search retries, CPU
construction, transfers, eigen diagnostics and CUDA compilation.

| lmax | cells | bands / weights / rzones | TFLOP with active `{0,1}` | TFLOP, all barriers | modeled device GB including 8 GB runtime allowance |
|---:|---:|---|---:|---:|---:|
| 24 | 32 | 4 / diag / 16 | 0.67 | 2.18 | 9.0 |
| 24 | 64 | 4 / diag / 16 | 4.05 | 12.46 | 11.2 |
| 24 | 128 | 4 / diag / 16 | 27.06 | 79.90 | 19.8 |
| 48 | 64 | 8 / sym / 32 | 64.67 | 354.59 | 21.3 |
| 48 | 128 | 8 / sym / 32 | 366.91 | 1830.94 | 56.6 |

With an **assumed** effective 2–10 TFLOP/s across these FP64 kernels, the first
64/128-cell cases have arithmetic times of 0.4–2.0 / 2.7–13.5 seconds. A tentative
wall-time budget is **1–10 / 5–40 seconds per iteration** if the active set stays
small and backtracking is modest. The 32-cell H100 case should be well below
80 seconds per iteration under the same assumptions. These are predictions,
not measured performance or guarantees. Many small batched products may achieve
less throughput; use `seconds` in the trace to replace these estimates.

The richer `lmax=48`, 128-cell case is substantially more expensive: even with
only two barriers, 37–184 seconds of modeled arithmetic, plus 113 TFLOP for each
additional full Cholesky pass. Expect tens of seconds to minutes, not the
24-order case's timings. If many barriers activate, this all-dense formulation
will be slow. The device memory model is conservative for arrays but cannot
guarantee version-dependent cuSOLVER workspace. The CPU builder also needs dense
temporary `U/G` matrices; at the largest setting budget roughly 20 GB host RAM,
including the compact cache, rather than just the device input sizes.

## Pod validations, in order

Use a fresh `RUN_DIR` each time. The optimizer refuses existing optimizer
outputs. Commands below are pod jobs; choose CPU thread counts there. Local
validation during development used one thread and a 25-second timeout per run.
NumPy, SciPy and the existing SQP dependency Clarabel must be installed. The
GPU additionally needs a CUDA-compatible CuPy installation.

1. Run the requested independent comparison:

   ```sh
   RUN_DIR=runs/zone-opt-check python -B -I research/3d/zone_opt.py --check
   ```

   This first runs tiny dense-reference derivative and optimizer checks, then
   fixes `lmax=8,nrad=16,bands=4,diag,rzones=cell,source_lmax=64`. It builds one
   shared instance and shell start, runs the new solver and an independent
   `sphere_zones.zones_dual(method="sqp")` solve, cross-evaluates the new
   multiplier in the old objective, and writes `check.json`. Passing requires
   convergence, relative objective agreement `<=1e-6`, and cross-evaluation
   agreement `<=1e-9`. It exits 2 on a mismatch, including an SQP stall; it
   never replaces the SQP reference with the new solution. Timings exclude the
   common instance construction and shell start; both include their own
   feasibility repair. `--device gpu` repeats this gate
   with a GPU Newton solve and a CPU SQP reference, labeled in the configuration.

2. Solve and certify the 16-cell case:

   ```sh
   RUN_DIR=runs/zone-opt16 python -B -I research/3d/zone_opt.py --device gpu --lmax 24 --nrad 16 --rzones 16 --bands 4 --weights diag
   RUN_DIR=runs/zone-opt16-cert python -B -I research/3d/zone_certify.py --device gpu --stream --screen --lmax 24 --nrad 16 --rzones 16 --bands 4 --weights diag --lam runs/zone-opt16/lam.npy --backoff 0 1e-11 1e-10 3e-10 1e-9
   ```

   C16's `15.834058023491333` is the **certified, backed-off** value. The README
   attributes about `1.3e-6` of it to backoff. Consequently a more accurate raw
   optimum can be about `1.3e-6` *below* that target; compare the certificate at
   comparable backoff, as well as the raw objective. Do not treat that decrease
   alone as a failed absolute-`1e-6` comparison.

3. Re-optimize the 32-cell model with the same 16 radial zones:

   ```sh
   RUN_DIR=runs/zone-opt32 python -B -I research/3d/zone_opt.py --device gpu --lmax 24 --nrad 32 --rzones 16 --bands 4 --weights diag --lam runs/zone-opt16/lam.npy
   RUN_DIR=runs/zone-opt32-cert python -B -I research/3d/zone_certify.py --device gpu --stream --screen --lmax 24 --nrad 32 --rzones 16 --bands 4 --weights diag --lam runs/zone-opt32/lam.npy
   ```

   Compare to approximately `16.12`. `--rzones cell` at 32 cells is a different,
   richer multiplier space, and cannot load the 384-entry 16-zone vector
   directly. Keep `rzones=16` for this validation.

For 64 and 128 cells, change `--nrad` while keeping the same zones, and supply
the previous `lam.npy`. These runs really re-optimize the fine model. A new
`--weights sym --bands 8 --rzones 32` run can start from shells, or accept a
separately embedded multiplier with matching layout. The builder supports those
weights. **The current `zone_certify` CLI only permits `--weights diag`; its
owner must expose richer weights before using that CLI on a `sym` result.**
No existing certifier file was changed to work around that restriction.

## Backoffs, outputs and diagnostics

```sh
RUN_DIR=runs/zone-opt16-backoff python -B -I research/3d/zone_opt.py --device gpu --backoff-only --lmax 24 --nrad 16 --rzones 16 --lam runs/zone-opt16/lam.npy --backoff 0 1e-12 1e-11 1e-10
```

The default units are **absolute**: saved points are exactly the floating-point
operation `lam + t * anchor_dir(inst)`. `--backoff-units relative` instead uses
`t * ||Q_excited||_inf`, matching the current certifier's row-sum scaling. Every
record gives `anchor_t`, the actual multiplier of the anchor. Assembly of `Q0`
and its anchor derivative is shared over the entire list, one block at a time;
each point still needs its own Cholesky. No derivatives or optimization run.
`backoffs.json` maps indices to `lam-backoff-00.npy`, etc. Feed a saved backoff
point to the certifier with **`--backoff 0`** to avoid adding a second backoff.

Outputs are `lam.npy` (last central iterate), `lam-best.npy` (lowest floating
objective among accepted points), `lam-last.npy` (restart checkpoint),
`result.json`, `trace.jsonl`, and the backoff files. A failed/stopped run must not
be mistaken for convergence just because it wrote feasible multipliers.
Restart with `--lam .../lam-last.npy` and a new run directory.

One `case=iteration` JSON record describes the current iterate before its step,
including `D`, barrier `t`, decrement and its square, all block minimum-eigenvalue
estimates, active set, regularization, linear-solve residual, accepted trial `D`,
step length, and synchronized seconds for transfer, assembly, Cholesky,
objective, inverse/U products, barrier contractions, eigen diagnostics, Newton
system and line search. GPU pool high-water bytes are sampled at phase boundaries.

Default eigen diagnostics use four-vector inverse subspace iteration and report
a Ritz estimate and residual. They are **not certified lower bounds**, and a
small residual alone does not prove the lowest eigenpair was captured. Watch
`eigen_resolved`; increase `--eig-steps` or use `--eig-method exact` to compare.
Exact mode adds a dense eigensolve per block and can consume substantial GPU
workspace; it is mainly a small-case diagnostic. Infeasible backoffs report
`cholesky_failed` and a null minimum estimate, not a made-up eigenvalue.

Watch for a growing active set, repeated backtracking, high Newton residuals,
large ridge values, non-converged status, large eigen residuals, or memory use
beyond the model. Native FP64/complex128 and cuBLAS pedantic mode are selected;
CuPy Cholesky errors are enabled. The GPU path has not been run locally. Run
`python -B -I research/3d/test_zone_opt.py --device gpu` or the full GPU `--check`
before production. A passed optimizer check does not replace the certifier's
own GPU arithmetic gates.

Local evidence: independent dense gradients/Hessians, directional differences,
non-Hermitian overlaps, uneven radial groups, exact stored-instance assembly,
minimum eigenvalues, backoff files, infeasibility rejection, and adaptive versus
full-barrier convergence passed on CPU. The tiny `lmax=3,nrad=3,bands=2` case
converged to `6.4553745709`; its saved multiplier also passed the existing
certifier after backoff. The requested 8/16, C16, 32-cell and H100 validations
are deliberately left to the pods. A separate tiny `sym` run with two uneven
radial zones also converged, activating `m=0,1,2`.
