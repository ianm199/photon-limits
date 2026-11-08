# Zone optimizer

`zone_opt.py` implements feasible Newton path following with exact first and second
derivatives. It calls `zone_certify.build_instance(..., stream=True)` once, packs
the resulting **stored arrays** into compact host blocks, and streams one block to
the selected NumPy/SciPy or CuPy backend. It does not change either the certifier
or `schur_probe.py`. The default initialization is the existing shell solution.
`--warm-from LAM.npy` loads an ordinary full multiplier. Its default initial
anchor shift is zero; after any tying projection, an all-block Cholesky test
decides whether restoration is needed. If so, try increasing absolute shifts
`1e-14,1e-13,...,1e4` along `zone_certify.anchor_dir(inst)` until every block
passes. `case=start` records the shift and restored D. `--start-backoff` can
override this minimum. Shell/zero starts and the older `--lam` option retain
their default `1e-3` absolute shift. The default source order is explicitly resolved
and logged as `max(lmax+32,64)`, exactly as in the certifier. The old logged
`source_lmax: null` already meant that default; the 24-order pod run used 64.

`--band-smooth EPS` is passed unchanged to `zone_certify.build_instance`; EPS is
the angular transition half-width **in radians**, default zero. Use the same
value when certifying.

`--pole-iso` optimizes **in a reduced linear space** `lam = T p`, with a binary
expansion matrix T. In each radial zone, it identifies theta/theta with phi/phi
in both lambda halves, in the first and last bands (counted once for one band).
For four `diag` bands and 16 zones this gives **320 parameters instead of 384**.
Initial projection averages each pair: `p=(T^T T)^-1 T^T lam`. All subsequent
gradients and Hessians are `T^T g` and `T^T H T`: paired entries are **summed**,
not averaged. Unique gather/add operations implement the products in O(Z^2)
without a dense T or GPU scatter atomics. Newton solves, predictor tangents,
centrality tests and affine initialization all use these reduced derivatives.
There is no post-solve projection. The structured derivative kernels still form
the full Z-dimensional derivatives before reducing them; tying mainly reduces
the multiplier solve, not the dominant matrix factorizations/contractions.

The isotropic shell start already lies in range(T). The certifier's anchor also
lies there, so feasibility restoration preserves every tie. Every saved
`lam*.npy` expands back to the ordinary full layout, including checkpoints and
backoffs. `zone_certify` needs **no polar flag**. `iso` and `pol` weights already
obey these diagonal ties; their parameterization is unchanged. For `sym`, only
the requested diagonal pair is tied; the r/theta cross weights remain free.
The reported polar tail experiment used `diag`, and does not establish angular
regularity for those free cross weights.

Warm transfers keep **bands, band edges, weights, radial zones, R/d/chi** fixed;
they may change nrad, lmax and EPS. The `.npy` file has no model metadata: its
shape and finite real values are checked, but matching physical/layout settings
remain the caller's responsibility. Use `--rzones 16` throughout a 16→32→64→128
ladder. `--rzones cell` would change the vector size. No radial interpolation
or guessed embedding is performed. `--lam` and `--warm-from` are mutually
exclusive. `--backoff-only --pole-iso` requires an already tied input; it never
projects a supplied certificate silently.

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
`n=A*N`, and `p=2*B*R` for the full derivative kernels. There are 384 real multipliers for 4 bands, 16 radial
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
system (or the smaller reduced system) is equilibrated, factored, and refined;
each direction solve costs `O(p_free^3)`. Predictor transitions also solve for the tangent and for each trial's
decrement.

The initial barrier is `max(1,(D_start-1)/sum_active n_m)`, overridable with
`--barrier-start`. A feasible shell point is not a center, even at this larger
t. Initialization therefore follows an auxiliary objective:

```text
B(lam) = -sum_active logdet Q_m(lam)
c      = gradient(D + t0*B)(lam0) / t0
F_t,c  = D + t * (B - c.(lam-lam0)).
```

At `(lam0,t0)`, the auxiliary gradient is exactly zero. The affine term changes
neither D nor the Hessian nor feasibility. Differentiate the centered gradient
to get `dlam/dt = -H_t^-1 (g_bar-c)`. Propose a change in t along that tangent.
Evaluate the **new** exact gradient and Hessian, and require
`decrement_squared / new_t <= --predictor-tol` (default 0.25). Otherwise halve
the parameter change. The accepted derivatives are reused on the next
iteration. The last successful change and its measured decrement set the next
proposal, avoiding repeated rejected Hessian evaluations. `--barrier-factor`
(default 0.3) limits the largest proposed reduction; it is no longer an
unconditional jump. All predictor trials still check every block; an omitted
obstruction activates its barrier. During initialization, reset c at the old
feasible point to center the enlarged auxiliary objective; after initialization,
recenter the ordinary barrier objective.

At every centered auxiliary point, also compute the **original** decrement
using `g_D+t*g_bar` and the same Hessian. Once its squared decrement divided by
t is at most 0.25, remove the affine term completely and correct the original
barrier objective. `action=finish_initialization` records this transition.
Convergence is forbidden while the affine term is present. In particular,
the usual `t*sum_active n_m` gap scale is **not** an optimality estimate for the
auxiliary objective; `gap_scale_applicable=false` makes this explicit in the
trace. The final centrality and gap tests use the unmodified problem, restricted
to range(T) when polar tying is enabled. The same construction uses p, `T^T g`
and `T^T H T` throughout in that case.

Inner centering still requires `decrement_squared / t <= 0.01` and a
satisfactory Newton solve residual. Neither the centering test nor the final
gap tolerance has been weakened to escape the stall.
Convergence additionally requires `t * sum_active n_m <= gap_tol * max(1,D)`;
the default `gap_tol` is `1e-8`. At an exact center, this is the usual barrier
suboptimality scale. This follows the log-det path-following construction in
[Boyd and Vandenberghe, chapter 11](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf).
The result calls it `barrier_gap_scale`, not a certified gap. Limits, failed
centering and line-search stalls return a nonzero exit status and preserve
feasible checkpoints. A regularized step is identified by `newton_ridge`;
the trace also reports its residual against the original Newton system.

### Diagnosis of the November 7 stall

An accepted full Newton step need not be in the quadratic convergence region.
The relevant local scale for `D/t - sum logdet Q` is the decrement divided by
`sqrt(t)`, not the small absolute decrement printed by the original solver.
The old initialization used a nearly singular shell point and a tiny t. It
spent the entire 250-iteration check run outside the local neighborhood.

At its saved check iterate, using the actual active set `{1,2}` and
`t=0.002190365330033402`:

* The normalized decrement squared is 2.937, i.e. decrement/sqrt(t) = 1.714.
  The trace's late accepted full steps decrease F by about **1.34 times** the quadratic prediction,
  rather than a ratio approaching one. Along a 0.001-sized Newton step the
  ratio is 1.0000005.
* Central finite differences at that step size give a relative directional
  gradient error about `6e-7` and Hessian-vector error `3.4e-6`. The independent
  dense derivative tests also pass. No derivative factor was changed.
  The m=1 relative matrix step `L^-1 dQ L^-H` has eigenvalues from -0.589
  to 1.533: the full step changes the local matrix geometry substantially,
  although the multiplier step norm is only 0.00663.
* The Newton step is applied as solved, without projection or hidden scaling.
  All Q blocks are checked. The production plateau has no omitted-block
  obstruction; the check run eventually activates m=2 at iteration 121. At
  the final saved check point, a further full step does meet another block's
  wall, so the diagnostic reports infeasibility there and differences at
  smaller feasible step sizes.
* The diagonally equilibrated Hessian condition numbers are about `2.7e9`
  (check) and `7.3e13` (production saved iterate, active m=1). Check multipliers
  range from -1.017 to 3.209, production from -0.188 to 2.402. The principal
  conditioning problem is near-singular Q, rather than enormous multipliers.
  At production's tiny eigenvalue, very small finite-difference steps lose
  accuracy; reducing h indefinitely is not a useful test.

Adding a start margin alone, damping every step, and adding every block's
barrier alone did not cure the long initial centering phase. A larger initial
t plus a safeguarded tangent continuation solved the check in 164 iterations,
but a bounded production probe still plateaued at normalized decrement squared
near 3 through iteration 75. Thus the final fix also constructs an **exactly
centered auxiliary starting objective**, follows it, and removes its affine
term before reporting convergence. It does not rely on a fortunate initial t.
Fixed 0.3 reductions can also leave the local neighborhood, which is why the
predictor checks actual centrality and shortens the parameter change.

Reproduce the saved-iterate directional checks without SQP or Clarabel:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B -I research/3d/test_zone_opt.py --diagnose-lam runs/20261107T232102Z-x3d-zo-check/lam-last.npy
```

This uses the check model and prints a finite-difference sweep, model/actual
ratios, the equilibrated Hessian condition number, multiplier scales and block
eigenvalues. `--diagnose-t` and `--diagnose-blocks` must match the saved iterate;
their defaults match this particular pod checkpoint.

The CPU regression now converges in **76 recorded iterations, 83 derivative
evaluations and 39 barrier stages**, versus 250 iterations entirely at stage 0
in the saved pod run. D is `14.32689926863444`; independent certifier assembly
and RHS evaluation give the same floating-point value. The first center is at
iteration 0 of the auxiliary objective; the affine term is removed at iteration
67. Each stage took at most one correction step, including the return to the
original objective. Repeated local optimization times were 14–18 seconds on one thread;
this is not a controlled timing comparison against the pod. The full
`--check` still provides fresh Newton/SQP timings on the same machine.
The converged check multiplier also passed `zone_certify` on every block:
**14.326949457549844**, using its CPU relative backoff `1e-8`
(raw D `14.32689926863444`).

A production probe (`lmax=24,nrad=16,rzones=16,bands=4,diag,source_lmax=64`)
was deliberately stopped by its **170-second, single-thread job limit**.
It reached iteration 55 / barrier stage 27, with D about `14.93755`; it had
not finished initialization or optimization. Nevertheless its saved feasible
checkpoint passed the full CPU certifier on **all 25 blocks**, with relative
backoff `1e-8`: **14.937567872909495**. This is already a substantially better
certificate than C16's previous SQP value, not a claim of convergence or a new
certified optimum. The complete production solve remains a pod validation.

## Cost predictions, not H100 measurements

`--dry-plan` prints the arithmetic model without building an instance or loading
CuPy. One complex multiply-add is counted as eight real FLOPs. The plan reports
derivative evaluations **and predicted per-iteration wall times**, separately
for active sets `{1}`, `{0,1}`, `{0,1,2,3}`, and all blocks. The small six-variant
regression activates `{0,1,2,3}`, so budgeting only the excited block is optimistic.

At lmax 24, four `diag` bands, 16 radial zones, `--pole-iso`, tile 128 MiB:

| cells | largest block | device GB, including 8 GB runtime allowance | host build GB, including 2 GB allowance | derivative TFLOP, active `{0,1,2,3}` | predicted seconds / iteration, active `{0,1,2,3}` |
|---:|---:|---:|---:|---:|---:|
| 32 | 2336 | 9.04 | 2.41 | 1.13 | 0.6–3.2 |
| 64 | 4672 | 11.21 | 3.61 | 6.57 | 1.2–9.1 |
| 128 | 9344 | 19.76 | 8.39 | 42.77 | 5.2–48.7 |

These are **untested H100 predictions**, not timings or upper bounds. The
explicit assumptions are effective native FP64 throughput of 2–10 TFLOP/s,
an additional wall-time factor of 1–2 and 0.5–2 seconds of fixed overhead.
The amortized iteration model assumes a fresh center evaluation, one accepted
predictor evaluation and one cached correction/value scan over two recorded
iterations: one derivative plus half an all-block scan per iteration. The
derivative model includes all-block Cholesky, active inverses/contractions,
objective curvature, reduced solve and default four-vector inverse eigen
diagnostics. It excludes build, CUDA startup, backoff scans and extra retries.

With only `{0,1}` active, the 64/128 predictions are 1.0–6.6 / 3.6–33.2 s per
amortized iteration. With every barrier active, they are 1.8–15.0 / 8.9–86.1 s.
A **single** fresh predictor iteration with two trial Hessians costs about
three derivative evaluations: with four active blocks, budget 2.5–21.7 s at
64 cells and 13.3–130.3 s at 128. Repeated failures can cost more. The dry plan
exposes these scenarios rather than equating every iteration with one Hessian.

Peak device storage models full derivative arrays (384 multipliers), reduced
Newton arrays (320), at most one streamed m block, inverse/U products, cell
pair contractions, and workspace proportional to the actual `--tile-mib`.
Only compact l-diagonal U blocks, angular overlaps and source coefficients are
retained on the host between evaluations. Dense U/G builder temporaries are
included separately in the host model. There is no GPU cache of all dense m
blocks and no derivative tensor of size `Z*n*n`. Version-dependent cuSOLVER
workspace and allocator behavior remain unmeasured; configuration logs modeled
memory against actual free memory, and iterations log pool high-water bytes.

Run `--dry-plan` again for more bands/zones, `sym`, or lmax 48. Those can be much
more expensive; the above table applies only to the specified 24-order model.
`--eig-method exact` has extra cubic eigensolver time/workspace outside this
default diagnostic model. Use the GPU derivative tests first, then replace
the estimates with measured `seconds`, `predictor_trials`, active sets and
`derivative_evaluations`. Predictor work is charged once to `seconds.predictor_*`;
`derivatives_reused` marks the following cached iteration.

## Polar sweep and warm ladder

Local single-thread lmax 8, nrad 16, four `diag` bands, source order 64 results:

| EPS | unrestricted D | polar-tied D |
|---:|---:|---:|
| 0 | 14.32689926863444 | 14.960601531123002 |
| 0.05 | 14.325888297020647 | 14.960312206100621 |
| 0.1 | 14.322776833221894 | 14.959250259572773 |

All six converged, with 76 iterations unrestricted and 71 tied, in 11–13 seconds
per solve (excluding build). EPS 0.05 plus tying costs **+0.633413 (4.42%)**
against the sharp unrestricted check model. Smoothing alone slightly lowers
D here; most of the cost is the polar constraint. A provisional lmax 24
prediction is an increase of roughly **0.6–0.7**, extrapolating this small-model
experiment; the completed pod sweep must replace that prediction. Tying alone
can never improve the exact optimum on a fixed model, whereas smoothing changes
the model and has no such monotonicity guarantee. EPS 0.1 with tying is the
best local variant that also has the desired tail behavior. The tail probe is
evidence about decay, not a certificate for the reoptimized multiplier.
The EPS 0.05 tied check output passed the unchanged CPU certifier on all nine
blocks with relative backoff `1e-8`: **D_certified = 14.960363925364653**.

The tests cover independent dense reduced derivatives, finite differences,
the affine initialization in reduced coordinates, exact ties in every saved
checkpoint/backoff, a feasible full point whose projection leaves the PSD set,
anchor restoration, and a finer-grid warm solve with
matching zones and changed EPS. `--check --pole-iso` also reduces the independent
SQP model's angular/source coefficients, so both solvers optimize the same
restricted problem; its saved SQP multiplier is expanded to the normal layout.

A CLI warm transfer at lmax 8, EPS 0.1, polar tying, 16→32 cells and fixed 16
zones converged in **48 iterations / 49.2 seconds** on one thread, to
**D = 15.165092813641975**. The new grid initially failed m=1 Cholesky;
restoration used an absolute anchor shift `1e-4`, starting at D=16.5996436.
This is a floating-point optimization result, not a certificate or a comparison
against a cold 32-cell solve. The complete six-variant local sweep took less
than the allowed three minutes for its single-thread job; other jobs were also
capped at 170 seconds. No H100 or CuPy run was available locally.

Use Bash on the CPU pod. These are six independent optimizations, each followed
by a certifier call with matching EPS. Shell starts give a fair variant sweep.
The empty optimizer `--backoff` skips a redundant scan before certification.
Choose the pod's thread count; the example uses eight, not the local setting.

```bash
set -euo pipefail
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
sweep="runs/$(date -u +%Y%m%dT%H%M%SZ)-polar-sweep"
common=(--lmax 24 --rzones 16 --bands 4 --weights diag --source-lmax 64)
for eps in 0 0.05 0.1; do
  for pole in off on; do
    flags=(); if [[ "$pole" == on ]]; then flags=(--pole-iso); fi
    out="$sweep/e${eps}-p${pole}"
    RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device cpu \
      "${common[@]}" --nrad 16 --band-smooth "$eps" "${flags[@]}" --backoff
    mkdir -p "$out-cert"
    RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device cpu \
      --stream --screen "${common[@]}" --nrad 16 --band-smooth "$eps" --lam "$out/lam.npy"
  done
done
```

On the H100, select the better **certified smooth, tied** variant from the
production sweep. Set `sweep` to the copied CPU run directory; the command
below chooses the smaller certified bound between EPS 0.05 and 0.1 with tying.
Keep that EPS through the ladder. No builder or certifier polar option is required.

```bash
set -euo pipefail
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
sweep=runs/REPLACE-WITH-CPU-SWEEP
eps=$(python - "$sweep" <<'PY'
import json, sys
from pathlib import Path
candidates = []
for eps in ("0.05", "0.1"):
    path = Path(sys.argv[1]) / f"e{eps}-pon-cert/trace.jsonl"
    for line in path.read_text().splitlines():
        r = json.loads(line)
        if r.get("case") == "zone-certificate" and r.get("status") == "certified":
            candidates.append((r["D_certified"], eps))
if not candidates:
    sys.exit("No smooth polar-tied variant certified")
print(min(candidates)[1])
PY
)
common=(--lmax 24 --rzones 16 --bands 4 --weights diag --source-lmax 64)
python -B -I research/3d/test_zone_opt.py --device gpu
for n in 64 128; do
  python -B -I research/3d/zone_opt.py --dry-plan --device gpu \
    "${common[@]}" --nrad "$n" --band-smooth "$eps" --pole-iso
done
ladder="runs/$(date -u +%Y%m%dT%H%M%SZ)-polar-h100"
seed="$sweep/e${eps}-pon/lam.npy"
for n in 32 64 128; do
  out="$ladder/n$n"
  RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device gpu \
    "${common[@]}" --nrad "$n" --band-smooth "$eps" --pole-iso --warm-from "$seed" --backoff
  mkdir -p "$out-cert"
  RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device gpu \
    --stream --screen "${common[@]}" --nrad "$n" --band-smooth "$eps" --lam "$out/lam.npy"
  seed="$out/lam.npy"
done
```

Keep `status=converged`, completed affine initialization, normalized decrement,
Newton residual, active blocks and predictor trial counts in view. A warm start
is a starting point, not a guarantee of fewer iterations: a new grid or polar
projection can require a nontrivial anchor shift. Certificate results, rather
than raw optimized D, decide which variant and backoff to retain.

## Pod validations, in order

Use a fresh `RUN_DIR` each time. The optimizer refuses existing optimizer
outputs. Commands below are pod jobs; choose CPU thread counts there. Local
validation during this fix used one thread and a 170-second timeout per job.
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
   convergence, an objective no worse than SQP (relative tolerance `1e-6`), and
   cross-evaluation agreement `<=1e-9`. A better Newton point passes: the pod
   results already demonstrate that SQP can stall at a higher value. Both
   actual results and their difference remain in `check.json`. Timings exclude the
   common instance construction and shell start; both include their own
   feasibility repair. With `--pole-iso`, both optimize the same reduced space.
   `--device gpu` repeats this gate
   with a GPU Newton solve and a CPU SQP reference, labeled in the configuration.

   The independent CPU continuation regression does not require Clarabel:

   ```sh
   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B -I research/3d/test_zone_opt.py --check-case
   ```

   It runs the small derivative tests (including smooth bands), checks
   predictor centrality and reuse, solves the 8/16 case, requires fewer than
   120 iterations, verifies that the affine initialization is removed, and
   cross-evaluates with the certifier's own assembly/RHS.

2. Solve and certify the 16-cell case:

   ```sh
   RUN_DIR=runs/zone-opt16 python -B -I research/3d/zone_opt.py --device gpu --lmax 24 --nrad 16 --rzones 16 --bands 4 --weights diag
   RUN_DIR=runs/zone-opt16-cert python -B -I research/3d/zone_certify.py --device gpu --stream --screen --lmax 24 --nrad 16 --rzones 16 --bands 4 --weights diag --lam runs/zone-opt16/lam.npy --backoff 0 1e-11 1e-10 3e-10 1e-9
   ```

   C16's `15.834058023491333` is a previous **certified, backed-off SQP value**,
   not an optimum oracle. The bounded probe above already certifies a lower
   value on the same model. Compare certificates as well as raw D; do not
   reject a better certified result for failing equality with C16.

3. Re-optimize the 32-cell model with the same 16 radial zones:

   ```sh
   RUN_DIR=runs/zone-opt32 python -B -I research/3d/zone_opt.py --device gpu --lmax 24 --nrad 32 --rzones 16 --bands 4 --weights diag --warm-from runs/zone-opt16/lam.npy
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
`t * ||Q_excited||_inf`, matching the GPU certifier's row-sum scaling. The CPU
certifier currently uses `max(abs(eigenvalues(Q_excited)))`, so identical
relative numbers need not produce identical points across those CLIs. Every
record gives `anchor_t`, the actual multiplier of the anchor. Assembly of `Q0`
and its anchor derivative is shared over the entire list, one block at a time;
each point still needs its own Cholesky. No derivatives or optimization run.
`backoffs.json` maps indices to `lam-backoff-00.npy`, etc. Feed a saved backoff
point to the certifier with **`--backoff 0`** to avoid adding a second backoff.

Outputs are `lam.npy` (last central iterate), `lam-best.npy` (lowest floating
objective among accepted points), `lam-last.npy` (restart checkpoint),
`result.json`, `trace.jsonl`, and the backoff files. A failed/stopped run must not
be mistaken for convergence just because it wrote feasible multipliers.
Restart with `--warm-from .../lam-last.npy` and a new run directory. To resume an
already centered point at its old t, also use `--start-backoff 0
--barrier-start OLD_T`. A stalled, noncentral checkpoint usually benefits from
the new default initialization instead. The adaptive set is reconstructed and
can activate blocks again on restart.

One `case=iteration` JSON record describes the current iterate before its step,
including `D`, barrier `t`, decrement and its square, all block minimum-eigenvalue
estimates, active set, regularization, linear-solve residual, accepted trial `D`,
step length, normalized decrement, quadratic predicted/actual decrease,
multiplier/step scales, predictor trials and accepted parameter ratio, and
synchronized seconds for transfer, assembly, Cholesky,
objective, inverse/U products, barrier contractions, eigen diagnostics, Newton
system and line search. During initialization, `F` and `gradient_inf` refer to
the auxiliary objective; `unshifted_F`, `original_gradient_inf`, and
`original_normalized_decrement_squared` report the original barrier problem.
`initialization_homotopy` and `initialization_reset` identify the temporary
affine term and its resets. GPU pool high-water bytes are sampled at phase boundaries.
`case=parameterization` records full/free dimensions, tied-pair count and
projection infinity norm. `case=start` records the anchor shift, feasibility
trial count and first failing block. With tying, `gradient_coordinates=reduced`
identifies the coordinates used for both gradient norms and the Newton decrement.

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
own GPU arithmetic gates. Watch normalized centrality and F within a fixed-t
stage (with the same affine term), rather than requiring
D to decrease on every step or comparing F across different t values.

Local evidence: independent dense gradients/Hessians, directional differences,
non-Hermitian overlaps, uneven radial groups, exact stored-instance assembly,
minimum eigenvalues, backoff files, infeasibility rejection, and adaptive versus
full-barrier convergence passed on CPU. The tiny `lmax=3,nrad=3,bands=2` case
converged to `6.4553745709`; its saved multiplier also passed the existing
certifier after backoff. The full SQP timing comparison requires Clarabel,
which is absent locally; C16, 32-cell and H100 convergence/certification remain
pod validations. A separate tiny `sym` run with two uneven
radial zones also converged, activating `m=0,1,2`.
