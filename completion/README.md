# completion: completion interior-point method in field coordinates

The HKM method of ipm/ldos_ipm.py with the primal X stored only on a chordal
extension E' of the design-field pattern (docs/sparse-ldos-ipm.md,
docs/ml-systems-tricks.md idea 2). Nothing n × n is formed. The dense objects
are the Schur matrix and column blocks of right-hand sides.

## Public API

    completion/run.sh completion/cipm.py --inst instances/field/NAME.json --out RUN --eps 1e-10 --x0 1000 --s0 1000
        [--device gpu --relax leaf --block 4096] [--time-limit S --resume]

It writes RUN/y.npy (SDPA convention; `certify sparse-ldos` with the instance's
.sparse-spec.json, or `dense-ldos`), y_best.npy (the best dual-feasible iterate, kept by
the primal guard), y_last.npy, result.json and trace.jsonl. Instances come from
builder/ldos_field.py.

Python: `field.load(path)` and `field.FieldProblem(meta, U, r, eps)` give the problem;
`chordal.Supernodal(cipm.field_pattern(pr), order, relax)` the chordal extension;
`cipm.CompletionIPM(pr, sym, block, device)` and `cipm.solve(ipm, ...)` the method.

## Files

| File | What it does |
|---|---|
| chordal.py | Symbolic analysis (metis order, postorder, supernodes, `--relax` amalgamation), the supernodal Cholesky of S, the max-determinant inverse factor of X̂, block solves, clique step lengths |
| amap.py | A and A* on E' data: one sparse matrix plus one dense boundary-block product |
| devops.py | The work that scales with n right-hand sides, on numpy or CuPy: block solves, Schur build, passes, Schur Cholesky, device factors |
| cipm.py | The solver: HKM with Mehrotra corrector, iterative refinement against the primal drift, primal guard, resume |
| field.py | Instance loader and the SDP operators in field coordinates (A, A*, Schur matrix), the SDPA y conversion; `FieldProblem.block` for one block of a symmetry-reduced problem |
| mirror.py | Even/odd blocks of a mirror-symmetric instance (odd L_cells), the map back to the full y, and dense checks of the reduction |
| check_ops.py | Dense checks of every operator and factor against numpy on a small instance |
| ooc_cholesky.py | Out-of-core tiled Cholesky and solves of the Schur matrix held in host memory (`--schur-ooc`), its time model and a Kac-matrix benchmark; docs/ooc-schur.md |
| check_ooc.py | CPU checks of ooc_cholesky.py with tiny tiles: random and saved Schur matrices, and the tiled build against the in-core build |
| worker.py | Warm worker for GPU pods: runs cipm.py jobs dropped into a queue directory |
| pod.sh, gpu_pod.sh | CPU pod (bounds_pod.sh) and Runpod GPU (runpod_pod.sh) launchers |

## Runs

    completion/run.sh completion/check_ops.py --inst instances/field/field-L1-imchi2.json [--relax leaf]
    completion/run.sh completion/cipm.py --inst instances/field/field-L1-imchi2.json \
        --eps 1e-10 --x0 1000 --s0 1000 --out RUN [--relax leaf] [--time-limit 100 --resume]
    certifier/bin/certify sparse-ldos --spec instances/field/field-L1-imchi2.sparse-spec.json --y RUN/y.npy

On a GPU pod: `gpu_pod.sh setup "<instances>"`, `gpu_pod.sh worker`, then
`gpu_pod.sh job TAG PREDICTED_S LIMIT_S <instance> --relax leaf --block 4096 ...`.
The 4λ instance is `builder/ldos_field.py --L-cells 160` plus
`builder/ldos_field_spec.py`; its binaries are gitignored.

## Testing a change: CPU, then a small GPU, then the H100

devops.py runs the same code on numpy and CuPy, so most changes can be checked
before an H100 is involved.

1. **CPU ($0).** check_ops.py and mirror.py's dense checks, then a 0.5λ and a
   21-cell `--mirror` solve that must reproduce the certified value (and the y
   sha256 when the change is meant to be exact).
2. **Small GPU (L4 g6.xlarge about $0.80/h, or a small Runpod card).** The same
   0.5λ and 21-cell solves with `--device gpu` catch CuPy-only behavior: batched
   linalg, complex sparse products, failed-Cholesky errors, raw cuSOLVER calls.
   Its timings do not predict the H100's for anything that trades launches for
   fp64 work. `--batch-solves` adds padding, gathers and explicit inverses to
   save launches: at 2λ mirror on an A10G (fp64 about 1/64 of fp32) it ran
   12.8 s per iteration against 9.0 plain, and on the CPU at 1λ 2.5 against 1.8,
   while on the H100 at 4λ the same solves ran 2.8× faster.
3. **H100, last and short.** fp64 throughput, launch-bound trade-offs like the
   one above, and memory fit at 4λ–7λ need it.

## Settings that matter

- `--refine 3` (default): refinement of dy against the exact operator while the
  defect A(dX) − Rp exceeds 1e-3 × pinf. Without it the primal drifts once the
  Schur system degrades (0.5λ: pinf 0.4 at the end).
- `--pinf-guard 100` (default): past gap 1e-6, a 100× rise in pinf stops the run
  and y.npy is the best dual-feasible iterate.
- `--relax leaf` merges small supernodes across the elimination tree (1,724
  instead of 3,092 at 4λ, no larger cliques). Use it on the GPU, where each
  supernode costs kernel launches per block solve. `--relax wide` (414 at 4λ)
  also merges into the large cliques, and the method then crawls from gap
  about 3e-2 at 2λ and 4λ; do not use it.
- `--mirror` solves the even and odd blocks of a mirror-symmetric instance
  (builder/ldos_field.py `--source-row axis`, an odd cell count). It is on by
  default exactly for such instances; `--no-mirror` solves the full problem. U and
  r are mirror-averaged first (they are symmetric to about 2e-10, the roundoff of
  the exterior elimination). The blocks share y and the Schur matrix, which has
  2 N_orbits + 1 rows (about half). y.npy is the full dual and certifies against
  the full instance. `completion/run.sh completion/mirror.py --inst ...` runs the
  dense checks of the reduction.
- `--batch-solves` solves the small supernodes of each elimination-tree level
  together: padded batched products with the inverses of their diagonal blocks,
  and one sparse scatter of their updates. At 4λ that is 57 steps per sweep in
  place of 1,716. It also gathers every clique block straight from E' data for
  batched Cholesky and eigenvalue calls in the primal step length. Results move
  by about 1e-15 relative per solve.
- `--batch-factors` (with `--batch-solves`) builds the inverse factor of X̂ through
  the batch buckets, and `--device-lanczos` takes the dual step length by Lanczos
  with the device factor of S instead of CHOLMOD on the host. Both reproduce the
  default to roundoff. Both lost on the A10G (backoff 1.0 → 2.9 s, dual step
  0.8 → 1.9 s at 2λ mirror) and have not been timed on the H100, so they are off
  by default.
- `--inplace-schur` (GPU) factors the Schur matrix in place with cuSOLVER
  dpotrf/dpotrs. `cupy.linalg.cholesky` copies its input, which does not fit
  when the Schur matrix is over a third of the card (7λ with `--mirror`: 49.5 GB).
  There is no copy to retry on, so a failed factorization stops the run.
- `--block` sets how many right-hand-side columns each block solve carries. At 7λ
  with `--mirror --inplace-schur`, 4096 runs out of memory in the Schur build and
  2048 peaks at 78.8 GB of 80 (65 s per iteration on one H100); use 1536 or less
  for a full run.
- `--schur-ooc` keeps the Schur matrix in host memory as tiles of `--block`
  columns, lower triangle only (105 GB at 10λ with `--mirror`). The build writes
  each column slab to the host. The Cholesky is left-looking by super-panels as wide
  as `--ooc-device-gb` allows. The last super-panel, plus `--ooc-cache-gb` more, stays
  on the device for the solves. `--ooc-solve hybrid` applies the other panels with the
  host BLAS. Like `--inplace-schur`, a failed factorization stops the run. With tiny
  tiles, 0.5λ and 1λ certify on the CPU, and 0.5λ and the 21-cell mirror instance certify on
  an L4. It has not run at H100 sizes (docs/ooc-schur.md).
- Threads: numpy and scipy each load their own OpenBLAS, so the thread count
  doubles. Keep `OMP_NUM_THREADS` at or below half the cores.
