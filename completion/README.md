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
| field.py | Instance loader and the SDP operators in field coordinates (A, A*, Schur matrix), the SDPA y conversion |
| check_ops.py | Dense checks of every operator and factor against numpy on a small instance |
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
- Threads: numpy and scipy each load their own OpenBLAS, so the thread count
  doubles. Keep `OMP_NUM_THREADS` at or below half the cores.
