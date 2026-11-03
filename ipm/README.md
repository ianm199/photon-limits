# ipm: tight interior point for the dense LDOS SDP

A primal-dual interior-point method (HKM direction, Mehrotra corrector) for the
pixel-level Shor relaxation. Each pixel constraint is one row and column, so the
Schur matrix comes from four products with K and one iteration costs about a
dozen n³ products whatever the constraint count. It is the ruler for the
few-constraint method, the route at low loss, and the first 3D route. Method,
results and the cost table: docs/l1-ldos-route.md.

## Public API

Command line, the stable surface:

    python ipm/ldos_ipm_gpu.py --spec S.json --g G.c128 --out RUN [--device gpu|cpu] [--eps 1e-10]
        [--mirror | --lowmem [--schur-host]] [--mp-gap 0.99] [--x0 1000 --s0 1000] [--dstall 1e-8]

It writes RUN/y.npy (SDPA convention; `certify dense-ldos` reads it), RUN/result.json
and RUN/trace.jsonl (one record per iteration). The spec and G come from builder/
(builder/README.md, "LDOS instances in three forms"). The options are listed in
docs/l1-ldos-route.md, "Solver options".

Python, for harnesses such as bench_worker.py and mirror_match.py:
`Backend(device)`, `Problem(be, G, E, g, chi, rho_vac, eps)`, `ToeplitzK(pr, G)` or
`DenseK(pr)`, `solve(pr, kop, ...)`, and `MirrorProblem(pr, kop)` with
`solve_mirror(prm, ...)`. `ldos_ipm.load_instance` and `ldos_ipm.sdpa_y` read a spec
and write the SDPA y.

## Files

| File | Role |
|---|---|
| ldos_ipm_gpu.py | The solver, on CuPy or NumPy through one code path |
| ldos_ipm.py | CPU reference of the same method, and the instance loader |
| sdpa_ipm.py | The same method on SDPA files (G1 mode converter) |
| mirror_match.py | Iterate-match of `--mirror` against the full solver (check.sh runs it) |
| bench_worker.py | Warm job queue on a GPU pod: timing and iterate-match jobs |
| gpu_pod.sh, sym_pod.sh, pod_run.sh | Runpod and AWS pod drivers |
| tests/ | Dense checks of the operators against numpy |
| specs/ | Dense-ldos specs of the certified cases |
| fft_bench.py, toeplitz_check.py, bench_gemm_precision.py, remap_kappa.py, design_check.py | Measurements behind docs/l1-ldos-route.md |
