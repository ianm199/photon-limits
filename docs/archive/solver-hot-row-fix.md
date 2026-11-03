# solver-rs: split the hot SpMV row

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

The RunPod GPU benchmark (docs/archive/gpu-bench-runpod.md, commit 3224c7d) found one bottleneck. Fix it next, without stopping an in-flight run.

## Finding

On g1-modeconv-120x192 (n = 3201), `csr_spmv_warp_f64` takes 99.2% of kernel time, about 33 ms per call. Constraint row 3201 holds 5.1M of the 20.5M entries, and the kernel gives each row one warp. That single warp walks the whole row while the rest of the GPU idles. So time is set by memory latency inside that warp:

- The GPU is busy 93.5% of the window.
- There are 13 launches per inner iteration.
- Removing syncs gains under 1%.
- The derived bandwidth use is about 0.4%.

That's why the A100 and H100 run about 1.9× slower than the L40S, at 69–71 ms per inner iteration against 37.7 ms. It likely also explains why per-iteration cost grows as n^2.4: the row grows as n².

## Fix

Pick whichever is cleanest:

- Split long rows across warps or blocks: row-split CSR, merge-path, or a segmented reduction.
- Or pull dense rows out into a cuBLAS dot or GEMV path, and keep the rest as CSR.
- Or use cuSPARSE SpMV with a load-balanced algorithm.

## Proof

1. Micro-benchmark that kernel at n = 801 and n = 3201, before and after.
2. Falsifier: splitting the row must cut that kernel's time about 10×. If it doesn't, the diagnosis is wrong.
3. Repeat the 300 s L40S benchmark (`archive/gpu_bench/remote.sh`) and report ms per inner iteration before and after. Then rerun the A100 and H100, since the fix may make them worth it again.
4. Check whether solver-ldos has the same hot-row shape, likely in its normalization row.

## Result (solver-rs dc130be, AWS g6e.xlarge L40S, 2026-11-02)

The longest row is the objective row of 𝒜 (row 0), with 25% of all entries at every size: 321k at n = 801, 4.87M at 1560 px, 5.12M at n = 3201 (`solver-bench-gpu rows`). Every 𝒜ᵀ row has at most 4 entries. Rows longer than 8,192 entries are now cut into 1,024-entry segments, one warp each; one thread per row then sums its segments in a fixed order, so results stay deterministic. `SOLVER_GPU_SPLIT=0` restores the old kernel.

Micro-benchmark (`solver-bench-gpu sdpa --precision f64 --reps 30`, `runs/micro/`). The falsifier passes: 22–23× on the kernel. Device-vs-CPU relative difference is unchanged at 1e-15.

| n | rank | spmv_a before | spmv_a after | device per inner before → after |
|---|---|---|---|---|
| 801 | 41 | 1.18 ms | 0.053 ms | 1.86 → 0.73 ms |
| 3201 | 41 | 35.1 ms | 1.51 ms | 41.1 → 7.55 ms |
| 3201 | 81 | 35.1 ms | 1.51 ms | 45.5 → 12.0 ms |

300 s cold solve (`archive/gpu_bench/remote.sh solve 300`, runs/20261102T171055Z-… before, runs/20261102T171636Z-… after):

| | before | after |
|---|---|---|
| inner iterations in 300 s | 5,448 | 17,415 |
| median device ms per inner | 42.4 | 8.5 |
| median wall ms per inner | 51.9 | 18.4 |

Per inner iteration after the fix: host L-BFGS 5.7 ms, outer_product 3.9 ms, spmm_s 3.0 ms, spmv_a 1.5 ms, eig 2.3 ms (amortized). Wall time is now mostly host-side, so the A100 and H100 reruns will measure the host as much as the GPU. solver-ldos has no such row: its objective and normalization rows build in the same O(n·r) loop as the pixel rows, and the dense G·Z product, at O(n²·r), dominates.
