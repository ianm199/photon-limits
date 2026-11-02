# solver-rs: split the hot SpMV row

The RunPod GPU benchmark (docs/gpu-bench-runpod.md, commit 3224c7d) found one bottleneck. Fix it next, without stopping an in-flight run.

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
3. Repeat the 300 s L40S benchmark (`pod/gpu_bench/remote.sh`) and report ms per inner iteration before and after. Then rerun the A100 and H100, since the fix may make them worth it again.
4. Check whether solver-ldos has the same hot-row shape, likely in its normalization row.
