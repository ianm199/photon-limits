# solver-rs inner step on L40S, A100 and H100 (Runpod)

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md). GPU choice for the current solvers: docs/l1-ldos-route.md and docs/gcd-fast.md.

2026-11-02. solver-rs 188ffb2, f64, instance g1-modeconv-120x192 (n = 3201,
20.5M entries, sha256 84904720…). Question: are faster GPUs worth paying for, or
is the code the lever?

**Answer: the code.** The A100 and H100 run the inner step about 1.9× slower
than the L40S. One CUDA warp does 98% of the work on every GPU. It walks a
single constraint row that holds 5.1M of the 20.5M entries.

## Numbers

The same cold solve ran on each GPU, with the G5a flags and no certifier:
`solver-solve --gpu --precision f64 --timed --row-scaling --max-outer 400
--patience 40 --tol 1e-9 --time-limit 300`. The time limit is checked once
per outer iteration, so the runs stopped between 309 and 322 s. The medians
cover the outer iterations with at least 100 inner iterations (outer 12, 14
and 20 onward). The outers before that do little or no inner work. The device
time is the sum of the operator kernels in `timing.jsonl`, timed on the host
with a sync after every kernel. Wall time is `iter_ns`.

| GPU | $/hr | Outer / inner done | Device ms per inner (median) | Wall ms per inner (median) | Speedup vs L40S (device / wall) | $ per 1,000 inner |
|---|---:|---:|---:|---:|---:|---:|
| L40S | 1.09 | 25 / 6,821 | 37.7 | 44.2 | 1.00 / 1.00 | 0.013 |
| A100 SXM4 80GB | 1.79 | 22 / 3,566 | 71.0 | 80.2 | 0.53 / 0.55 | 0.040 |
| H100 SXM (80GB HBM3) | 3.99 | 23 / 3,938 | 69.1 | 77.7 | 0.55 / 0.57 | 0.086 |

- The cost column uses wall time at the on-demand price.
- The trajectories match. The three runs had identical inner counts through
  outer 10, and the matched steady outers (12, 14, 20-22) have the same ranks.
  Each GPU's per-outer cost stays within 6% of its median across ranks 43 to 66.
- The fixed-rank bench agrees. `solver-bench-gpu sdpa --precision f64 --reps
  30` runs one inner step: two A applies and one S apply. At rank 51 it takes
  37.3 ms on the L40S, 70.0 ms on the A100 and 67.7 ms on the H100. At rank 81
  it takes 40.2, 70.8 and 68.1 ms.
- Per-kernel costs per inner iteration on L40S / A100 / H100:
  - spmv_a: 32.1 / 69.1 / 67.8 ms.
  - outer_product (cuBLAS gemm): 2.82 / 0.61 / 0.30 ms.
  - spmm_s: 1.81 / 0.40 / 0.25 ms.
  - Host L-BFGS: 3.9 / 4.9 / 4.7 ms.
- On the A100, only the SXM4 had stock. The 80GB PCIe was out.
- This Runpod L40S beat the AWS L40S figure of 45.8 ms in
  g5a-stanford-scaling.md. That run used an older commit at rank 81, where this
  bench gives 40.2 ms.

## H100 profile

Nsight Systems recorded a 15 s window of a second cold solve, from t = 45 s to
60 s. The window falls inside outer 12, the first outer with 500 inner
iterations, and covers 207 inner iterations.

- The GPU was busy 93.5% of the window: 13.97 s of kernels and memops in
  14.95 s.
- Top kernels by time:
  - `csr_spmv_warp_f64`: 99.2%. 418 calls at 33.07 ms each, with a spread of
    0.08 ms.
  - `scatter_pat_f64`: 0.2%.
  - `gather_pat_f64`: 0.2%.
  - cutlass `d884gemm` (the outer product X = UVᵀ): 0.2%.
  - `csr_spmv_f64` (Aᵀw): 0.1%.
- Each inner iteration launches 13.1 kernels and 9.0 memcpy or memset
  operations (2,710 and 1,873 in the window).
- The host gaps total 0.97 s, which is 4.7 ms per inner iteration. That
  matches the host L-BFGS and vector time in `timing.jsonl`, 5.4 ms.
- `cuStreamSynchronize` is 99.2% of CUDA API time. That is the sync after every
  kernel waiting on spmv.
- Removing those syncs does not help. With `SOLVER_GPU_SYNC=0` (one sync per
  operator call), the bench gives the same per-inner time within 0.6% on all
  three GPUs.
- Nsight Compute did not run. Runpod hosts refuse GPU performance counters
  (`ERR_NVGPUCTRPERM`; the driver has `RmProfilingAdminOnly: 1`), and a
  container cannot change that.
- Derived figures for that kernel, in place of Nsight Compute:
  - One call reads about 410 MB (values, indices and gathered x) in 33 ms,
    which is 12 GB/s. That is 0.4% of the H100's 3.35 TB/s.
  - One call does 41 MFLOP, which is 1.2 GFLOP/s. That is under 0.01% of fp64
    peak.

## Mechanism

The A operator has 3,202 rows, one per constraint. Row 3201 is the
normalization constraint. Its matrix is a full 3201 × 3201 upper triangle, so
the row holds 5,124,801 entries. Every other row holds 3,201 (counted from the
.dat-s).

`csr_spmv_warp` assigns one warp per row. So one warp loops 160,150 times per
lane over the long row, while the other 3,201 warps finish in microseconds.
Each loop trip costs 98 ns on the L40S, 212 ns on the A100 and 206 ns on the
H100.

The kernel time is therefore set by one warp's memory latency. Throughput does
not enter, which is why the GPUs with more fp64 and more bandwidth lose. The
L40S has the highest clock (2.52 GHz) and a 96 MB L2 that holds all of x.

The earlier G5a reading said 1.2× from the L4 to the L40S means we are not fp64-
or bandwidth-bound. That reading holds, and this profile names the bound.

## Conclusion and confidence

The A100 and H100 run the inner step at 0.53× and 0.55× the L40S's speed
(device time), or 0.55× and 0.57× (wall). They cost $0.040 and $0.086 per
1,000 inner iterations against $0.013 on the L40S. The time goes to one
latency-bound warp in spmv_a. fp64 math, memory bandwidth, kernel launches and
host work do not set it.

| Claim | Confidence | Falsifier |
|---|---:|---|
| A100 and H100 are about 1.9× slower than L40S per inner step on this instance | 0.9 | Repeat on another host of each type: either lands within 20% of the L40S. (One host each so far. The solve and the fixed-rank bench agree to 3%.) |
| 98% of the device time is the one warp on row 3201 in `csr_spmv_warp` | 0.9 | Split row 3201 across warps (or across blocks with a fixed-order reduction) in solver-bench-gpu: spmv_a does not fall more than 10×. |
| Not fp64- or bandwidth-bound | 0.85 | Nsight Compute on a host that allows counters shows fp64 pipe or DRAM throughput above 50% for that kernel. (Derived 0.4% DRAM.) |
| Not launch- or host-bound today | 0.9 | A CUDA graph or no-sync build gains more than 10% per inner. (`SOLVER_GPU_SYNC=0` gained under 1%. Host work is 5 ms of 44-78 ms.) |

Projection, not measured: suppose the dense row ran at bandwidth, about 0.3 ms
per call on the L40S. Device time per inner would then fall from 37.7 ms to
about 6 ms on the L40S and to about 1.6 ms on the H100. At that point the host
work outside the device (6.5 ms per inner on the L40S host, 8.5 ms on the H100
host) takes over. Wall time would be about 13 ms against 10 ms, so the H100
would be about 1.25× faster at 3.7× the price.

## Instance provenance

`modeconv_scale.py build` on the H100 pod used pip numpy/scipy with one BLAS
thread. It wrote a file 250 bytes longer than the desktop's (sha256
ea99fdce…). All three pods used the desktop file, pushed as zstd and checked
against the JSON sha256. The pod build is not byte-identical off the nix
toolchain, so the HANDOFF rule (copy, don't rebuild) holds.

## Files and cost

- Runs:
  - `runs/20261102T162843Z-H100-80GB-HBM3-…-gpu-f64-bench`
  - `runs/20261102T163151Z-A100-SXM4-80GB-…-gpu-f64-bench`
  - `runs/20261102T163314Z-L40S-…-gpu-f64-bench`
  - `…-solver-bench-gpu` (fixed rank)
  - `…-solver-rs-nsys` (`prof.nsys-rep`, `stats_*.csv`)
  - `…-solver-rs-ncu` (the refusal)
- Each solve folder has `summary-bench.json` from `archive/gpu_bench/summarize.py`.
- Driver: `archive/gpu_bench/remote.sh` (setup, solve, bench, nsys, ncu).
- Pod cost: H100 19 min $1.30, A100 12 min $0.35, L40S 12 min $0.21. The
  total is $1.86.
