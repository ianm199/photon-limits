# solver-rs on the GPU (task 3)

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

2026-11-02, one NVIDIA L4 (g6.xlarge, driver 595.112.07). Code: `archive/solver-rs/src/gpu.rs`,
built with `cargo build --release --features gpu`. Runs: `runs/20261102T0343*-g6.xlarge-*`
and `runs/20261102T0346*-g6.xlarge-*`.

## What is ported

- The SDPA operator in f32 on the device:
  - compressed outer product, NVRTC, one thread per pattern entry;
  - 𝒜x̄ and 𝒜ᵀw, CSR SpMV, NVRTC: one warp per row when rows average more
    than 16 entries, a fixed shuffle-tree sum; one thread per row otherwise;
  - S·V over the full-row adjacency, NVRTC;
  - dense blocks: cuBLAS sgemm for X = UVᵀ and S·V, with gather/scatter
    kernels.
- Every device sum runs in a fixed order, so results do not depend on
  scheduling.
- The ALM loop, L-BFGS, the line search, λ_min (f64 dense on the host) and
  the dual stay on the host. Factors cross the bus once per operator call.
  The trace counts that as `transfer`.
- The f64 polish runs on the host with `--warm-y` on the GPU run's best dual.
- cuFFT: a batched 2D C2C convolution benchmark at the Green grid sizes.
- `unsafe` is confined to `src/gpu.rs`, with a SAFETY note on each block.
  cudarc's kernel launches and its cuBLAS GEMM are `unsafe fn`. The rest of
  the crate is `#![deny(unsafe_code)]`. cuSPARSE has no safe wrapper in cudarc
  0.19, so CSR SpMV is an NVRTC kernel.

Not ported: Hermitian blocks, which the operator refuses, and the Green
operator's GMRES. The cuFFT timing below is enough to project the latter.

## Operator check and cost per inner iteration

One inner iteration means apply_a(V, D), apply_a(D, D), apply_s(w, V) with
the same random factors on device and host (`solver-bench-gpu sdpa`, 50
repetitions).

| Instance | Rank | Rel. diff A(UVᵀ) / S·V (f32, GPU vs CPU) | GPU per inner iteration | CPU f32 per inner iteration (1 core of the g6 host) | GPU kernel split (ms) |
|---|---:|---|---:|---:|---|
| g1-modeconv-60x96, one-thread SpMV | 41 | 3.5e-8 / 2.7e-7 | 20.6 ms | 7.7 ms | spmv_a 20.3, outer 0.08, spmm 0.05, spmv_at 0.03, transfer 0.10 |
| g1-modeconv-60x96, warp SpMV | 41 | 4.8e-7 / 2.7e-7 | **0.90 ms** | 7.7 ms | spmv_a 0.63, outer 0.08, spmm 0.05, spmv_at 0.03, transfer 0.09 |
| maxcut-400 | 20 | 6.4e-8 / 4.3e-8 | 0.22 ms | 0.07 ms | launch-bound |
| phase-400 (embedded, 800) | 20 | 6.3e-8 / 4.3e-8 | 0.37 ms | 0.23 ms | launch-bound |
| lowloss-4 | 20 | 8.1e-8 / 9.8e-8 | 0.13 ms | 0.02 ms | launch-bound |

On G1 the device operator is 8.5× faster than CPU f32. The planted instances
are too small, and launch latency dominates.

## G1 end to end

| Run | Outer / inner | Solver s | Best certified | Above CSDP 0.978645 |
|---|---:|---:|---:|---:|
| GPU f32 (warp SpMV), patience 40 | 85 / 11,258 | 77 | 0.979296 | 6.5e-4 |
| host f64 polish of that dual, tolerance 1e-9 | 38 / 13,455 | 149 | **0.9786495** | 4.5e-6 |
| GPU f32, one-thread SpMV (superseded) | 282 / 8,966 | 255 | 0.979364 | 7.2e-4 |
| for reference: CPU f64 cold, tolerance 1e-9 (c8a.4xlarge) | 53 / 19,103 | 171 | 0.9786467 | 1.8e-6 |

- **"GPU f32 then host f64 polish" certifies G1 at 0.9786495 in 226 s.** That
  matches the earlier finding: f32 alone stops about 6.5e-4 above the
  optimum, and the f64 end game closes the gap.
- At G1 size it does not beat a single CPU core running f64 (171 s). The
  instance is small, and the host-side work grows relative to the device
  kernels.
- **The in-solve overhead is fixed.** The old build allocated device buffers
  on every operator call, and the frees synchronized the device. That made
  kernels 2–37× slower per call inside the solve than in the benchmark.
  Clock ramp and per-kernel syncs were ruled out: a 2 ms host gap and a
  single sync per call changed nothing, and the SM clock stayed at 2040 MHz.
  With persistent buffers, in-solve per-call times equal the benchmark's
  (`runs/20261102T041123Z-g6.xlarge-*`).
- **The device operator is generic over f32 and f64.** f64 on the L4 matches
  CPU f64 to 5.5e-16 at 2.0 ms per inner iteration, against 9.8 ms on the
  CPU. A cold G1 solve entirely in f64 on the device certifies **0.9786475**
  (2.5e-6 above CSDP) in **55 s** of solver time. The result is bit-identical
  across sync policies and locked clocks. The f32 run dropped from 77 s to
  30 s. Remaining split: about 31 s device (𝒜x̄ SpMV 18 s), 13 s host L-BFGS,
  8 s host eigensolve.

## cuFFT convolution (batched C2C, forward, pointwise product, inverse)

| Padded grid | Matches | Batch | L4 per convolution | CPU per convolution, one core (from the Green bench) |
|---|---|---:|---:|---:|
| 125×200 | 400 pixels | 41 | 1.6 µs | about 0.3 ms |
| 243×400 | 1,600 pixels | 41 / 80 | 11.5 / 34 µs | about 4 ms |
| 486×800 | 6,400 pixels | 41 / 161 | 136 / 135 µs | about 18 ms |

Projection for the matrix-free Green operator at 6,400 pixels, rank 161: about
32k convolutions per inner iteration (644 solves × 45 GMRES iterations), so
about 4.3 s on the L4. The CPU took 31.6 s on 16 threads. A stored dense
G_design on the L4 needs about 1.6e11 flops per iteration, or roughly 10–20
ms. The GPU strengthens the CPU conclusion: below about 20k pixels, dense
G_design beats the matrix-free Green form by orders of magnitude.

## What the port buys for G4–G6

- G2–G4 (G1-sized instances): little over the CPU f64 path until the
  in-solve overhead is fixed. The device operator itself is 8.5× faster.
- Larger dense-G instances (6,400–20,000 pixels): the dense block is pure
  sgemm. The L4 does about 30 TFLOPS in f32 against about 0.47 TFLOPS in f64,
  so f32 iterations with an f64 host polish is the right split. This is the
  G3 question ("FP64-bound?") answered by construction.
- 100 λ²: neither the dense G nor the matrix-free Green form. The field
  formulation (`sparse-certificate.md`) needs device SpMV over a stencil.
  These warp kernels are its starting point.
