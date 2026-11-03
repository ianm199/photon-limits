# solver-rs: matrix-free Green's operator for the g1 family

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

2026-11-02. Code: `archive/solver-rs/src/green.rs` (physics), `archive/solver-rs/src/green_op.rs`
(SDP), `archive/solver-rs/scripts/export_green.py` (description export, run under
`builder/env.sh`, builder code unchanged). Runs: `runs/20261102T02*-c8a.4xlarge-*`.

## What it computes

The builder forms G_design as a Schur complement. It eliminates every
non-design pixel with nonzero contrast (the waveguide) and the target line
from the integral-equation matrix M = k² K diag(contrast) + I_off, where K is
the translation-invariant 2D kernel on the uniform grid. The matrix-free
operator does the same per apply:

- one FFT convolution with K on the zero-padded grid for each block product;
- a background solve M_oo⁻¹ on the eliminated pixels: dense LU while
  |o| ≤ 4000, restarted GMRES with FFT matvecs above;
- G_design·w and G_target·w from one forward solve, and G_designᵀa + G_targetᵀb
  from one transpose solve;
- b_design and b_target by the same Schur complement. G_target (n_t rows) is
  formed once by transpose applies.

The exporter writes the grid, contrast, input field, design and target pixel
order, the kernel offset table from scipy's Hankel functions, and the
weighted output mode.

## Validation

| Check | Result |
|---|---|
| G_design·w, G_target·w against the builder's dense matrices (3 random w) | 4.6e-15 to 8.9e-15 relative |
| G_designᵀa + G_targetᵀb against dense | below 1e-12 (test threshold) |
| b_design, b_target against dense | below 1e-12 |
| GMRES path against the LU path | 1.3e-14, 45 iterations per solve at 1e-13 |
| GreenSdp against the SDPA file `g1-modeconv-60x96`: row scales | 4.0e-15 |
| A(UVᵀ) for random rank-5 factors, same and cross | 9.5e-16, 7.1e-16 |
| S(w)·V | 1.2e-15 |
| λ_min of S(w) (Lanczos against dense) | 2e-14 |

Tests: `tests/green.rs` (`matrix_free_matches_dense_g1`, `gmres_matches_lu`,
`green_sdp_matches_sdpa_file`).

## G1 solves: file-based against matrix-free

Same binary, same options (f64, row scaling, tolerance 1e-9, patience 40,
target as listed), c8a.4xlarge. CSDP certifies 0.978645. Runs:
`runs/20261102T023606Z-c8a.4xlarge-g1-modeconv-60x96-solver-rs-cmp-*`.

| Run | Operator | Threads | Status | Outer / inner | Best certified | Above CSDP | Solver s |
|---|---|---:|---|---:|---:|---:|---:|
| cold, target 0.97865 | SDPA file | 1 | target reached | 53 / 19,103 | 0.9786467 | 1.8e-6 | 171 |
| cold, target 0.97865 | matrix-free | 4 | target reached | 46 / 15,002 | 0.9786470 | 2.1e-6 | 417 |
| polish of the cuLoRADS 1e-8 dual | SDPA file | 1 | target reached | 23 / 5,849 | 0.9786461 | 1.1e-6 | 54 |
| polish of the cuLoRADS 1e-8 dual | matrix-free | 1 | target reached | 23 / 6,143 | 0.9786505 | 5.6e-6 | 453 |

- Both operators reach the same answer from both starts, to within the
  target. Their trajectories differ after rounding-level operator
  differences: the same outer count for the polish, 46 against 53 cold.
- The residual tolerance matters more than the operator. At tolerance 1e-6
  (`runs/20261102T022442Z-*-green-*`), the matrix-free cold run stopped on
  "converged" with best certified 0.9787833. The matrix-free polish stopped at
  iteration 29 without improving on its 0.978709 input. At 1e-9 every run
  keeps going until the certified bound reaches the target. Polish and bound
  runs should use 1e-9.
- A cold f64 solver-rs run on CPU now certifies G1 within 2e-6 of CSDP, in
  171 s on one core. CSDP took 19 min. cuLoRADS on the L4 with
  `--phase2Tol 1e-10` got 0.978666 in 361 s.


## Cost per inner iteration (c8a.4xlarge, Zen 5)

One inner iteration of the ALM needs about 4r background solves: two forward
batches and one transpose batch, plus the Lanczos λ_min once per outer
iteration. "Dense" is the alternative of storing G_design and doing three
complex N_d×N_d by N_d×r products, timed on one thread.

| Design pixels | Background pixels | FFT grid | Rank | Threads | Matrix-free | Dense G_design (1 thread) | GMRES iters per solve | Operator memory | Dense G_design memory |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 400 | 1,201 (LU) | 125×200 | 41 | 1 | 91 ms | 1.5 ms | — | 25 MB | 2.6 MB |
| 400 | 1,201 (LU) | 125×200 | 41 | 4 | 32 ms | 1.6 ms | — | 25 MB | 2.6 MB |
| 1,600 | 4,833 | 243×400 | 41 | 8 | 1.87 s | 25 ms | 46 | 7.8 MB | 41 MB |
| 1,600 | 4,833 | 243×400 | 80 | 8 | 2.57 s | 45 ms | 46 | 7.8 MB | 41 MB |
| 6,400 | 18,785 | 486×800 | 41 | 16 | 8.3 s | 0.43 s | 45 | 43 MB | 655 MB |
| 6,400 | 18,785 | 486×800 | 161 | 16 | 31.6 s | 1.44 s | 45 | 43 MB | 655 MB |

Setup at 6,400 pixels took 95 s, nearly all of it forming G_target with 241
sequential transpose solves. Peak RSS was 233 MB. Raw records:
`runs/20261102T022442Z-c8a.4xlarge-green-bench/bench.jsonl`.

## What it means

- **Correct, slow.** The operator is exact to rounding. Every apply pays for
  the waveguide background again: GMRES needs about 45 iterations, flat with
  refinement as a second-kind equation should. So the matrix-free form costs
  60–350× more per core than a stored dense G_design across these sizes. The
  Green applies are 99.9% of iteration time.
- **Dense G_design is the right G1–G5 tool on CPU and GPU** while N_d² fits:
  655 MB at 6,400 pixels and 6.4 GB at 20,000. Form it once with N_d batched
  transpose applies, then iterate with GEMMs.
- **Matrix-free Green is not the 100 λ² answer.** At 360k pixels the dense G
  needs about 2 TB, and the matrix-free iteration would cost hours per inner
  step. The field formulation (`sparse-certificate.md`) removes the background
  solve entirely: one iteration becomes a sparse stencil product.
- **What would change this:** a preconditioner for M_oo good enough to cut
  GMRES to a few iterations, such as a cached LU of the waveguide strip alone.
  That would cut the matrix-free cost about tenfold. It would still lose to
  dense G below about 20k pixels.
