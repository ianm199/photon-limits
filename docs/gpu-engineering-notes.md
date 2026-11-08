# GPU engineering fact base, Nov 1-8 2026
This is the fact base for a later writeup. Each piece lists the wall it hit, what was built, what was measured, what failed, and what is open.

How to read it:

- Numbers are quoted as the source states them. "[i]" marks my inference or arithmetic.
- Sources are doc sections, run dirs under `runs/`, or commits (`git -C ~/research-notes log`).
- Every bound is for a discrete instance. "Certified" means a verified upper bound.
- Paths are relative to `2026-11-photonics-agents/bounds/`.
- The 10λ H200 run of the night of Nov 7-8 is not in the repo. `docs/2d-10lambda-2026-11-07.md` has its probe numbers and three empty placeholders (RESULTS-FULL, RESULTS-GCD, RESULTS-SPEND). No `runs/*L401m*` folder and no ledger line exists locally.

## Spend, from `ledger.jsonl` (my jq totals) [i]
- 128 pod lines, 124.56 pod-hours, $300.78. The 121 run lines carry another $2.87 that I did not add.
- AWS 89 pods, $197.98, 98.58 h. Runpod 39 pods, $102.80, 25.98 h.
- GPU pods 72, $155.34, 57.12 h. CPU pods 56, $145.43, 67.44 h.
- By type: Runpod H100 SXM ("H100 80GB HBM3") 26 pods $77.59 (all at $3.99/h); c8a.16xlarge 18 pods $71.96; c8a.8xlarge 22 pods $65.95; Runpod H200 3 pods $18.53; g6e.xlarge 11 pods $17.74; p5.4xlarge 1 pod $14.81; g5.2xlarge $8.42; g6.xlarge $7.39; Runpod H100 NVL 2 pods $5.09.
- Largest single pods: H200 `ipm-4l` $15.37; p5.4xlarge `week` $14.81; x3d c8a.8xlarge $12.90; `bor` c8a.16xlarge $12.82.
- Cap history: $200 (Nov 1), $300 (Ian, Nov 3), $400 ceiling for the night of Nov 7 (`docs/overnight-2026-11-07.md`, ledger at $297.33 at its start).
- `docs/gpu-spend-audit.md` (Nov 4, pod total $207.56): 62 GPU pods cost $125.33. About $98 needed a GPU and about $26 could have run on a CPU. Estimated CPU cost for that $26 of work was about $60-65. From 2λ up the H100 is cheaper per answer: a dense 2λ solve is about $0.15 on an H100 and $3.30 on a c8a.16xlarge.

## 1. Dense GPU interior-point method for LDOS bounds
Sources: `ipm/README.md`, `docs/l1-ldos-route.md`, `docs/schur-step-lab.md`, `docs/ml-systems-tricks.md`, `docs/gpu-spend-audit.md`, `docs/overnight-2026-11-03.md`.
### The wall
- The low-rank solver (solver-rs) stalls on LDOS past 0.5λ. Every inner solve ends at its cap. At 1λ the inner gradient stops falling after about 1,000 steps (`docs/l1-ldos-route.md`, "Raising the inner cap").
- A generic IPM is too slow. CSDP needed about 8 minutes per iteration at 1λ (same doc, "Why the interior-point method works").
- The dense IPM held 1.0-1.1 TB at 7λ (`docs/ml-systems-tricks.md`). The 4λ H200 run peaked at about 140 GB on a 141 GB card (`--lowmem`, 83 s per iteration, 95 iterations, 7,768 s).
### What was built
- `ipm/ldos_ipm_gpu.py` (1,602 lines). HKM direction with a Mehrotra corrector, on CuPy or NumPy through one code path. Each pixel constraint is one row and column, so the Schur matrix comes from four GEMMs and one iteration costs about a dozen n³ products whatever m is.
- Step lengths come from Lanczos on the implicit operator L⁻¹DL⁻ᴴ. Later an own Lanczos calls cuBLAS `ztrsm` directly, with 9-26 matvecs in place of 33.
- K products by FFT. G = T + U Vᴴ with T block Toeplitz (applied by zero-padded 2D FFT) and U Vᴴ low rank. Rank for a 1e-14 ‖G‖_F tail: 69 at 1λ, 104 at 2λ, 167 at 4λ. Startup check against the GEMM: 2e-15 at 1λ, 4e-15 at 2λ.
- Structured iteration. S is rebuilt from y each step. W = S⁻¹ comes from `potri`. The Schur matrix is factored in place with `dpotrf`. Cholesky and GEMM calls run on row-padded buffers.
- `--mp-gap g`: the three direction GEMMs run in complex64 on TF32 tensor cores while the relative gap is above g. fp32 FFTs in that phase.
- `--mirror`: two-block even/odd solve for odd-cell instances. `--lowmem` and `--schur-host` for memory.
- `ipm/bench_worker.py`: a warm job queue on the pod. One edit-to-number cycle took 5-60 s; 34 s per cycle at 3λ.
- Per-iteration `phase_s`, `lanczos`, `rd_err`, `pool_peak_gb`, and an `env` stamp in every trace.
### Measured: 3λ, Im χ 1e-2, one H100 SXM, seconds per iteration
| Step | s/iter | Source |
|---|---:|---|
| Original port | 11.9 | `docs/l1-ldos-route.md` table |
| `solve_triangular` copied the factor to Fortran order on every call (24% of GPU time) | 9.4 | same, "Profile on the H100" |
| Round 1 baseline, same pod | 9.05 | "FFT products", commit 5c12c644 |
| Round 1, FFT products and restructure | 4.62 | b82eb17a, `runs/20261103T004334Z-H100SXM-l1route-fft-*` |
| Round 2, fp64 / with `--mp-gap 0.99` | 4.21 / 2.91 | cb85f18c |
| Round 3, fp64 / TF32 phase | 3.90 / 2.45 | 6815629a |
| Aligned GEMM rows | one GEMM 0.597 to 0.516 s | 6a653d0b |
| Round 4, fp64 / TF32 phase | 3.60 / 2.35 | fb658dc5 |

- Per iteration the GEMM count fell from about 14.5 GEMM-equivalents to about 5, plus 6 FFT K products ("FFT products").
- `docs/l1-ldos-route.md` states a 2.3× fp64 and 3.7× TF32-phase gain from round 1's start to round 3.
- 4λ on one H200: 83 s (original) to 20.3 (round 3) to 18.5 s with `--lowmem`. TF32 phase 12.15 s at 134.5 GB. Full memory 15.6 s fp64 and 9.3 s TF32, both at 142.9 GB, the card's cap.
- Odd row length cost 20%. At n = 14401, ZGEMM ran at 60% of fp64 peak; rows padded to 14464 ran at 72%, bitwise identical. n = 14400 ran at 74.5%.
- Mirror at 3λ (H100): 2.04 s against 3.86 s per iteration, 1.9×. Pool peak 31.0 against 55.5 GB. The n³ phases shrank 4-6×. The Schur build and Lanczos did not (`docs/overnight-2026-11-03.md`).
- nsys at 3λ (first port): ZGEMM 76% of GPU time at 50 TFLOPS, 75% of the 67 TFLOPS fp64 peak; GPU busy about 95%.
- Certified sample: 2λ Im χ 1e-4 205.1162945 (79 iterations after the step rule); 3λ Im χ 1e-2 20.694913 (100 iterations, 20 min); 4λ 27.601784.
- CPU comparison, 2λ: c8a.16xlarge 3,434.7 s for 78 iterations (44.0 s/iter) against 105 s on an H100 (`runs/20261104T033000Z-c8a.16xlarge-steprule-L2-imchi4-gpucpu-sdpt3-dstall`).
- Iteration counts by size: 62 (0.5λ), 85 (1λ), 70 (2λ), 100 (3λ), 95 (4λ).
### Step rule (the IPM crawl fix), commits a22e363b and b10b3936
- Old rule: centering exponent fixed at 3, step fraction fixed at 0.95. New rule (SDPT3): exponent 1 after a short predictor step (min(ap, ad) < 1/√3), else max(1, 3 min(ap, ad)²), capped at 3 once μ ≤ 1e-6; step fraction 0.9 + 0.09 min(ap, ad).
- Iterations, old to new: 0.5λ 62 to 39; 1λ Im χ 1e-2 91 to 52 (CPU reference); 1λ Im χ 1e-2 completion 63 to 49; 0.5λ Im χ 1e-4 75 to 38; 2λ low loss 83 to 79.
- Mode converter, 400 px at λ/60: 207 to 61 iterations, same 0.9770677472. Other cases there went from 200-300 unconverged iterations to 67-84 (`docs/modeconv-frontier.md`, "The λ/60 crawl and its fix").
- The exponent rule alone is not kept: 96 iterations at 1λ low loss against 68.
- The cause was lost centrality. Eigenvalues of X^½ S X^½/μ spread from about 0.01 to 300 and stayed there.
- A separate crawl remains at low loss and does not come from the step rule. See "Low-loss primal crawl" below.
### Mixed precision and abandoned variants
- TF32 for the whole solve stalls at iteration 67 with pinf near 3. The 3e-4 product error sets a floor on primal feasibility. TF32 is safe only while the gap is above about 0.99.
- Removed after measurement: SDPT3 start (74 against 76 iterations), dual-feasible starts (stall at iterations 4-7), centering floor (69 against 76 at 2λ), CUDA managed memory (2.2× slower at 1.2× oversubscription), `potrs` for W, GPU `eigsh`, out-of-place Schur factor.
- Tried and dropped: a 12-vector Lanczos basis, a looser predictor Lanczos tolerance, keeping CuPy's pool, a batch-last FFT layout (2× faster padding at 2λ, slower `kmul` at 3λ).
- Matrix-free and compressed Schur steps (`docs/schur-step-lab.md`): matrix-free PCG loses by 2 to 4 orders of magnitude in time. HODLR compression saves 2.1 to 4.2× in bytes at 10λ (corrected from 5 to 9×) and no time. A HODLR-preconditioned CG is 200 to 850× slower than the direct step on one CPU thread. The only route left is a dense fp64 Schur matrix with a placement fix.
### Bugs a full solve caught that iterate-match did not
- A name reuse (`low`) overwrote the mixed-precision switch. Every run ran in complex64 and every 2λ solve stalled at iteration 67. The 6-iteration match at 1λ predated that code. Rule: run one full 2λ solve after every change to the iteration.
- Updating S as S + ad·dS let roundoff accumulate after θ reached 0. dinf grew to 1e-10 at 2λ and moved the dual by 1.5e-8 relative. Building S from y each step fixed it (dinf 9e-18 at 1λ).
### Open
- Low-loss primal crawl (`docs/l1-ldos-route.md`): pinf follows the Newton defect A(dX) − Rp. At 2λ refinement works until gap 2e-4 and then stops contracting. `--refine` costs 15.4 s of a 55.7 s iteration and was not added. Cause of the rank loss in the Schur matrix is untested (weak strict complementarity is the suspect).
- 3λ Im χ 1e-4 stalled in the primal at iteration 120 (bundle `ldos-L3-imchi4-lowloss`).
- The 4λ low-loss step rule count on a GPU is not measured.

## 2. Completion IPM with chordal storage
Sources: `completion/README.md`, `docs/week-results.md`, `docs/overnight-2026-11-03.md`, `docs/ml-systems-tricks.md`, `HANDOFF.md` log lines of Nov 3-5.
### The wall
- X is n × n. The dense IPM at 7λ needs about 1.0-1.3 TB across 10-13 matrix units ("7λ design: the dense route").
- Low rank does not apply. Along the 1λ path X needs at least 1,583 of 1,601 eigenpairs to gap 1.8e-3. At 0.5λ it needs at least 398 of 401 for 53 of 62 iterations (`docs/ml-systems-tricks.md`, F1).
### What was built
- `completion/` (cipm.py 554 lines, devops.py 935, chordal.py 392). X is stored only on a chordal extension E′ of the design-field pattern. The search direction uses the maximum-determinant completion through its inverse factor. S is factored supernodally on the same structure. Nothing n × n is formed.
- The dense objects left are the Schur matrix and column blocks of right-hand sides.
- Symbolic analysis uses metis order, postorder, supernodes and `--relax`. E′ has about 164 entries per row at 7λ: 0.2 GB against 98 GB dense. Leaf amalgamation stores 1.70× the synthetic factor at 4λ.
- Iterative refinement of dy against the exact operator (up to 3 steps, while the defect exceeds 1e-3 × pinf) holds pinf near 1e-10. Without it the 0.5λ primal drifts to pinf 0.4.
- Primal guard: past gap 1e-6, a 100× rise in pinf stops the run. `y_best.npy` is the best dual-feasible iterate.
- `--relax leaf` merges small supernodes: 1,724 instead of 3,092 at 4λ, 57 steps per sweep in place of 1,716 with `--batch-solves`. `--relax wide` (414 at 4λ) makes the method crawl from gap about 3e-2 at 2λ and 4λ.
- `--mirror` (commit 170e92b7): even and odd blocks of a mirror-symmetric instance (odd cell count, `--source-row axis`). The blocks share y and a Schur matrix of 2 N_orbits + 1 rows. U and r are mirror-averaged first (asymmetric by 2e-10).
- `--batch-solves`: small supernodes of each elimination-tree level go through padded batched products with inverses of their diagonal blocks, plus one sparse scatter. Clique blocks are gathered from E′ for batched Cholesky and eigenvalue calls. Results move by about 1e-15.
- `--inplace-schur`: cuSOLVER dpotrf/dpotrs on the Schur matrix, since `cupy.linalg.cholesky` copies its input and 49.5 GB does not fit twice.
- `--batch-factors` and `--device-lanczos` exist and lost on the A10G (backoff 1.0 to 2.9 s, dual step 0.8 to 1.9 s at 2λ mirror). They were never timed on an H100.
- Block-size limits at 7λ with mirror and in-place Schur: `--block 4096` runs out of memory in the Schur build (pool held 82.3 GB when a 2.6 GB block failed); 2048 peaks at 78.8 GB of 80; 1536 peaks at 72.3 GB.
### Measured
| Case | Result | Source |
|---|---|---|
| CPU c8a.16xlarge, 16 threads, 1λ / 2λ / 3λ | 3.4 / 40 / 198 s per iteration; 0.82 / 5.4 / 19.1 GB. Dense-X field IPM: 2.1 / 34 / 229 s; 0.75 / 9.9 / 49 GB | `docs/overnight-2026-11-03.md` |
| Fit 1.5λ to 3λ | completion time N^1.99, memory N^1.49; dense N^2.34 and N^1.95 | same |
| 4λ, one H100, `--relax leaf`, no mirror | 68 iterations (dense 95), 2,908 s, mean 43.1 s per iteration, about 41 GB on device, 4.3 GB host. Certified 27.601783903 | same, runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf |
| 4λ phases per iteration | passes 18.8 s (predictor 10.0, corrector 5.3, right side 3.5), Schur build 6.0, refinement 4.4, CPU Lanczos dual step 4.4, clique step lengths 4.2, factors 2.3, Schur Cholesky 2.0 (5%) | same |
| 4λ first-3-iteration seconds: full / full batched / mirror / mirror batched / all modes | 39.9 / 22.9 / 23.2 / 13.9 / 11.1 | HANDOFF log, Nov 3 |
| Batching on other hardware | A10G 2λ mirror: 9.0 s plain, 12.8 s batched. CPU 1λ: 1.8 against 2.5. H100 4λ: solves 2.8× faster, clique step 3.9 to 1.4 s | `completion/README.md`, HANDOFF |
| 4λ mirror gate (161 cells, axis family) | 78 iterations, 1,041 s; with the step rule 53 iterations, 678 s. Certifies 27.747845524 | `docs/week-results.md` |
| 7λ tight, one Runpod H100 SXM (AP-IN-1) | 57 iterations, 4,032 s, 70.6 s per iteration, 72.3 GB peak, GPU at 100%. Certified 43.62300273604818 (ε 2e-8). $5.84, 1.46 h | `docs/week-results.md`, runs/20261104T2132Z-H100-completion-L281m-full |
| 7λ, ε 1e-10 | 58 iterations, 4,267 s, certifies 43.083377448529426 with a +1.4e-4 correction | same, "Smaller ε" |
| 4λ Im χ 1e-4, ε 3e-11 / 1e-10 | 1172.6881873190742 / 1178.0370650768444, no correction, 72-74 iterations | same |
| 7λ phase table (block 2048), s | pass_predictor 14.1, schur_build 13.4, backoff 10.7, step_S (CPU Lanczos) 6.7, pass_corrector 6.2, pass_rhs 5.6, chol_schur 4.4, step_X 3.4, residuals 0.6; total 65.0 | same |

- A quadratic setup step (`chordal.positions()` rebuilt the full key array of E′ on every call) cost 5 minutes of single-threaded setup at 7λ, with GPU utilization at 0%. Commit e62a2817 fixed it; 7λ setup takes under a minute.
- GPU utilization, 7λ iterations: mean 66%, 28% of seconds under 20%. The host-side backoff and CPU Lanczos are 27% of the iteration.
- Prediction against outcome. `docs/ml-systems-tricks.md` predicted about 6 s per iteration at 7λ and about $2 per bound. The Nov 3 overnight doc projected about 180 s and $16-22. The Nov 4 session projected 65-70 s and $10-15. Measured: 70.6 s and $5.84.
- Schur Cholesky was predicted to be about 95% of the iteration. Measured 5% at 4λ.
### Failed or dropped
- The dense-X field IPM (`archive/sparse-ipm/`) fits time N^2.33 and memory N^1.96, with X dense. It is archived.
- Dual scaling (DSDP style) was refuted at 0.5λ: gap 0.86 to 0.015 in 150 iterations from a near-optimal start.
- A dense emulation of the completion method took 114 iterations at 0.75λ against 80. The real completion IPM does not show it. The doc calls it an emulation artifact.
- The first 4λ probe took 99 s per iteration on a shared 22-CPU container: backoff factors 37 s, residuals 7 s, per-op CuPy dispatch 25 s. Moving factors and maps to the device gave 20.5 s per iteration.
- Wide amalgamation crawled at 4λ (dual feasible at iteration 46, steps 0.01-0.05, stopped at 87, certified 27.702512).
### Open
- Why the wide extension crawls (confidence 0.85 that the merged large cliques cause it; "why is open").
- Whether the SDPT3 step rule changes the wide-extension crawl. Not tested.
- Backoff and CPU Lanczos are the host-side phases. Device Lanczos and batch factors are untimed on an H100.
- Low-loss runs end on `schur_not_pd` or the dual-convergence stop. No valid lower value comes from any low-loss run (final primals infeasible).

## 3. Out-of-core Schur Cholesky
Sources: `docs/ooc-schur.md`, `completion/ooc_cholesky.py` (791 lines), `completion/check_ooc.py`, `docs/2d-10lambda-2026-11-07.md`.
### The wall
- At 10λ with `--mirror` the Schur matrix has m = 161,203 rows. Dense it is 208 GB. One H100 has 80 GB and one H200 has 141 GB.
### What was built
- The lower triangle lives in pinned host tiles (105.3 GB at 10λ, block 2048, 80 panels). The Schur build writes each column slab to the host on a copy stream. The Cholesky is left-looking by super-panels as wide as the device budget allows, with chunks of 8,192 rows through two buffers. The last super-panel stays on device for the solves.
- `--ooc-solve hybrid` applies other panels with host BLAS. `--ooc-cache-gb` keeps more panels on the device.
- A failed factorization stops the run with `schur_not_pd`, since M is already overwritten. `--inplace-schur` behaves the same way.
- A numpy backend runs the same algorithm, so the CPU tests exercise it.
- Left-looking was chosen over right-looking, since the latter reads and writes the trailing matrix at every step and doubles the traffic.
### Measured
- CPU, tiny tiles: all 23 `check_ooc.py` checks pass. The tiled Schur build equals the in-core build bit for bit. 0.5λ certifies 1.6465721695557 and 1λ 3.8100939958460 with no correction (`runs/20261104T0532Z-desktop-ooc-*`).
- 1λ out-of-core against its control: step lengths match to about 1e-9 through iteration 30 and differ by more than 1e-6 at iteration 35 (gap 0.2). Control certifies 3.8100939958390.
- GPU stream bug, found on a g6.xlarge L4 (22 min, $0.31, `runs/20261104T06Z-L4-ooc-*`): CuPy's cuBLAS and cuSOLVER wrappers bind the handle to CuPy's current stream on every call. Setting the backend's compute stream had no effect. At commit e5296ef the first factorization reported not positive definite. The fix (b1eceb07) issues each library call inside `with s:`. After it, 23 of 23 GPU checks pass in 14 s and 0.5λ and the 21-cell mirror instance certify 1.6465721695557 and 1.6830279113586.
- GPU runs are not bit-stable across repeats. The in-core GPU Schur build differs between repeats by up to 1.2e-17 of max |M| at 0.5λ. The Step A no-go "bit-stable across two repeats" fired and was waived. Step lengths first differ by 1e-9 at iterations 9-14 and 1e-6 at 31-36.
- Time model (`ooc_cholesky.py model`): 10λ factorization 41.0 s at 38 TFLOPS (32.1 s at 50), 194 GB host to device and 105 GB device to host with a 60 GB budget. A Schur solve streams the non-resident factor twice; modeled 7.4 s (3.7 s hybrid at 50 GB/s). Iteration modeled 212-310 s.
- 7λ on an H200 (US-GA-2 host, 192 cores, 3 TB), 3 iterations, `--ooc-device-gb 40` (`runs/20261108T0000Z-H200-completion-L281m-ooc-check`, not local): step lengths match the in-core H100 trace to 8e-11 (gate 1e-6). Factorization 5.0 s in two super-panels (in core 4.2 s, model 5.4 s). A pair of solves 1.8 s, so the host link ran near 50 GB/s. Iterations 68.2 and 64.6 s against 65.5 and 62.1 s in core.
- 10λ probe on the H200 (`runs/20261108T0003Z-H200-completion-L401m-eps1e-10`, not local), `--ooc-device-gb 40`, 450 s limit:

| Iteration | Seconds | Factorization | Two solves |
|---|---:|---:|---:|
| 0 | 262.0 | 36.0 s, 3 super-panels | 7.2 s |
| 1 | 239.9 | 36.0 s | 7.2 s |

- The doc's central prediction was 265 s per iteration. The doc says the in-core 7λ rate scaled by m³ gives 35 s for the factorization.
- 10λ setup 3 min; symbolic analysis 61 s with 5,383 supernodes per block, largest clique 1,793, E′ 2.36× the 7λ size. Device peak 138 GB of 141. Host RSS 158 GB including 105 GB of pinned tiles.
- Iteration 0 phases: passes 99 s, Schur build 50, CPU Lanczos 43, factorization 36, backoff 17, inverse factor of X̂ 12.
- Prediction before launch: 62 iterations × 265 s + 150 s setup = 16,500 s, 4.6 h, $24 on the H200 at $5.29/h. Budget $40. Resumed with predicted_s 15,000 and a solve time limit of 21,600 s.
### Failed or surprising
- First 10λ probe ran out of device memory at iteration 1 with `--ooc-device-gb 60`. The last super-panel of the previous factorization is still resident while the next factorization holds two super-panels. The failed request was 57.3 GB with 143.7 GB already in the pool. Iteration 0 had taken 276 s.
- `docs/ooc-schur.md` named the persistent device state at 10λ as the main open risk. The probe then hit it.
### Open
- Final 10λ result (iterations, certified bound, spend) is not recorded anywhere I can read.
- The forward sweep of the first solve could run inside the factorization (about 2-4 s at 10λ). Download and upload of each super-panel are not overlapped with compute (about 4 s).
- `docs/ooc-schur.md` Step B (microbenchmarks on a p5.4xlarge) was not run as written, and the host-link figure came from the H200 host. [i]

## 4. Low-rank and first-order GPU solvers that stalled
Sources: `HANDOFF.md` log (Nov 1-3), `archive/README.md`, `docs/inner-solve-prior-art.md`, `docs/g3-gpu-type.md`, `docs/g5a-stanford-scaling.md`, `docs/archive/solver-rs-*.md`, `docs/gpu-spend-audit.md`.
### What was tried
- cuLoRADS v1.1.0 (GPU Burer-Monteiro ALM) and cuHALLaR (git-lfs binary at OPTHALLaR/cuHALLaR@790680f).
- solver-rs: a Rust BM-ALM solver written in this project, with native complex blocks, f32/f64, a device operator, a matrix-free Green's operator, dual recovery by CGLS, and a null-space polish.
### Measured
- cuLoRADS on the 801-block mode converter (G1) reaches a certified bound only with `--phase2Tol 1e-10` and a per-run 1/1000 dual rescale. Defaults stop at the rank cap 41 and certify 83.85. `1e-8` takes 1485 s; `1e-10` takes 361 s and certifies 0.978666 (CSDP 0.978645 in 19 min on a CPU).
- G3, GPU type: at n = 801 a faster GPU barely helps (L40S 257-332 s, L4 361-438 s, A10G 393-450 s). At n = 3201 the L40S does 10.3 ms per inner iteration against 25.8 (L4) and 20.5 (A10G).
- G4: cuLoRADS certifies four 0.5λ LDOS instances in 1089-1502 s each on an L4. CSDP did the same four in 7-8 minutes each on a c8a.4xlarge for $0.34 in total.
- 1λ Im χ 1e-2: cuLoRADS ran 3 h on an L40S ($5.88) and its primal went 0.31 to 1.89 against the true value 3.8101. The structured IPM solved that instance in 180 s on 16 CPU threads.
- solver-rs on a GPU. Device f32 operator matches CPU to 5e-7. G1 inner iteration 0.90 ms on an L4 in a benchmark, 5.3 ms inside the solver. Per-call device allocation was the cause; persistent buffers brought it to 2.0 ms in f64 against 9.8 ms on the CPU.
- GPU type bench (Runpod, 300 s cold f64 solve of the 3,201-block): 37.7 ms (L40S), 71.0 (A100), 69.1 (H100) per inner iteration. On the H100, 99.2% of kernel time sat in `csr_spmv_warp_f64`: one warp walked the dense normalization row (5.1M of 20.5M entries) at about 200 ns per loop trip, 0.4% of DRAM bandwidth.
- Hot-row fix (dc130be): splitting rows over 8,192 entries into 1,024-entry segments cut spmv_a 22-23× (35.1 to 1.51 ms at n 3201). Median inner step 42.4 to 8.5 ms device. Host L-BFGS (5.7 ms) became the largest term.
- Host Lanczos for λ_min took 50 s per outer iteration at n 3201 (381 of 424 s at n 7321). A warm-started threaded Lanczos cut it from 6.05 s to 0.25 s at n 3201.
- cuBLAS fp64 emulation is 6-46× slower on H100 and A100 (`HANDOFF.md`, GPU performance plan line). Parked.
### Why they stalled
- At certified IPM optima the first eigenvalue of S(y*) above the zeros, relative to λ_max, is 2.8e-6 (G1 400 px) and 3.7e-6 (0.5λ), where solver-rs converges. It is 1.1e-7 (1λ), 1e-10 to 1e-9 (2λ) and 4.9e-11 with 2,130 of 3,121 eigenvalues below 1e-8 (1560 px) where it stalls (`docs/inner-solve-prior-art.md`, confidence 0.8).
- Inner traces at 1λ: grad_rel bounces 0.4-300 within every 4,000-step solve.
- The G5b field-form files failed three of four y = 0 identity-direction checks, and cuLoRADS ended every field-form run in "Numerical Error".
- A rank hypothesis (X* near the Pataki rank) was refuted: rank fixed at 14 converges like 41 at 0.5λ.
- PrecGD was falsified on lowloss-4 (9,317 against 10,165 inner iterations) and diverged on G4 0.5λ Im χ 1e-4.
- LOBPCG for λ_min was falsified: 157 iterations and 20 s at n 3201.
- The low-rank IPM idea was refuted too: X needs at least 1,583 of 1,601 eigenpairs at 1λ (section 2).
### Why Newton-type methods won
- A direct-factorization Newton step does not care about conditioning. Iteration counts stay between 62 and 150 across every case in `docs/l1-ldos-route.md`.
- The spend audit puts cuLoRADS at $17.92 and solver-rs GPU runs at $10.82. Every physics bound they produced was already available from CSDP on a CPU or came from the IPM later. Rows 14 and 15 of the audit (1560 px solver-rs) would have run on one CPU core for about $1 each [audit estimate, 3-5× the wall time].
### Open
- 1560 px 2/3λ mode converter stays uncertified for solver-rs; the 1600 px run certified 0.97479461 after a null polish (`docs/g5a-stanford-scaling.md`).
- Nothing in the repo shows whether HALLaR or LoRADS stalls for the same spectral reason on 2D LDOS. cuHALLaR crashed on a multi-block SDPA file and its README restricts free use to academic work (HANDOFF Nov 1).

## 5. Fast GCD on the GPU
Sources: `docs/gcd-fast.md`, `docs/gcd-calibration.md`, `gcd/README.md`, `docs/week-results.md`, `docs/constraint-selection-survey.md`.
### The wall
- Stock dolphindes GCD does 80-180 factorizations per iteration and 85-94% of its time sits in CHOLMOD. Cost grows as c·I² seconds on 2 threads (c is 0.169 s at 2λ, 0.371 at 3λ, 0.916 at 4λ).
- Stock GCD on CPU takes 30 min for +1.16% at 3λ and 25 min for +1.88% at 4λ. Projected 4.5-9.2 h at 7λ.
### What was built
- `gcd/fast.py` (612 lines) and `gcd/fast_gpu.py` (249 lines). The pixel multiplier field is the working variable; assembly no longer grows with the constraint count k.
- Reports and certifies the true dual D(λ). dolphindes reports the penalized inner value, which sits above the dual at the same multipliers.
- `--ls fast`: one cubic fit replaces the 0.7× shrink loop. Factorizations per iteration fall from about 178 to 70-80.
- `--inner newton`: inner steps fall from about 38 to 25-30 per GCD iteration.
- `--batch 15 --batch-mode modes`: 15 extra constraints per iteration, the violation field times cos(πa x) cos(πb y).
- cuDSS through nvmath-python low-level bindings (a right-hand side of any width per solve). Two factorization slots.
- Default constraint cap raised to 1,500 (27ce6460).
### Measured
| Case | Result |
|---|---|
| 3λ, k = 1000, H100 | 20.689422 certified in 5 min, −0.027% against the tight 20.694913, +0.50% over the IPM primal |
| 4λ, ε 1e-5, k = 600, H100 | 27.703616 in 5 min (+0.37%) against stock 28.121719 in 25 min on CPU |
| 4λ, ε 1e-7, 240 s, p5.4xlarge | 27.614351, +0.046% (ε 1e-5: 27.807655; 1e-6: 27.688991) |
| 7λ, ε 1e-4, k = 600 | 46.332069 in 24 min of GCD, 8.9% below the earlier certified 50.855664 from a 178-minute CPU chain |
| 7λ, ε 1e-7 (field-sym-L281) | 43.425381803699864, 0.45% below the completion IPM's 43.623002736 on the same instance; checkpoint 58, 971 constraints |
| 10λ | 76 s per iteration over 26 iterations (k up to 427), 92 factorizations per iteration, 0.64 s per factorization; ε 1e-7 certifies 56.40340288924479 (section 6) |
| cuDSS at 7λ | solve 3.7 ms with 1 column, 6.8 ms with 16, 31 ms with 200, 182 ms with 1,200. Factorization 20 ms at 3λ, 31 ms at 4λ, 230-260 ms at 7λ |

- Seconds per iteration on the H100: 3λ 3.6, 4λ 5.8, 7λ 37, 10λ 76. Factorization time grows as L^3.7 from 4λ to 7λ and L^2.7 from 7λ to 10λ.
- GPU utilization: 10λ GCD 99% mean at 223 W of a 700 W limit; the cuDSS factorizations are latency-bound (`docs/week-results.md`).
- 4λ with k = 1,500 for one hour on an A10G: 27.607937 (+0.022%).
- Batching does not pay on CPU: it halves iterations to a given gap and doubles the cost per iteration.
- Oversubscribed CPU calibration. A 4λ factorization took 0.44-0.48 s with 12 jobs on 64 vCPUs against 0.086 s alone. An earlier 7λ pod took 760 s per iteration where 140 factorizations at 0.32 s predict about 70 s (`docs/gcd-calibration.md`).
- Spend for the build: $20.08 of a $25 budget (`docs/gcd-fast.md`, "Files and runs").
### Failed or fragile
- cuDSS HPD Cholesky hangs on some indefinite matrices at 7λ (a trial point with 6 negative eigenvalues). The Hermitian LDLᴴ path flags the same matrix in 0.26 s, so `fast_gpu.py` uses LDLᴴ. After a failed factorization, INFO must be reset to 0 or the next factorization is skipped and solves return NaN (`gcd/cudss_hang.py`).
- ARPACK crawls on the GPU. It is capped at about 400 solves, with a 16-column subspace iteration fallback.
- Rank-1 penalty Hessians and damped Newton without penalty vectors stalled at 1λ (4.99 and 5.97 against 3.85).
- At 7λ a 1,500 cap runs out of GPU memory at iteration 61 with 1,022 constraints (15.8 GB more on top of 70.7 GB). `--max-c 900` is the advice for 80 GB.
- Two Runpod pods in EUR-NO-2 had PyPI at about 0.4 MB/s and were replaced ($1.69 and $0.27).
### Open
- The calibration table shows low-loss GCD duals do not certify at 2λ and 3λ at ε = 0 (`docs/gcd-calibration.md`).
- `gcd/README.md` says the default cap is 1,500 while the same cap does not fit 80 GB at 7λ.

## 6. The Rust certifier and the second checker
Sources: `certifier/README.md`, `docs/certifier-sharpening.md`, `docs/precision-research.md`, `docs/sparse-certificate.md`, `docs/certifier-underflow.md` (on the branch only), `verify2/README.md`, `docs/2d-10lambda-2026-11-07.md`.
### The wall
- Dense F(y) at 100 λ² would be about 4 TB. The sparse field form needs a witness that stays valid in binary64 (`docs/sparse-certificate.md`).
- At 7λ the SDPA-path certifier extrapolates to 11.4 weeks per certificate and 661 GB (`HANDOFF.md`, bench line, Nov 2).
- At 10λ the binary64 witness's own backward error was 99.9% of the proof error: element growth 1.5e8 gave a proof error of 3.085e-8 against a shift of 1.891e-8 (margin 0.61).
### What was built
- Modes: SDPA files, `dense-ldos` (F(y) assembled from G; faer LLT witness; tiled fixed-order residual), `sparse-ldos` (field form, no G). Output is byte-identical across runs and thread counts in dense mode.
- Sparse mode proves positivity on null(L) from the inertia of the saddle matrix [[F + β(EᴴL + LᴴE), Lᴴ], [L, 0]]. It uses an unpivoted LDLᴴ witness with at most rows(L) negative pivots. A Finsler term νLᵀL was dropped since it squares the condition number (eigenvalue −3e-9 at ν = 1 against a norm of 1.6e8).
- Double-double witness (`certifier/src/dd_ldl.rs`, commit 500b11c4). The binary64 factorization only counts inertia for the shift search. Only the final shift pays for the double-double factorization and residual. The witness is bit-identical across thread counts. Complex products accumulate as in Ogita-Rump-Oishi Dot2.
- Shift selection (1aedecfa): stop a candidate y′ after one binary64 and one double-double count when the smallest grid shift already has too many negative pivots, then search in double-double only when binary64 fails.
- Branch `certifier-underflow` (48e3d732, 97e650e3, d5b92407; worktree `~/research-notes-certifier`, not merged): charges propagated underflow, checks the floating-point mode (refuses FTZ and DAZ), validates witness permutations, keeps the L block exact, records allowances in the JSON, and starts the dense shift gap at 2⁻⁵² of the scale in place of 2⁻⁴⁰.
- `verify2/`: a second checker in Python with numba, written without reading `certifier/` source. It supports SDPA files and `sparse-ldos`. It uses an exact inertia count with delayed pivots.
- `bundles/<name>/verify.sh`: one command per claimed number (21 bundles on Nov 3).
### Measured
| Case | Before | After | Source |
|---|---|---|---|
| 10λ proof error (ε 3e-4 dual) | 3.085e-8 | 6.62e-13; margin 0.61 to 28,577 | `docs/certifier-sharpening.md` |
| 7λ GCD ε 1e-4 | 1.564e-8; margin 1.57 | 3.05e-13; margin 80,419 | same |
| 7λ GCD ε 1e-5 | corrected to 4,913,211.9 | 43.68692110280283 with no correction | same |
| Cost per proof, desktop, 16 threads | | 0.5λ / 1λ / 2λ 0.7 / 1.1 / 2.3 s; 4λ 7.6 s; 7λ 23 s and 5.2 GB; 10λ 58 s and 10 GB | same |
| One binary64 factorization at 10λ | | 1.4 s on one thread; double-double 8.3 s on 16 threads (1.47e10 complex multiply-adds) | same |
| Failed correction attempt at 10λ | 190 s | 11 s (13 attempts, 321 s total per dual) | same, "Shift selection at 10λ" |
| Dense-mode proof slack at 1λ low loss | 3.55e-12 | 5e-15; ε 1e-13 certifies 4.5732840470 (was 26.66 through a correction) | `docs/precision-research.md` |
| 10λ ε 1e-7 dual | | 56.40340288924479 (y_ν raised 1.01%, σ 4.557e-10, error 6.90e-13, margin 660); direct proof of y′ gives the same value | `docs/2d-10lambda-2026-11-07.md` |
| verify2 sparse, 10λ ε 1e-4 / 3e-4 | | agrees: 59.632339585071165 / 67.31666035403556; margins 109 and 8.12; 826 s and 1211 s | `verify2/README.md` |

- Sparse proof cost without the double-double step: factor 1.3 s and residual 12.0 s at 7λ, 2.4 s and 29 s at 10λ (saddle size 628,481, 62.7M factor nonzeros). The fit predicted 31M, 1.7 s, 14 s and 4.6 GB at 7λ before measurement.
- Where the error came from, at 10λ (binary64): shift 1.891e-8, assembly 3.50e-13, residual evaluation 2.1e-13, factorization backward error 3.085e-8, element growth 1.5e8. The mechanism: a large u pivot (−2.6e4) next to a small λ pivot (−1.1e-4) at separators in the design region.
- At 4λ low loss the proof error is the binary64 assembly of K, 5.4e-12. ε 3e-11 clears it by 2.2×. About 1.5e-11 is the smallest usable ε there.
- Independent reviews: the dd witness (sound with caveats, underflow gap at most about 1e-31 in ‖R‖), shift selection (review of 1aedecf and 8374289), the correction search (confidence 0.95, `docs/2d-10lambda-2026-11-07.md`), and the underflow branch (an Opus review found nothing that accepts a false certificate; it searched 3.4M TwoProducts in the underflow range).
### Failed or dropped
- Sign-aware Weyl bound: gains 2.2× at 7λ and 1.17× at 10λ, short of the 1.7× needed. Not built.
- Witness-driven row rescaling: halved σ at 7λ but the margin fell to 0.74.
- faer's own double-double scalar: its sparse LDLᴴ panics for non-native types.
- The Finsler-term approach (above).
- verify2 cannot take the 10λ ε 1e-7 dual: refused after 996 s on 16 pod threads. Its exact inertia count passes (234,240 negative eigenvalues, the allowed number) but its error bound is 5.8e-9, about 3× σ.
### Open
- The claims at 4λ low loss, 7λ ε 1e-10, 1λ ε 1e-13 and 10λ 56.403 all rest on the unmerged `certifier-underflow` build. `git branch` shows the branch separate from master.
- An exact-rational test of the whole sparse saddle assembly. Only the coefficients are covered (`docs/certifier-underflow.md`, "Still open").
- Evaluation bound of the residual is quadratic in term count and about 2× improvable with TwoSum on the low parts. It matters when σ approaches 1e-11.
- `docs/week-results.md` lists a cold 10λ dual at ε between 1e-5 and 1e-4 as an untried route. [i: no run of it appears in the docs I read]

## 7. 3D: GPU certifier and GPU Newton optimizer
Sources: `research/3d/zone_certify.py` (1,799 lines, docstring), `research/3d/zone_opt.py` (1,360) and `zone_opt.md`, `research/3d/README.md` ("Overnight 2026-11-07/08"), `docs/review-2026-11-07-performance.md`, `docs/overnight-2026-11-07.md`.
### The wall
- The zone dual needs a verified bound that every block Q_m of size up to 36,864 is positive definite, in bounded floating point. On CPU, one 32-cell, l_max 64 point of 65 blocks took 403 s on 16 threads (887 s for two backoffs; `runs/20261107T175831Z-x3d-cert-n32-l64-stream`). Partial l_max 96 blocks took 60 s at n = 9,248.
- 64 cells at l_max 128 means blocks of 24,640 and 9.7 GB per complex matrix. The first array plan needed about 155 GB (`research/3d/README.md`, line 631).
- The old SQP optimizer stalled at the PSD wall: 113 iterations at 80 s each and 16.29 at 32 zones (`docs/overnight-2026-11-07.md`). In one run the last 7,541 s bought 1.43e-6 in the bound (`docs/review-2026-11-07-performance.md`, finding 4).
### What was built (certifier)
- GPU path in `zone_certify.py` (commit 9823a375, Codex, after an Opus review). Four explicit binary64 cuBLAS DGEMMs per complex product, on a `CUBLAS_PEDANTIC_MATH` handle with readback. TF32 and CUDA 13 FP64 emulation are disabled before CuPy is imported. Complex GEMM is used only for the untrusted Cholesky witness and an arithmetic probe.
- A directed-up modulus kernel. CUDA hypot's documented 2-ulp error does not meet the CPU assumption, so bound moduli use directed-up double intrinsics in a·sqrt(1 + (b/a)²), a = max(|Re|, |Im|).
- Environment probes before any block is built. Identity, subnormal, round-to-nearest and wide-exponent (2^±250 per row) DGEMM, GEMV and DOT probes against the γ bound, plus the underflow of inputs and results, reductions and outward moduli, at n = 512 and at production block sizes.
- CPU stays the reference. Exact `Fraction` accumulation and upward final rounding stay on CPU. CPU certificates are bit-identical at a fixed thread count. The GPU assembly checks every off-l-block entry of stored U for exact zero on CPU before transferring only diagonal blocks.
- Structured assembly (commit 788e190a): U block-diagonal in l, L cell-diagonal, formed one block column at a time through a reshaped view, with a tiled residual. No dense L, |L| or eL is allocated. This follows finding 3 of the performance review. It cut the planned peak from about 155 GB to 38.7 GB at n = 24,640 and 75.2 GB at n = 36,864 (77.0 GB for the m = 0 block, n = 37,376), including an 8 GiB runtime allowance. `--dry-plan` prints every phase without building blocks.
- Untrusted pieces: Cholesky witness (panel POTRF, TRSM, ZGEMM), an inverse subspace iteration for the shift estimate, a GPU-only Cholesky-QR for the minimum estimate, and the backoff scale. Only the residual verification accepts Q.
- Backoff screening (`--screen`): check m = 1 at every backoff, rank by its exact Fraction bound, then check the other blocks at the best candidate. The review found the second and third backoff passes cost 300.6 s and worsen the bound (16.361208 to 16.448058).
### What was built (optimizer)
- `zone_opt.py` (Codex): a log-barrier Newton method with exact structured derivatives, started on the central path through an affine homotopy. All real arithmetic is float64. GPU backend sets native FP64 and pedantic math. It adds three exact 2×2 symbol LMI barriers per band and zone (E34, `--symbol-margin 1e-6`).
- Initial plan to H100 times (`zone_opt.md`): 1-9 s per iteration at 64 cells and 5-49 s at 128 cells, all labelled untested predictions.
### Measured
| Item | Result | Source |
|---|---|---|
| CPU against GPU, one 65-block point at l_max 64 | 403 s (16 CPU threads) against 21.34 s on an H100; 16.363378848199915 and …964 | `runs/20261107T1925Z-H100-cert-n32-l64/trace.jsonl` (cert-point seconds 21.33868) |
| 32 cells at l_max 128 | 16.366016 at zero backoff, 16.422843 at 2e-6; 193 s of GPU time per point, 1,244 s in all (predicted 1,000 s), mostly CPU block construction | commit 9ccf9330 |
| 512 cells, lean GPU run, l_max 24 | 16.502632 at 2e-6 (λ_min 7.04e-6); CPU run segfaulted inside LAPACK at n = 36,864 | `runs/20261107T2015Z-H100-lean-n512` |
| Probe gate | arithmetic probes pass at n = 12,320, then 24,640 and 37,376 (planned peaks 38.7 and 77.0 GB) | README |
| Structured CPU path | bit-identical at 8 threads on l24/n32 (0x1.0592cc42130e9p+4) and l24/n128 (0x1.07d63bd19ee3dp+4) | `runs/20261107T2311*-x3d-gate-*` |
| CPU against GPU, l8/n32 | 15.488146541871942 and 15.488146533874936 | README |
| 64 cells at l_max 128 on GPU | 13-21 s per block, about 60 s of wall time per block with CPU block build; stopped after 20 blocks (all certified) | README |
| C16 model, Newton against SQP | 14.936625 in 92 iterations against SQP 15.834058, 5.7% lower | `runs/20261108T001245Z-x3d-zo16-fixed` |
| l_max 8 | 14.674711 against 15.718659 | `runs/20261107T232544Z-x3d-zo-check-cert*` |
| 128-cell optimization on one H100 | 176 iterations, 930 s | README |
| E34 ladder, certified (4 sharp bands) | 14.945395 (16 cells), 15.181342 (32), 15.248861 (64), 15.266431 (128); Richardson about 15.272 | README |
| E34, 10 bands with 10° caps | 12.650231, 12.870314, 12.936678, 12.954397; 128 cells in 378 s on one H100 | README |

- The performance review's predictions (`docs/review-2026-11-07-performance.md`): L = 128 at 32 cells in 12-35 min and $0.80-2.33 on an H100, against 3.2-5.3 h and $5.52-9.14 on CPU. These are labelled engineering estimates. The measured 1,244 s (20.7 min) covers two backoff points against the three assumed, and sits inside the range. [i]
- CPU block construction dominates the wall time of a large certificate. The GPU waits on it.
### Failed or abandoned
- The SQP multipliers were not the optimum (C20). Everything above 15 on this ball since Nov 6 rests on SQP multipliers. The first Newton version, without the centered start, stalled at 15.894 after 250 iterations.
- The Newton optima violate the continuum principal symbol; they certify the finite models only. `continuum_certify.py --symbol-probe` refuses zo64 (−0.003669) and accepts the SQP points (+0.002197).
- A "full" 3×3 run at 13.45 was withdrawn (weights flip sign between the m = 1 and m = −1 blocks and only m ≥ 0 was built).
- A 512-cell CPU certificate segfaulted at n = 36,864.
- GPU cuSOLVER QR workspace overflowed the self-test pool; Cholesky-QR replaced it (commit 1885196d).
### Open
- The continuum chain is partial. Obligation 2 is unfinished. Codex's confidence that it closes after a sharper compact estimate is 0.30.
- The weighted complement is 5.2× loose on the 64 to 128 split. The scalar τ weight is 6-12× loose.
- Angular tails with sharp bands fall as J^-1/2. Smooth, pole-isotropic bands take the dual-field energy beyond J = 256 from 2.6e-8 to 1.7e-15 at EPS 0.1. The bound cost of that class is unmeasured.
- GPU kernels in `zone_opt.py` at 128 cells were predicted and then partly measured (930 s). Phase timings of the 128-cell E34 run are not in the docs I read.

## 8. Pod and cost tooling
Sources: `pod/README.md`, `HANDOFF.md` ("Rules", "Loop discipline", log), `bench/README.md`, `docs/gpu-spend-audit.md`, `docs/gcd-calibration.md`, `docs/week-results.md`, `research/3d/README.md` ("Loop audits").
### What was built
- `pod/bounds_pod.sh` (AWS EC2) and `pod/runpod_pod.sh` (Runpod). Slots, a TTL that self-terminates, a ledger line on `down`, and a cap check that counts every other live slot at its full TTL cost. The scripts default `CAP_USD` to 200 and `MAX_PODS` to 8.
- Runpod has no TTL setting. A pod-side timer calls the GraphQL `podTerminate` mutation with the pod-scoped key Runpod injects. `up` verifies the timer and key over ssh and deletes the pod if either fails. Billing starts at creation, so image pull and boot count.
- `pod/watch.sh`: one status line per live run every 60 s from `trace.jsonl` and `config.json` (`predicted_s`). STALLED after 3 minutes without growth, OVER past 2× prediction.
- `bench/`: a metrics schema, a size ladder, micro, fast and pod tiers, and power-law fits per phase with extrapolation to 7λ (n = 78,401) and 100 λ² (n = 160,000).
- Pod runs for 3D: `loop.sh` with `setsid` process groups, core pinning with taskset, and `code.tar.gz` plus hash per run.
### Lessons, with the numbers the docs give
- **Blocked waits.** Measured on Nov 3 across five sessions: in a typical 2-hour session, 25-30 minutes went to tool calls blocked on waits, and 30-45 minutes to model round trips between 160-250 small tool calls (`HANDOFF.md`, "Loop discipline"). Rules: never block on a wait, batch checks, one warm pod per session.
- **Unpinned BLAS.** "Five 6-thread jobs with unpinned BLAS on one pod finished nothing in 20 minutes." An "8-thread" GCD job ran 23 threads. With 12 such jobs on 64 vCPUs a 4λ factorization took 0.44-0.48 s against 0.086 s alone, and an iteration took 72-214 s against 18 s. A 7λ pod took 760 s per iteration against about 70 s predicted. On the desktop, `builder/ldos_field.py` took 1,085 s at 32 BLAS threads (load 73) and 6.6 s with a one-thread pin (cb4a307). Thread oversubscription also hit the 3D ladder, X2 sweep and CSDP (audit 1).
- **Cold pods.** A fresh pod costs 6-10 minutes of setup. PyPI at about 0.4 MB/s in one Runpod data center forced two replacements ($1.69 and $0.27). `gpu_pod.sh setup` waits up to 10 minutes for the dpkg lock that unattended-upgrades holds. p5.4xlarge had no capacity in us-east-1, us-east-2, us-west-2 or eu-north-1 on Nov 4; eu-west-2 had it at $8.94/h against $6.88/h.
- **Warm workers.** `ipm/bench_worker.py` and `completion/worker.py` turn an edit into a number in 5-60 s. Full 2λ solves take about a minute on the warm worker.
- **Shrink before scaling.** Algorithm questions start at 1λ on a CPU pod (minutes, cents). The audit found no experiment was scaled down first before Nov 3.
- **Idle and leaked time.** `ledger.jsonl:239`: a 16-core x3d pod lived 1 hour for $0.8782 with about 55 minutes idle after its last job. The BOR pod reserved 57% of its core-hours by log (about 134.98 of 236.87). The 7λ setup bug held the GPU at 0% for 5 minutes.
- **Billing and account mistakes.** A launch went to the wrong AWS account through an inherited `AWS_PROFILE` (3 minutes, $0.04); the script now ignores the inherited profile. `bounds_pod.sh` priced p5.4xlarge at $0.00/h because the AWS Pricing API lists a Capacity Block entry at $0 first; the lookup now filters on OnDemand. A Runpod 4090 pod that Ian rejected billed 0.76 h ($0.69). An H100 pod (`cext-h2`) never got an ssh port ($0.60). `down` bills the TTL when the instance is already gone, which overstated one L4 pod by about $1.0.
- **Orphans and killed jobs.** Nine orphaned processes pinned to the same cores stalled a build for 33 minutes at load 73. Two parallel 33 GB builds on a 61 GB pod ended with exit 137. `pkill -f` on a pattern that appears in the caller's own ssh command kills the caller (`docs/week-results.md`, "Launch notes").
- **Profilers.** Nsight Compute is refused on Runpod (ERR_NVGPUCTRPERM) and hung four times with `--launch-skip` on AWS.
- **Rules that came out of it.** Write `predicted_s`; stop at 2× prediction; one stated budget per session; GPU for timings, GPU-only code and solves at 2λ and up.
### Open
- Cap and ceiling are set in three places (script default $200, HANDOFF $300, overnight doc $400) and the scripts need `CAP_USD` overrides.
- Ledger lines for a live pod are written only at `down`. Elapsed cost is not in the ledger until then.

## Other pieces the docs show
- Builder: a y = 0 gate (the certifier must prove λ_min(F_ν) > 0) blocks any instance that fails it. `builder/ldos_g.py` G matches an independent solve to 1e-14. `--source-row offset|axis` selects the instance family.
- Mode converter IPMs (`ipm/sdpa_ipm.py`, `ipm/block_ipm.py`): 1,560 px solves take 1.7-1.9 s per iteration on 32 threads of a c8a.16xlarge with the mirror split (`docs/modeconv-frontier.md`).
- `check.sh`: a CPU-only regression check of about 1 minute, 11 of 11 passing on master (`HANDOFF.md`).

## Five most striking measured results
1. **7λ tight on one 80 GB H100.** The completion IPM with mirror symmetry, batched solves and in-place Schur certifies 43.62300273604818 in 57 iterations, 4,032 s, 70.6 s per iteration, 72.3 GB, $5.84. The dense route was projected at 8 × H200 and $250-410 ($82-133 after round 3). The CPU completion route was projected at 1.6 h per iteration.
2. **3λ dense IPM from 11.9 to 3.60 s per iteration (2.35 s in the TF32 phase)** on an H100 SXM, with the same certified bounds. At 4λ on an H200 the figure went from 83 to 18.5 s.
3. **10λ with a 105 GB Schur matrix in host memory.** The out-of-core factorization takes 36.0 s against about 35 s for an in-core rate scaled by m³ [i]. Iteration 1 took 239.9 s against a predicted 265 s. The Schur matrix is 208 GB dense on a 141 GB card.
4. **Certifier proof error at 10λ from 3.085e-8 to 6.62e-13**, which moved the margin from 0.61 to 28,577, for 58 s and 10 GB on a desktop. The step that made it possible was a double-double witness that costs 6× faer's binary64 factorization in CPU time.
5. **Fast GCD at 7λ on one H100: 46.332069 in 24 minutes of GCD,** 8.9% below a 178-minute CPU chain. At 3λ, 20.689422 in 5 minutes against stock's 30 minutes for +1.16%.

## Claims in the docs that contradict each other
1. **Spend cap.** `pod/bounds_pod.sh`, `pod/runpod_pod.sh` and `pod/README.md` default to $200. `HANDOFF.md` "Rules" says $300 and its Runpod paragraph says $200 again. `docs/overnight-2026-11-07.md` sets a $400 ceiling. The ledger pod total I computed is $300.78. On Nov 4 the audit says the pod total was $207.56, `docs/week-results.md` says $207.22, and HANDOFF says $214.84 after the crawl pod.
2. **10λ certification status.** `docs/gcd-fast.md` says the 10λ dual does not certify and "No 10λ value is claimed", and that the 7λ ε 1e-5 dual certifies only through a correction that overshoots to 4,913,212. `docs/certifier-sharpening.md` (later) certifies 10λ at 67.316660354035563 and 59.632339585071165 and 7λ ε 1e-5 at 43.68692110280283 with no correction. `docs/week-results.md` and `docs/2d-10lambda-2026-11-07.md` then claim 56.40340288924479.
3. **Margin 1e-3 and 1e-2 at 10λ.** `docs/week-results.md` says raising the margin "does not help". `docs/certifier-sharpening.md` says those runs never produced a log, so the line "was never measured". The week-results bullet that follows records the refutation.
4. **Out-of-core status.** `completion/README.md` says `--schur-ooc` "has not run at H100 sizes". `docs/ooc-schur.md` says the GPU backend ran only on an L4 at tiny sizes. `docs/2d-10lambda-2026-11-07.md` ran it at 7λ and 10λ on an H200. The Step B plan in `docs/ooc-schur.md` named a p5.4xlarge and a 60 GB budget; the 60 GB budget ran out of memory at 10λ.
5. **7λ cost and speed predictions.** `docs/ml-systems-tricks.md` (pre-run summary, kept in the file) says about 6 s per iteration and about $2 per bound, and says the Schur Cholesky is about 95% of the work. Its own scorecard says measured 5% at 4λ and "about 30× off". `docs/overnight-2026-11-03.md` says 180 s and $16-22. `docs/week-results.md` says "The projection was 180 s" and measures 65 s. Measured full run: 70.6 s, $5.84.
6. **Which method is the default at large size.** `HANDOFF.md` "Direction" (Nov 3) makes fast GCD the default for large 2D and the tight IPM a ruler. `docs/week-results.md` later shows the completion IPM at ε 1e-10 gives 43.083 at 7λ against GCD's 43.425, for about twice GCD's GPU time. `docs/precision-research.md` lists "GCD as the default at large size" as a lever.
7. **Is the tr X* model refuted?** `docs/precision-research.md` says the slope 7.6e10 per unit ε "falls outside the model's 2.5e10 to 4.5e10 window, so the falsifier fires". The next bullet says units were not checked and "the model stands unrefuted for now (confidence 0.5)".
8. **Block time on the 3D GPU certifier.** `research/3d/README.md` says "Block time 21 s on the GPU against 403 s on 16 CPU threads". The trace shows 21.34 s is the whole 65-block point (`cert-point`, seconds 21.33868), and the review says 403 s is one 65-block point on CPU. The 19× ratio is per point, so the README word "block" is wrong. [i]
9. **Low-loss count and time at 2λ.** The top table in `docs/l1-ldos-route.md` pairs the published 205.11629 with 92 iterations and 161 s. The HANDOFF line for slot `lowloss` and `docs/gpu-spend-audit.md` give 110 iterations and 135 s for that number. The 92-iteration run used another G (a39a4b88 against a010951f) and certified 205.1162948. [i]
10. **Continuum value of the 3D multiplier.** `research/3d/README.md` still says the continuum value is "plausibly 16.5-16.6" for the SQP multiplier at backoff 2e-6, with claim C19 surviving its falsifier. Later in the same file the Newton optimum certifies 14.936625 on the same finite model and E34-constrained ladders land near 15.27. The first statement is about one multiplier. The later text says every value above 15 rests on SQP multipliers.
11. **Certifier build status.** `HANDOFF.md` (Nov 5) says the 4λ low-loss and 7λ ε 1e-10 numbers "stay CANDIDATE until the branch is merged". `docs/week-results.md` and `docs/2d-10lambda-2026-11-07.md` treat 56.403 as a claim. The branch is still unmerged. Source hashes quoted for it differ by commit: 4278f5f1…, d3b2ebd4… (48e3d732 only), 82cb6753… (d5b92407); master is 68afc945….
12. **Default constraint cap.** `gcd/README.md` and `HANDOFF.md` say 1,500 is the default. `docs/week-results.md` says 1,500 does not fit 80 GB at 7λ and advises `--max-c 900`.
13. **Memory outside the Schur matrix at 7λ.** `docs/ooc-schur.md` says 29.3 GB (block 2048). `docs/2d-10lambda-2026-11-07.md` says 22.8 GB (block 1536). Both are 78.8 or 72.3 minus 49.5, so the gap comes from the block size. The two docs do not say so. [i]
