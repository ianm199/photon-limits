# Overnight plan, 2026-11-03

Ian approved going deep on the memory-wall result (`docs/ml-systems-tricks.md`,
commit 8216c7a) overnight, with a little more budget if justified. The ledger
ceiling for the night is $180 (HANDOFF "Rules").

## Owners

- `ipm/`: the speed session until its 4λ H200 check ends (pod deadline
  06:40Z) and its commit lands. Then the memory-wall work owns it.
- `gcd/`: the fast-GCD session.
- `research/memory/`: the memory-wall work.

## Order of work, falsifier first at each step

1. **Completion IPM for real, on the CPU.** Store X only on the chordal
   extension, use the maximum-determinant completion, work in field
   coordinates, and add a primal-drift guard. Gate: certify 0.5λ, 1λ
   (3.8100940) and 2λ (12.693391) with iteration counts within about 30% of
   the dense IPM. Then measure memory and time per iteration against the
   dense IPM and project 4λ and 7λ.
2. **Mirror symmetry in the GPU IPM**, behind a flag. Gate: iterate-match
   checks plus certified odd-cell instances at 1λ and 2λ. Then time 3λ on one
   H100.
3. **If both pass:** port the completion IPM's Schur build and Cholesky to one
   GPU and run 4λ (exact 27.601784) end to end. Only then consider 7λ on one
   80 GB GPU.

## Limits

- $25 of pods for this work. Stop and report before the $180 ceiling.
- Self-deleting pods, a warm worker, cached instances, iterate-match checks,
  traces every 60 s, no blocking wait loops.
- No 8-GPU, multi-node or H200 runs.
- Commit path-limited as Ian, with no co-author trailer. Don't push.

## Queued after this

The repo cleanup (status table, flag rule, archive dead routes, one builder,
a 2-minute check script), structured for the eventual open-source libraries
(G7). It starts once `ipm/`, `gcd/` and `research/memory/` are quiet.

## Progress
- 2026-11-03 07:00Z, mirror symmetry (step 2). `ipm/ldos_ipm_gpu.py --mirror` (default off) solves the
  two-block even/odd problem with the same iteration, FFT or dense K products. Iterate-match against the
  full solver with exact step lengths (`ipm/mirror_match.py --exact-steps`): 21 iterations to 1e-11 on
  the desktop CPU at 21 cells, and on one H100 21 iterations at 41 cells (steps to 1e-12, y to 2e-13) and
  16 at 81 cells (steps to 2e-13). With its own warm-started Lanczos the full solver can miss the
  extreme eigenvalue of the other parity (iteration 4 at 41 cells: −8.59 against −10.08 exact) and leans
  on the Cholesky backoff; the mirror solver found it. Certified on the full mirror-averaged odd-cell
  instances, `certify dense-ldos`, no correction: 41 cells (1.025λ, ε 1e-10) mirror **4.2121299642**
  (198 iterations), full 4.2121299642 (76 iterations); 81 cells (2.025λ, ε 1e-8) mirror
  **12.898994810** (114), full 12.898994810 (114). Mirror and full agree to 5e-12 relative. The 41-cell
  gap in iterations is the step-length path, not the reduction: the full solver with exact steps takes
  190 iterations there. Runs: runs/20261103T0700Z-desktop-sym-*, runs/20261103T0650Z-H100SXM-sym-*,
  runs/20261103T0705Z-H100SXM-sym-L{41,81}-*. Pod sym-a (H100), spend so far about $1.5.
- 2026-11-03 07:00Z, 3λ timing (121 cells, Im χ 1e-2, one H100, warm worker, 4 timed iterations):
  full 3.86 s per iteration and 55.5 GB pool peak; mirror 2.04 s and 31.0 GB (FFT K products), 2.11 s
  with dense R. That is 1.9×, short of the 3× hoped for. The n³ phases shrank 4–6× (GEMMs 0.54 → 0.12 s,
  Schur Cholesky 0.23 → 0.04 s, W 0.36 → 0.15 s). The Schur build (0.57 s, K products cost the same
  number of full-grid FFT columns) and the Lanczos step lengths (0.38 s, latency-bound, twice as many
  calls) did not shrink.
- 2026-11-03 07:26Z, 3λ certified and step 2 closed. 121 cells (3.025λ, Im χ 1e-2, ε 1e-8), one H100,
  `certify dense-ldos`, no correction: mirror **20.868937293** (120 iterations, 227 s, λ_min ≥ 9.9988e-9),
  full 20.868937293 (85 iterations, 320 s); they agree to 3e-11 relative. As at 41 cells the full
  solver's shorter path comes from its Lanczos step lengths. Per-iteration ratio by size (warm worker,
  H100): 1λ 0.09 s against 0.08 (latency-bound), 2λ 0.45 against 0.60 (the certifier was running on the
  pod CPU), 3λ 2.04 against 3.86. Pool peak 9.2 against 14.3 GB at 2λ, 31.0 against 55.5 GB at 3λ.
  Projection, not measured: about 2.5× at 4λ, with the mirror peak near 90 GB, so 4λ on one 80 GB H100
  needs a low-memory mode for the mirror path too. Pod sym-a down at 07:25:55Z, ledger line written,
  $3.12 (ledger total $132.75). Instance builds and G sha256s: runs/20261103T0650Z-H100SXM-sym-match.
- 2026-11-03 07:45Z, step 1 (completion IPM, CPU): `research/completion/` stores X only on the
  chordal extension E' (supernodal, metis order, relaxed amalgamation), applies X̂ through its
  max-determinant inverse factor, and factors S supernodally on the same structure; nothing n × n
  is formed. Operators match dense algebra to 1e-15 (`check_ops.py`). The primal drift is the
  Newton-solve defect A(dX) − Rp, which the solver now measures every iteration: unrefined at 0.5λ
  it grows from 1e-7 (iteration 50) to 0.5 (58) and pinf follows. Iterative refinement of dy against
  the exact operator (at most 3 steps, only while the defect exceeds 1e-3 × pinf) holds pinf near
  1e-10 to the end. Certified, `certify sparse-ldos` and `dense-ldos` bit-identical, no correction:
  0.5λ **1.6465721696** in 58 iterations (dense 60), 1λ **3.8100939959** in 63 iterations (dense 87).
  Desktop, 4 threads: 0.19 s and 3.0 s per iteration, 0.67 GB peak at 1λ. Runs:
  runs/20261103T0735Z-desktop-completion-L0p5-imchi2-eps1e-10-refine2,
  runs/20261103T0736Z-desktop-completion-L1-imchi2-eps1e-10. $0 so far for step 1.
- 2026-11-03 08:15Z, step 1 continued. A coarser chordal extension (tree amalgamation, `--relax wide`:
  23 supernodes instead of 168 at 1λ, 414 instead of 3,092 at 4λ, for 1.4× the stored entries)
  converges at 1λ too, but its Schur system becomes too ill-conditioned for refinement one iteration
  after the dual converges (defect 93 → 7e-3 after refinement, pinf 2e-9 → 2e-5). The primal guard is
  now on by default: once the gap is below 1e-6, a 100× rise in pinf stops the run and returns the
  best dual-feasible iterate. 1λ wide stopped on the guard at iteration 65 and certifies
  **3.8100939958** (`sparse-ldos`, no correction). Runs:
  runs/20261103T0805Z-desktop-completion-L1-imchi2-eps1e-10-wide. The 2λ gate runs on CPU pod
  `completion` (c8a.16xlarge, 8 threads, 40 s per iteration), with a 16-thread timing ladder beside it.
- 2026-11-03 08:15Z, step 3 setup (H100 pod `completion-gpu`, up 08:09Z). `research/completion/devops.py`
  runs the block solves, Schur build, passes and Schur Cholesky on numpy or CuPy; per-clique factors
  and step lengths stay on the host or run per clique on the device. Iterate-match at 0.5λ (wide), GPU
  against the desktop CPU: 64 iterations both, step lengths agree to 1e-6 through iteration 35, GPU
  certifies **1.6465721696** (sparse-ldos, no correction). The full 4λ solve waits for the 2λ gate.
- 2026-11-03 08:40Z, **step 1 gate passed.** 2λ (Im χ 1e-2, ε 1e-8, X₀ = S₀ = 1000 I, stop on dual
  convergence 1e-9 as the dense reference) certifies **12.693390764**, `sparse-ldos`, no correction, in
  58 iterations against 70–72 for the dense IPM (dense certified 12.6933907665). All three gates:
  0.5λ 58 against 60, 1λ 63 against 87, 2λ 58 against 71. Time and memory per iteration, completion
  IPM against the dense-X field IPM on the same c8a.16xlarge at 16 threads (dense numbers from
  docs/sparse-ldos-ipm.md; completion runs had an 8-thread solve beside them):

  | Size | n | Completion s/iter | Completion peak GB | Dense s/iter | Dense peak GB |
  |---|---:|---:|---:|---:|---:|
  | 1λ | 1,601 | 3.4 | 0.82 | 2.1 | 0.75 |
  | 1.5λ | 3,601 | 12.6 | 2.4 | 8.9 | 3.3 |
  | 2λ | 6,401 | 40 | 5.4 | 34 | 9.9 |
  | 2.5λ | 10,001 | 93 | 10.5 | 94 | 24 |
  | 3λ | 14,401 | 198 | 19.1 | 229 | 49 |

  Fits from 1.5λ to 3λ: completion time N^1.99, memory N^1.49; dense N^2.34 and N^1.95. On the CPU
  the completion iteration is 94% block solves (Schur build and passes); the Schur Cholesky is 4.9 s of
  198 at 3λ. Runs: runs/20261103T0751Z-c8a.16xlarge-completion-{L2-solve,t16-*,seq-t16-*}. Pod
  `completion` down, $2.91.
- 2026-11-03 08:40Z, step 3 first 4λ probe on the H100 (wide extension, blocks of 4096): 99 s per
  iteration, not usable yet. The device work is fine (Schur build 2.6 s, Schur Cholesky 2.1 s at
  N = 25,600); the host side is not (backoff factors 37 s, residuals 7 s, per-op CuPy dispatch in the
  predictor pass 25 s) on a shared 22-CPU container at load 43. Moving the per-supernode factors and
  A* to the device and to precomputed maps next. Pod `completion-gpu` down twice so far, $1.60 total.
  Step 1 and 3 spend so far $4.51; with the mirror fork's $3.12, $7.63 of the $25.
- 2026-11-03 08:55Z, step 3 running: 4λ (N = 25,600, Im χ 1e-2, ε 2e-8, X₀ = S₀ = 1000 I) end to end
  on one H100 at **20.5 s per iteration**, about 43 GB on the device. Phases of iteration 1: Schur
  build 2.4 s, Schur Cholesky 2.0, passes 7.7, clique step lengths 1.9, dual step length 5.0 (Lanczos
  with CHOLMOD on the pod's 22 shared CPUs), residuals 0.6, next-iterate factors 1.0. The dense GPU
  IPM needed an H200 for 4λ (20.3 s per iteration with `--lowmem`, 134.6 GB peak). What got it from
  99 s to 20.5 s: S and the residuals as data on E' with A and A* as precomputed maps, the S factor
  and the X̂ inverse factor on the device and reused from the backoff checks, the pass operator split
  into a stencil SpMM plus one dense boundary-block GEMM, and S on its own pattern E (1.5e6 entries,
  not E' at 1.3e7) inside the dual step Lanczos. Iterate-match on the H100 at 0.5λ after each
  change: 64 iterations, 1.6465721695544. Run: runs/20261103T0855Z-H100SXM-completion-L4-imchi2-eps2e-8
  (predicted 2,500 s, limit 5,000 s). Pod `completion-gpu`, up 08:46Z, TTL 110 min.
- 2026-11-03 09:45Z, step 3: the 4λ run with the wide extension crawled. It became dual-feasible at
  iteration 46 (dense: 71), but from gap 0.025 on its steps fell to 0.01–0.05 with σ near 0.8, where
  the dense run took steps of 0.37–0.7 at the same gap. Stopped at iteration 87; that dual certifies
  **27.702512** (`sparse-ldos`, no correction), a valid bound 0.36% above the exact 27.601784.
  Falsifier at 2λ on the same H100: the wide extension crawls there too (gap 0.06 at iteration 108),
  the CHOLMOD-style extension reproduces the CPU path to 9 digits and stops at 58 iterations
  (12.6933907639), and a new `leaf` rule (merges only supernodes up to 32 columns, so the large
  cliques stay as they are) stops at 63 (12.6933907639) at 4.5 s per iteration against 6.7. So the
  crawl comes from the wide extension's merged large cliques (confidence 0.85; why is open). Runs:
  runs/20261103T0855Z-H100SXM-completion-L4-imchi2-eps2e-8, runs/20261103T0928Z-H100SXM-completion-L2-*,
  runs/20261103T0938Z-H100SXM-completion-L2-leaf-gpu. Next: 4λ with `--relax leaf` on a fresh pod.
- 2026-11-03 10:35Z, **step 3 passed: 4λ end to end on one H100 certifies 27.601783903**
  (`certify sparse-ldos`, certifier 6478382b, no correction; the dense IPM's certificate on the same
  problem is 27.601783939, 1.3e-9 relative higher). Completion IPM with `--relax leaf`, Im χ 1e-2,
  ε 2e-8, X₀ = S₀ = 1000 I: dual feasible at iteration 41 (dense 71), stopped by the primal guard at
  iteration 67, **68 iterations against 95**, 2,908 s wall (predicted 3,500). Mean 43.1 s per
  iteration (median 40.4), about 41 GB on the device, 4.3 GB host RSS. The dense GPU IPM needed an
  H200 for 4λ (20.3 s per iteration with `--lowmem`, 134.6 GB). Mean phases per iteration: block-solve
  passes 18.8 s (predictor 10.0, corrector 5.3, right side 3.5), Schur build 6.0, refinement 4.4,
  dual step length 4.4 (CPU Lanczos), clique step lengths 4.2, next-iterate factors 2.3, **Schur
  Cholesky 2.0** (5% of the iteration). Run: runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf.
  Pod `completion-gpu` down 10:33:44Z, $3.38.
- 2026-11-03 10:35Z, projections from measured scaling, not measured. Per-phase factors from 4λ to
  7λ: solves and passes n × nnz(L) (10.1×; the 7λ fill is chordal_fill's 1.28e7 scaled 1.70× as at
  4λ), Schur Cholesky m³ (28.7×), clique work Σ|C|³ (about 5.4×), the rest about 3–5×.
  - One H100, no symmetry: about 400 s per iteration at 7λ, but the 197 GB Schur matrix does not fit
    one GPU (3 H100 or out-of-core).
  - With mirror symmetry added to the completion IPM (solves halve, Schur Cholesky 8× fewer flops,
    Schur 49 GB, in-place potrf needed): about 180 s per iteration. At 80–110 iterations that is
    4–5.5 h and $16–22 on one H100. Confidence 0.5 within 2×.
  - CPU (c8a.16xlarge, 16 threads, ladder fit N^1.99 from 3λ): 4λ about 620 s per iteration and
    45 GB; 7λ about 1.6 h per iteration and over 200 GB.
  - docs/ml-systems-tricks.md estimated 6 s per iteration at 7λ on the assumption that the Schur
    Cholesky dominates. Measured at 4λ it is 5%. The block solves dominate, and they are bound by
    kernel launches per supernode and bandwidth, not flops. The levers in order: a cheaper corrector
    (the predictor pass is 3 S-solves and 2 X̂-solves per column, 23% of the iteration), batched
    or graph-captured solves over the small supernodes, then mirror symmetry.
- 2026-11-03 10:35Z, night total for this work **$15.10** of the $25 (mirror fork $3.12; completion
  CPU pod $2.91; four H100 sessions $0.56 + $1.04 + $4.09 + $3.38). Ledger pod total $161.70. No pod
  of this work is live: Runpod lists no photonics-bounds pod, and AWS shows only the gcd slots.
