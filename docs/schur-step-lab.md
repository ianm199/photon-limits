# Schur step lab: matrix-free and compressed Newton steps

The completion IPM (`completion/`) builds a dense Schur matrix M at every Newton step. M has (2N+1)² entries for N pixels. That is 21 GB at 4λ, 49.5 GB at 7λ with `--mirror`, and about 205 GB at 10λ with `--mirror`. This lab tested two ways to avoid holding M: matrix-free Newton steps (preconditioned CG on M·v products) and hierarchical compression of M (HODLR, HSS, H-matrix). A third experiment combined them.

The certificate is unaffected by any of this. The Rust certifier proves whatever dual the solver returns, so only solver time and memory are at stake.

## Summary

- Matrix-free steps lose by 2 to 4 orders of magnitude in time, and the gap widens with size. Verdict: dead. A verifier reran the key measurements and upheld it.
- Compression saves memory only, and less than first reported. A verifier found a bug in the 10λ projection. After correction, the compressed bytes at 10λ shrink 2.1 to 4.2 times (49 to 96 GB), not 5 to 9 times. The solver that exists stores more than dense M once its factorization data is counted. There is no time saving. Verdict as submitted: marginal. Verdict after correction (my reading): not worth building next.
- The combination (a low-accuracy HODLR of M as the preconditioner for CG on the exact M·v) fixes the iteration count and fails on construction cost. It is 200 to 850 times slower than the direct step on one CPU thread, and 2,700 to 29,000 times slower on an H100 by the cost model. Verdict: dead. No verifier ran on this track, so its numbers are the author's.
- On the H100, the Schur step is about 19% of an iteration at 4λ (8.0 s of 43.1 s). Block-solve passes are 44%. Even a free Schur step leaves most of the iteration untouched.
- The best route to tight 10λ on one or two GPUs keeps M dense in fp64 and solves the placement problem. See "Recommendation".

## What was measured

All runs were on the desktop, niced, threads pinned to 8 or fewer, each under about 2 minutes. No cloud pods were used.

- **Instances.** Field-form LDOS at 0.5λ, 1λ, 1.5λ and 2λ with Im χ 1e-2 (N = 400, 1,600, 3,600, 6,400 pixels; M is 801, 3,201, 7,201, 12,801 square).
- **Saved Newton systems.** `research/schur-lab/` holds M, the right sides, the solves and the factors that apply M·v, saved at several iterations of real runs. The 2λ run saved only iterations 1 and 25. The run stopped at iteration 41 (gap 0.05).
- **Cost of M·v.** One M·v costs 0.14 to 0.25 of a build of M on a CPU thread (the verifier measured 0.156 at 1λ at the final iteration). The operator is M·v = A(X̂ A*(v) W), and X̂ and W = S⁻¹ exist only as sparse factors. Each M·v therefore solves with both factors against all n columns. The H100 figure of about 0.65 of a build comes from a cost model (4 s per M·v and 6 s per build at 4λ). It was not measured on a GPU.
- **Conditioning of M.** cond(M) is 1e2 at iteration 1, 1e4 to 1e8 in the middle of the run, and 1e11 to 1e15 at the end.
- **End-to-end runs.** Solver copies replaced the Cholesky of M with PCG or a compressed solve, and the Rust certifier checked the resulting dual. The unmodified control certifies 1.6465721695587446 at 0.5λ and 3.810093995851355 at 1λ.

## Track 2: matrix-free Newton steps

**Result.** Verdict: dead. PCG on M·v costs 10 to 50 times more than building M, and the ratio worsens with size.

- M is positive definite at every saved iterate, so CG applies. MINRES has no role.
- Preconditioners tried: none, diagonal, block-Jacobi (2×2, 4×4, 8×8 pixel patches), Nyström on the Jacobi-scaled M (ranks 10, 50, 200, and rank 50 with one power step), and a structure preconditioner built from the top eigenvectors of X̂ and S⁻¹.
- Iterations at the first Newton step with diagonal PCG to relative 1e-8: 13, 19, 24 and 28 at 0.5, 1, 1.5 and 2λ. Mid-run it needs 46 to 101. Late in the run Jacobi-PCG fails (more than 1,500 iterations at 1λ). The best Nyström preconditioner needs 44 iterations at 0.5λ and 363 at 1λ at the final iteration.
- An oracle that deflates the 200 smallest and 200 largest eigenpairs exactly needs 12 iterations at 0.5λ and 61 at 1λ at the final iteration. No preconditioner of the low-rank-plus-diagonal family can beat that.
- Break-even against the direct step is about 8 M·v per Newton step on one CPU thread (a build is 7.1 M·v) and about 2 on the H100. The best preconditioner needs 20 to 35 builds per step late at 0.5λ and 120 to 127 late at 1λ. The direct step costs 1.05 to 1.22 builds.
- End to end at 1λ with the structure preconditioner: 68 iterations against 63, certified 3.81009399584, 24,762 M·v in total. That is about 370 M·v, or 52 builds, per step. At 0.5λ five preconditioner configurations certify 1.6465721696 in 58 to 63 iterations.

**Verifier verdict: upheld, with these contested or qualified points.**

- The "3e-12 below the control" wording is relative. The absolute gap at 1λ is 1.2e-11.
- The 24,762 M·v at 1λ excludes the 1,600 M·v spent building the structure preconditioner. With them the cost is about 393 per step. The conclusion does not change.
- Primal infeasibility in the 1λ run ends at 2.9e-6 (control 1.5e-8). It contracts until about 1e-9 and then drifts up. The solver stops on the gap, and the dual still certifies.
- The "9 outlier eigenvalues" claim holds at 0.5λ only. At 1λ final, removing the top 9 leaves cond 6.6e12. The late-run difficulty at 1λ is the small end of the spectrum, so the argument rests on the oracle result.
- Projections past 2λ are extrapolations. The growth exponent of M·v per step is assumed (0, 1 or 2), not measured. The sign (matrix-free loses) is robust because even zero growth is 160 to 200 times slower than direct.
- Untested: reusing one Nyström or deflation space across consecutive Newton steps. The saved iterates are not adjacent, so this could not be checked.
- The verifier did not finish a full 1λ end-to-end rerun (load average 12 to 23, killed at iteration 30). It verified the saved totals, re-ran the certifier on the saved dual, and reran the PCG counts. It also ran a loose-tolerance end-to-end at 0.5λ (relative 1e-3): 88 iterations and 4,513 M·v against 61 iterations and 2,797 M·v. Loosening the tolerance adds work.

## Track 3: hierarchical compression

**Result as submitted.** Verdict: marginal. M barely compresses at the tolerances a solve needs.

- The top-level off-diagonal block of M has rank 10% to 56% of its size at tolerance 1e-6 and 27% to 98% at 1e-10. At iteration 1 and 1e-6 the ranks are 116/400, 229/1,600, 373/3,600 and 617/6,400 at 0.5, 1, 1.5 and 2λ.
- Strong admissibility (H-matrix) gains 15% to 25% over HODLR. HSS ranks are about 1.6 times the HODLR sibling ranks, so HSS is worse.
- The X̂ pieces carry the rank (216 of 800 at 1e-6). The W pieces are low rank (55 of 800).
- A HODLR solve with a Woodbury solver, used inside the full 1λ IPM at tolerance 1e-10, certifies 3.8100939972772, which is 4e-10 relative above the control. Mean storage is 0.79 of dense. Tolerance 1e-8 certifies 2.8e-9 relative above and tolerance 1e-6 certifies 1.5e-5 above. Both lose primal feasibility late. Two refinement steps against the exact M diverge. CG preconditioned by the HODLR certifies the exact value to 4e-12 at 1e-8, but the primal drifts (infeasibility 8).
- Late iterations (cond 1e13) need tolerance 1e-10 to 1e-12 for an accurate dy.
- Building the compression costs at least one full build. Sampling needs 1.8 to 4.1 times as many rows of M as M has. A nested-basis construction needs 13 to 340 builds' worth of M·v products.
- As submitted, the 10λ projection at tolerance 1e-10 was 24 to 41 GB against 205 GB dense.

**Verifier verdict: not upheld.** The verifier reproduced the measured ranks, the certified values and the 1λ end-to-end run. The central memory claim did not reproduce.

- **Projection bug.** `project.py` sums `sn * r` over levels, where `sn` is the size of one node. It omits the 2^level node count, so every level below the top is under-counted. With the factor restored, the model reproduces measured storage at the anchor (0.92 against 0.89 measured at 1λ iteration 20; 0.56 to 0.64 against 0.59 at 2λ iteration 25). The shipped code gives 0.60 and 0.38. The flop projection uses 2^level correctly.
- **Exponent.** The top-level rank exponent inside one matrix at tolerance 1e-10 is 0.83 to 0.95, not the 0.5 to 0.75 used in the projection. The rank-to-size fraction at 1e-10 flattens: 0.83, 0.56, 0.53 at 1, 1.5, 2λ.
- **Factored memory.** The Woodbury solver stores Ya, Yb (the size of U, V) and a 2k × 2k LU capacitance per node. At 1λ iteration 20 and tolerance 1e-10, the compressed form is 0.89 of dense and the factored form is 3.33 times dense.
- **Anchor.** The projection anchors on one iteration at 2λ (iteration 25, gap 0.9994, still in the infeasible start-up phase). The peak-iteration claim is checked at 1λ only.
- **End-to-end stop.** The 1λ run at 1e-10 stops by the primal guard at gap 8.3e-8 and infeasibility 5.9e-6, short of the solver's own stopping rule. "Follows the exact run" holds up to gap about 1e-3. Mean storage 0.79 is an average. Peak storage is 0.92, and the peak sets memory.
- **Falsifier arithmetic.** A constant rank fraction of 0.53 gives 0.35 of dense in this symmetric HODLR (about 73 GB), not 0.5 (about 100 GB). That does not rescue the claim.

**Corrected numbers (tolerance 1e-10, from the verifier).**

| Quantity | Claimed | Corrected |
|---|---|---|
| 10λ mirror, compressed bytes | 24 to 41 GB (5 to 9 times) | 49 to 96 GB (2.1 to 4.2 times); 71 GB at exponent 0.75 |
| 10λ mirror, Woodbury-factored | not counted | about 130 to 280 GB (dense is 205 GB) |
| 10λ mirror at tolerance 1e-8 / 1e-6 | 15 to 26 / 8 to 13 GB | 32 to 62 / 17 to 31 GB |
| 7λ mirror, compressed | 8 to 12 GB | 16 to 24 GB |
| 4λ, compressed | 4 to 6 GB | 8 to 11 GB |

The mirror-symmetry and flop figures are unchanged: factorization costs 1.6 to 2.0, 1.1 to 1.6 and 0.5 to 1.1 times a dense Cholesky at 4λ, 7λ mirror and 10λ mirror. The files `research/schur-lab/compress/README.md` and `compress/project.py` still carry the uncorrected numbers.

## Combination: HODLR as the preconditioner for CG on the exact M·v

**Result.** Verdict: dead. The author's code builds a symmetric HODLR using only products M·Ω (adaptive randomized range finder per level, one projection batch, every column charged as a product). It factors the HODLR with diagonal shifts to keep it positive definite and runs PCG on the exact M.

- **Iterations.** With a fresh HODLR, PCG is nearly independent of size. Predictor plus corrector needs 2 to 3 iterations early, 3 / 5 / 5 / 12 mid-run at tolerance 1e-4 (0.5 / 1 / 1.5 / 2λ), and 4 / 8 / 8 at gap below 1e-2 with tolerance 1e-8. This meets the Track 2 target of about 8 M·v per step. Jacobi needs tens to thousands.
- **Cost.** The HODLR itself costs 300 to 16,000 products. At 1λ and tolerance 1e-4 it takes 869 products early, 1,178 mid-run and 762 at gap 8e-3. At 0.09 build per product, 1,178 products are 106 builds against 1.26 for the direct step. Products grow like L^1.0 to L^1.6.
- **Reuse.** After one Newton step a stale HODLR raises PCG from 3 to 8 iterations to 30 to 90 (gap above 0.5) and 100 to 300 near the end. Rebuilding every fifth step gave 165 M·v per step against 21, and capped 38 solves.
- **Late run.** At 1.5λ with gap below 1e-6, no tolerance down to 1e-12 converged the predictor in 400 iterations. Positive-definite repair needs diagonal shifts of 1e-6 to 1e-5.
- **Row-sampled construction** instead of products costs 0.43 to 1.0 build at 1λ (capped at building every row). That equals the direct step's time with less memory.

End to end at 1λ, all four runs certify (control 3.810093995851355):

| Run | Builds per step | Iterations | Certified bound | Relative to control |
|---|---|---|---|---|
| sched-R1 (rebuild every step) | 163 | 65 | 3.8100939958880851 | +9.6e-12 |
| auto-R1 | 109 | 70 | 3.810093995842404 | -2.3e-12 |
| auto-R3 (rebuild every 3rd step) | 93 | 65 | 3.810093996213388 | +9.5e-11 |
| sched-R5 (rebuild every 5th step) | 58 | 76 | 3.81009399584 | -2.2e-12 |

For comparison, Track 2's best run is 52 builds per step and the direct step is 1.22.

**Verifier verdict: none.** The combination ran without a verifier. Its own caveats:

- PCG runs on the assembled M, not on the true operator. The two differ by 1e-7 to 1e-6 of ||b|| in the last iterations.
- The Jacobi scaling uses the exact diag(M), which a matrix-free code does not have. A diagonal read from a tolerance-1e-2 peel matches mid-run, and is worse late (400 iterations against 173 to 192 at 1λ iteration 61).
- The 2λ late iterations were not measured (iteration 44 was stopped as too slow under load).
- The H100 numbers charge one product as one M·v with no batching discount on the GPU.
- The memory fractions (0.15 / 0.11 / 0.08 at tolerance 1e-4; 0.85 / 0.64 / 0.58 at 1e-10, mid-run at 1 / 1.5 / 2λ) come from a power-law fit of measured fractions at three sizes, not from the buggy Track 3 model. The 1e-10 figure at 10λ (47 GB) matches the low end of the corrected Track 3 range (49 GB). The fraction was flattening at 2λ, so I treat 47 GB as optimistic.

## Projected cost per Newton step

"Step" here means the Schur step: build M and solve with it. It excludes block-solve passes, clique step lengths and the rest of the iteration. Sizes: 4λ without mirror, 7λ and 10λ with `--mirror`. Dense times are a throughput model on an H100 (build plus Cholesky, 8 s at 4λ matches the measured 6.0 plus 2.0 s). A 10λ matrix does not fit one H100, so the 10λ times describe the work, not a placement.

**Memory (GB)**

| Size | Dense M | Matrix-free (resident) | HODLR, tolerance 1e-10 | Combined (preconditioner at tolerance 1e-4 to 1e-10, plus workspace) |
|---|---|---|---|---|
| 4λ | 21 | 1.9 | 8 to 11 (factored form not computed) | 3 to 10 |
| 7λ mirror | 49 | 6.0 | 16 to 24 (factored form not computed) | 7 to 20 |
| 10λ mirror | 205 | 12.2 | 49 to 96 compressed; 130 to 280 factored | 16 to 59 |

The matrix-free workspace is 4 copies of the 164-per-row E' data plus 8 buffers of n × 512 complex numbers. The Track 3 column is the verifier's corrected range. The combined column adds the matrix-free workspace to the author's fitted preconditioner storage (4λ: 0.9 to 8.1 GB, 7λ: 1.2 to 13.8 GB, 10λ: 3.6 to 47 GB).

**Time per step on one H100 (seconds, cost model)**

| Size | Dense | Matrix-free (M·v per step grows as L^0 / L^1 / L^2) | HODLR, direct solve | Combined (products grow L^1.3 to L^1.8) |
|---|---|---|---|---|
| 4λ | 8 | 1,478 / 5,913 / 23,653 | 8 or more | 21,864 to 48,879 |
| 7λ mirror | 38 | 7,466 / 52,259 / 365,812 | 38 or more | 226,561 to 685,539 |
| 10λ mirror | 187 | 31,093 / 310,931 / 3,109,313 | 187 or more | 1,495,670 to 5,478,998 |

On a single CPU thread the same step costs, in builds of M:

| Size | Dense | Matrix-free | Combined |
|---|---|---|---|
| 4λ | 2.0 | 52 to 828 | 497 to 1,173 |
| 7λ mirror | 4.2 | 52 to 2,535 | 1,014 to 3,280 |
| 10λ mirror | 7.4 | 52 to 5,174 | 1,605 to 6,321 |

How to read these:

- At 10λ, matrix-free needs about 12 GB but takes 8.6 hours per step at best (zero growth in iteration count). For about 100 steps the best case is 36 days, against about 5 hours for the dense Schur step. The matrix-free slowdown against dense is 185 to 2,960 times at 4λ, 196 to 9,600 times at 7λ and 166 to 16,600 times at 10λ.
- HODLR direct has no time column worth filling. The build is at least one full build of M (sampling would need 1.8 to 4.1 times the rows of M, which caps at one full build), and the factorization costs 0.5 to 1.1 times a dense Cholesky at 10λ.
- The combination makes the whole step fit one 80 GB H100 at 10λ (16 to 59 GB). It does so at a cost of 4 orders of magnitude in time per step.
- All sizes past 2λ are extrapolations from 0.5 to 2λ. Confidence is 0.8 to 0.9 on the sign (the alternative loses) and 0.5 within 3 times on the magnitude.

## Recommendation for tight 10λ and a first 3D slab on one or two GPUs

The ranking uses this lab's results plus the measured 4λ phase times in `docs/overnight-2026-11-03.md` and the plan in `docs/ml-systems-tricks.md`. Items 1 to 3 are untested here. Confidences are mine.

1. **Keep M dense in fp64 and fix its placement (confidence 0.6 that it works).** At 10λ with `--mirror`, M is 205 GB. Two H200s (282 GB) hold it with a distributed in-place Cholesky. One H200 can hold the factor in host RAM with a tiled out-of-core Cholesky, which `docs/ml-systems-tricks.md` (idea 4) estimates as roughly balanced between PCIe traffic and compute at 25 GB/s. The modeled Schur step is 187 s, so 100 steps cost about 5 hours of Schur work. This is the only route the lab leaves standing. Falsifier: a tiled Cholesky on one H200 running at less than half of in-core speed, or a distributed potrf that cannot fit the other iteration objects next to M.
2. **For the 3D slab, use the second mirror (confidence 0.5).** A source beside a slab at mid-height and mid-width has two mirrors. `docs/ml-systems-tricks.md` estimates the slab's Schur matrix at 540 GB without symmetry and about 34 GB with an order-4 group, which fits one GPU. The 2D LDOS instances have only one mirror (`completion/mirror.py`), so this does not help 10λ in 2D. Compression would likely do worse in 3D, where block ranks grow faster with block size than in 2D. That is a guess, not a measurement. Falsifier: top-level rank of a 3D slab M at small size above 0.5 of block size at tolerance 1e-6.
3. **Spend the next effort on the other 80% of the iteration (confidence 0.7).** At 4λ on the H100 the block-solve passes take 18.8 s of 43.1 s and the Schur step takes 8.0 s. At 7λ mirror the projected iteration is 180 s, of which the Schur step is 38 s. The levers already named in `docs/overnight-2026-11-03.md` are a cheaper corrector, then batched or graph-captured solves over the small supernodes.
4. **Run the 3λ rank check before building a streamed compressed solver (confidence 0.25 that compression then pays).** Compress the top-level block of M at 3λ iteration 25 (M is 28,801 square, about 6.6 GB). The rank at tolerance 1e-10 must be below about 5,500 for any memory saving to survive at 10λ. If it is, the remaining bet is a streamed construction (compute a slab of columns, compress it, discard it) and a stable HODLR Cholesky. Neither exists. A bound a few 1e-6 above optimum is useful in practice, and tolerance 1e-6 certified 1.5e-5 relative above the control at 1λ. That makes a loose-tolerance compressed solve the one compression variant worth a later look. It saves memory only.
5. **Drop matrix-free CG and the HODLR-preconditioned combination (confidence 0.85), unless the GPU batching check says otherwise.** The one cheap check that could reopen them is the time of a batch of 512 M·v products on a GPU against the time of the Schur build. If it is under 5 times the build, a product costs about 0.01 build and the combination's construction cost falls by about 9 times. It needs a pod, so it is deferred.

Fp32 Cholesky with iterative refinement does not change this ranking. cond(M) at 1λ is 1.9e6 at iteration 20, 9.8e7 at iteration 37, 7.4e11 at iteration 59 and 6.4e13 at iteration 61. Single precision could serve early iterations, but the last iterations need fp64, so the peak memory is unchanged.

## Falsifiers and outcomes

| Track | Falsifier | Outcome |
|---|---|---|
| Matrix-free | A preconditioner or Krylov recycling reaches about 8 M·v or fewer per step at gap below 1e-2 at 1λ or larger, on a measured system | Not met by any preconditioner measured. Exact deflation of 200 + 200 eigenpairs needs 48 to 73 iterations per solve late at 1λ. The verifier's reruns agreed within a few percent (Nyström-50 with one power step: 364 against 363). Verdict stands |
| Matrix-free | M·v costs under about 0.03 of a build | Not met. Measured 0.14 to 0.25 on CPU; 0.65 on the H100 by model |
| Matrix-free | A nearly exact preconditioner from the compression track | Met on iteration count by the combination (7 M·v per step), failed on construction cost |
| Matrix-free (verifier) | Loosening the tolerance rescues the method | Refuted. At 0.5λ, relative 1e-3 took 88 iterations and 4,513 M·v against 61 and 2,797 |
| Compression | Rank fraction at 10λ stays near the 2λ value (0.53 at 1e-10), so storage is about 100 GB | Not run directly. The 3λ rank check exceeds the 2-minute desktop budget. The corrected projection with exponent 0.93 gives 96 GB, at the falsifier. The verifier's arithmetic puts a constant 0.53 fraction at about 73 GB |
| Compression | Streamed slab construction costs less than one build | Not tested |
| Compression (verifier) | The projection model reproduces measured storage at its own anchor | Failed as shipped (0.60 and 0.38 against 0.89 and 0.59 measured). Passes with the 2^level node count restored |
| Combination | The HODLR preconditioner builds for about 0.5 build or less at 1λ and above | Not met. The minimum is 58 products (about 5 builds) at tolerance 1e-4 and 700 to 1,200 for the peeled version |
| Combination | One HODLR reused across 10 or more Newton steps without PCG count rising | Not met. One stale step raises PCG from 3 to 8 iterations to 30 to 90 |
| Combination | A batch of 512 M·v products on a GPU costs under 5 times the Schur build | Not run (needs a pod) |
| Combination | Storage fraction stops falling beyond 2λ | Not tested. The fit slope (-0.56 at 1e-10) rests on three sizes, and the fraction was flattening at 2λ |

## Reproduce

Run from `research/schur-lab/` with `completion/run.sh`. Sources and saved results are in `mf_*.py` and `data/mf/` (matrix-free), `compress/` and `compress/data/` (compression), and `combo/` and `combo/data/` (combination). The commits are `da4236c` (matrix-free), `35eaddf` (compression) and `d3e271e` (combination). Nothing in `completion/`, `ipm/`, `gcd/` or `certifier/` was edited. The verifiers' scratch files are outside the repository.
