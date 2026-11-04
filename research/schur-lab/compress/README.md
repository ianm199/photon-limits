# compress: does the Schur matrix M compress (HODLR, HSS, H-matrix)?

Verdict: marginal. M compresses by 5 to 9 times in memory at 10λ with `--mirror` at a tolerance of 1e-10, projected from ranks measured up to 2λ. Below 2λ it barely compresses. It does not save time. Time is the 94% that building M takes, and every construction route evaluates as many rows of M as the full build, or more.

Everything here reads the saved Newton systems of `research/schur-lab/` (see its README). Nothing in `completion/`, `ipm/`, `gcd/` or `certifier/` was edited. Run the scripts with `completion/run.sh`.

## Findings

1. **M has no usable low-rank structure at the tolerances a solve needs.** In a spatial bisection order, the off-diagonal block between the two halves of the design square has rank 10% to 56% of its size at tolerance 1e-6 and 27% to 98% at 1e-10 (table 1). Blocks between well-separated clusters (strong admissibility, gap of one box side) have ranks only 15% to 25% lower than sibling blocks, so an H-matrix gains little over HODLR.
2. **Rank is local.** The rank of a block depends on its size and not on the domain it sits in. At iteration 1 and tolerance 1e-6, a block of 800 rows has rank 133 in the 1λ matrix and 159 in the 2λ matrix. The top-level rank grows as size^0.5 to size^0.65 across domains (116, 229, 373, 617 at sizes 400, 1600, 3600, 6400, iteration 1). Inside one matrix, smaller blocks grow as size^0.7 to size^0.85 (`locality.py`, `fit.py`).
3. **HSS is worse than HODLR.** The rank of a node's whole block row (what nested bases must carry) is about 1.6 times the sibling-block rank at the lower levels. At 1λ iteration 20, a 400-row node has HSS rank 287 at 1e-6 and 396 at 1e-8, out of 400 (`hss_ranks.py`).
4. **The pieces differ.** W = S⁻¹ pieces compress well: top-level rank 55 of 800 at 1e-6 and 105 at 1e-12 (1λ, iteration 20). X̂ pieces do not: 216 of 800 at 1e-6, saturating at 431 (table 3). Late in the run, both collapse to rank 4 at tolerance 1e-6 (1λ, iteration 61), because the huge, nearly rank-4 part dominates the block norm. M inherits its rank from the X̂ pieces through the Hadamard products.
5. **Late iterations compress only against the wrong norm.** At the final iterations the top-level rank of M is 15 (1e-6) relative to the block's largest singular value, and cond(M) is 1e13. Solving with that H gives O(1) error in dy (table 2). A solve needs tolerance 1e-10 to 1e-12 there, which costs 8% to 54% of dense storage at 1λ.
6. **A compressed solve inside the IPM works at 1e-10 and stalls below that at 1λ** (table 4). Tolerance 1e-10 (no refinement) follows the exact trajectory to gap 1e-3 and ends with a certified bound that agrees with the unmodified solver to 4e-10 relative. Tolerance 1e-8 loses primal feasibility at gap 2e-5 and still certifies within 3e-9. Tolerance 1e-6 loses it from gap 1e-2 and certifies 1.5e-5 too high. Mean storage over the run: 0.79 (1e-10), 0.51 (1e-8), 0.28 (1e-6) of dense. Two steps of refinement against the exact M do not help: the stationary iteration diverges in the last iterations, where the HODLR solve is not a contraction. CG preconditioned by the HODLR (at most 40 steps) does not restore primal feasibility either (pinf 8 to 12 at the end), but the dual it produces certifies the unmodified value to 4e-12 (tolerance 1e-8) and 1e-10 (tolerance 1e-6). The bound needs only a dual-feasible y, so it is insensitive to the primal drift that ends these runs.
7. **Building the compression costs at least a full build.** A sampling-based HODLR needs 1.8 to 4.1 times as many rows of M as M has, in early and middle iterations (`sample_cost.py`). A randomized nested-basis construction needs as many products M·v as the top-level rank, which equals 13 to 340 builds at 0.09 to 0.14 of a build each. Only a streamed construction (compute a slab of columns, compress it, discard it) avoids the extra cost. It costs about one build plus the compression and saves memory only. That construction does not exist yet.
8. **As a preconditioner, HODLR is strong where Jacobi fails.** Late in the run (1λ, iterations 48 to 61), HODLR at 1e-8 to 1e-10 brings CG to 2 to 15 iterations where Jacobi-PCG needed 682 to more than 4000 (table 2). Each iteration still costs one M·v (0.09 to 0.14 of a build), and the HODLR itself needs the samples of finding 7. It would be a track 2 ingredient only if M·v got cheaper.

## Tables

All ranks are medians over the sampled blocks of a level, counted as singular values above tol times the largest singular value of the block (block-relative), except where noted. Sizes are rows of M in the child cluster. `completion/run.sh research/schur-lab/compress/summarize.py` reprints these tables from `data/`.

### 1. Top-level block of M, rank / size

| size | N | it | tol 1e-6 | tol 1e-8 | tol 1e-10 | tol 1e-12 |
|---|---|---|---|---|---|---|
| 0.5λ | 400 | 1 | 116/400 (0.29) | 201 (0.50) | 288 (0.72) | 380 (0.95) |
| 0.5λ | 400 | 20 | 223/400 (0.56) | 344 (0.86) | 394 (0.98) | 400 (1.00) |
| 1λ | 1600 | 1 | 229/1600 (0.14) | 415 (0.26) | 636 (0.40) | 1112 (0.69) |
| 1λ | 1600 | 20 | 480/1600 (0.30) | 927 (0.58) | 1332 (0.83) | 1555 (0.97) |
| 1λ | 1600 | 61 | 15/1600 (0.01) | 15 (0.01) | 34 (0.02) | 229 (0.14) |
| 1.5λ | 3600 | 1 | 373/3600 (0.10) | 704 (0.20) | 1090 (0.30) | 1851 (0.51) |
| 1.5λ | 3600 | 20 | 722/3600 (0.20) | 1328 (0.37) | 2025 (0.56) | 2718 (0.76) |
| 1.5λ | 3600 | 68 | 24/3600 (0.01) | 26 (0.01) | 45 (0.01) | 257 (0.07) |
| 2λ | 6400 | 1 | 617/6400 (0.10) | 1134 (0.18) | 1754 (0.27) | 2896 (0.45) |
| 2λ | 6400 | 25 | 1107/6400 (0.17) | 2183 (0.34) | 3397 (0.53) | 4577 (0.72) |

Per level at 1.5λ, iteration 20, tolerance 1e-6 (size: rank): 3600: 722, 1800: 410, 900: 307, 450: 168, 224: 126, 112: 62, 56: 49, 28: 25. Global-norm tolerances (relative to the 2-norm of M) give 10% to 20% lower ranks at 1e-6 and 1e-8 and the same picture.

### 2. Compressed solve of the saved systems (Jacobi-scaled M, HODLR by truncated SVD, leaf 50 rows, tol per block)

Storage is the fraction of the dense (2N+1)² floats. "dy error" is against the exact solve of the same scaled M. PCG and refinement use the HODLR solve as preconditioner against the exact M; a negative count means no convergence within 300 (PCG) or 30 (refinement) steps.

| size | it | role | tol | storage | dy error | PCG its |
|---|---|---|---|---|---|---|
| 1λ | 1 | early | 1e-6 | 0.22 | 4e-8 | 1 |
| 1λ | 1 | early | 1e-8 | 0.36 | 8e-11 | 1 |
| 1λ | 20 | mid | 1e-6 | 0.39 | 9e-7 | 2 |
| 1λ | 20 | mid | 1e-8 | 0.67 | 2e-9 | 1 |
| 1λ | 20 | mid | 1e-10 | 0.89 | 6e-12 | 1 |
| 1λ | 37 | gap<0.5 | 1e-8 | 0.68 | 2e-8 | 2 |
| 1λ | 48 | gap<1e-2 | 1e-8 | 0.55 | 8e-6 | 2 |
| 1λ | 48 | gap<1e-2 | 1e-10 | 0.80 | 3e-8 | 1 |
| 1λ | 59 | gap<1e-6 | 1e-8 | 0.07 | 1.0 | 12 |
| 1λ | 59 | gap<1e-6 | 1e-10 | 0.24 | 7e-2 | 4 |
| 1λ | 59 | gap<1e-6 | 1e-12 | 0.54 | 3e-4 | 2 |
| 1λ | 61 | final | 1e-8 | 0.05 | 13 | none in 300 |
| 1λ | 61 | final | 1e-10 | 0.08 | 0.4 | 15 |
| 1λ | 61 | final | 1e-12 | 0.28 | 7e-2 | 4 |
| 2λ | 1 | early | 1e-6 | 0.14 | 2e-8 | 1 |
| 2λ | 1 | early | 1e-8 | 0.23 | 4e-11 | 1 |
| 2λ | 25 | mid | 1e-6 | 0.21 | 3e-4 | 2 |
| 2λ | 25 | mid | 1e-8 | 0.40 | 1e-7 | 2 |
| 2λ | 25 | mid | 1e-10 | 0.59 | 7e-11 | 1 |

The exact Cholesky of the scaled M differs from the saved dy by 1e-10 at iteration 48, 6e-5 at 59 and 1e-3 at 61, so errors below those are noise. The `abs` mode (tolerance relative to the 1-norm of M) compresses more and solves worse; the full set is in `data/solve_*.json`.

### 3. Top-level rank of the pieces (800 rows, 1λ, iteration 20)

| piece | 1e-6 | 1e-8 | 1e-10 | 1e-12 |
|---|---|---|---|---|
| X̂ (V X̂ Uᴴ) | 216 | 342 | 418 | 431 |
| W (V W Uᴴ) | 55 | 74 | 99 | 105 |

At iteration 61 (final) both are rank 4 at 1e-6 and 1e-8, and X̂ pieces reach 54 to 126 at 1e-12 (`show_pieces.py`).

### 4. Full IPM runs at 1λ with the HODLR solve (`cipm_hodlr.py`)

The solver is `cipm_trace.py` with `factor_schur` and `msolve` replaced. M is still built dense and then compressed, so this tests what Newton steps tolerate. Tolerance is block-relative, Jacobi scaling, no refinement unless stated. Unmodified solver: 63 iterations, dual 3.8100939958513544, certified 3.810093995851.

| run | iterations | stop | gap at stop | pinf at stop | certified bound | vs unmodified | mean storage |
|---|---|---|---|---|---|---|---|
| tol 1e-10 | 61 | primal guard | 8e-8 | 6e-6 | 3.8100939972772 | +4e-10 | 0.79 |
| tol 1e-8 | 68 | stalled | 1e-6 | 1.7e-2 | 3.8100940065745 | +2.8e-9 | 0.51 |
| tol 1e-6 | 68 | stalled | 1.5e-3 | 0.69 | 3.8101527392531 | +1.5e-5 | 0.28 |
| tol 1e-8, 2 refinement steps | 66 | stalled | 3e-5 | 3e-2 | 3.8100940062145 | +2.5e-9 | 0.52 |
| tol 1e-6, 2 refinement steps | 58 | stalled | 3e-4 | 0.28 | 3.8101989286273 | +2.8e-5 | 0.32 |
| tol 1e-8, PCG (at most 40 steps to 1e-8) | 68 | stalled | 1e-2 | 8.4 | 3.8100939958374 | -4e-12 | 0.51 |
| tol 1e-6, PCG (at most 40 steps to 1e-8) | 69 | stalled | 2e-2 | 11.6 | 3.8100939963710 | +1e-10 | 0.27 |

0.5λ: tol 1e-8 follows the exact run to gap 9e-8 (iteration 54), then the primal guard stops it. Its dual is 1.64657217127 against 1.646572169559.

## Projection to 4λ, 7λ and 10λ

`project.py` models rank(s) = min(s, r_ref (s/s_ref)^α), anchored at the top-level rank of the largest measured matrix, with α = 0.5 (growth of the top-level rank across domains) and α = 0.75 (growth inside one matrix). Storage is M·Σ r_l floats plus the dense leaves. The two anchors (2λ iteration 25, the largest rank measured, and 2λ iteration 1) bracket the answer. Peak storage occurs in the middle iterations, so the first is the one that decides memory. Dense reference is M² floats. The ranks of the largest case are extrapolated by 4 to 25 times in size, so the projections carry a factor of two either way.

GB, HODLR / dense, worst-case anchor (2λ, iteration 25), α 0.5 to 0.75:

| tolerance | 4λ | 7λ mirror | 10λ mirror |
|---|---|---|---|
| 1e-6 | 1 to 2 / 21 | 3 to 4 / 49 | 8 to 13 / 205 |
| 1e-8 | 3 to 4 / 21 | 5 to 8 / 49 | 15 to 26 / 205 |
| 1e-10 | 4 to 6 / 21 | 8 to 12 / 49 | 24 to 41 / 205 |
| 1e-12 | 6 to 8 / 21 | 11 to 16 / 49 | 32 to 55 / 205 |

The 2λ iteration-1 anchor gives 12 to 21 GB at 10λ mirror and 1e-10, and the 1.5λ iteration-20 anchor 19 to 38 GB. Factorization flops (Woodbury recursion of `hodlr.py`, relative to a dense Cholesky of M) at 1e-10, 2λ iteration-25 anchor: 1.6 to 2.0 at 4λ, 1.1 to 1.6 at 7λ mirror, 0.5 to 1.1 at 10λ mirror. A compressed factorization saves little time at any of these sizes. The dense Cholesky costs 4% to 20% of a build.

## What would have to be true for this to pay

- The run needs 1e-10, because the tolerances that compress well (1e-6, 1e-8) lose primal feasibility before the gap closes. At 1e-10 the saving is 5 to 9 times at 10λ mirror (24 to 41 GB against 205 GB) and 1.1 to 1.3 times at 1λ.
- The compression has to be built in a stream of column slabs without a dense M, in the solver's block-solve loop. That is new GPU code, and its compress step (randomized range finder or ACA per slab) is not prototyped here.
- Compression error accumulates in the solves where cond(M) is 1e13. The Woodbury solver here reached 3e-4 dy error at tolerance 1e-12 and 1e-3 exact-solve noise at the last iteration. A stable HODLR Cholesky (not written here) would be needed for the last 5 iterations.
- The compressed M of 24 to 41 GB would fit one 80 GB H100. The dense 205 GB M does not.

## Files

| File | What it does |
|---|---|
| tree.py | Spatial bisection tree over the pixels, constraint order (Re and Im of each pixel adjacent, t last) |
| ranks.py, show_ranks.py | Singular values of weak (sibling) and strong (well-separated) blocks of M and of its pieces, per level, four tolerances |
| hss_ranks.py | Rank of whole block rows of M |
| fit.py, locality.py | Top-level rank against size, exponent fits; rank against block size across domains |
| hodlr.py | Symmetric HODLR from a dense matrix by truncated SVD, recursive Woodbury solver, PCG and refinement |
| solve_test.py, show_solve.py | Storage, dy error and preconditioner quality at a saved iteration |
| cipm_hodlr.py, run_hodlr.sh | The IPM with the compressed solve, in resumed chunks. Environment: `HODLR_TOL`, `HODLR_MODE`, `HODLR_REFINE`, `HODLR_SCALE` |
| certify_hodlr.sh | Certify the y of a compressed-solve run |
| sample_cost.py, project.py | Rows of M a sampling construction needs; storage and flop projections |
| summarize.py | Reprints the tables from `data/` |
| data/ | `ranks_*`, `hss_*`, `solve_*` JSON; `hodlr/<run>/` traces, results, certificates. `state.npz` and `y*.npy` are gitignored |

## Reproduce

    export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
    completion/run.sh research/schur-lab/compress/ranks.py 1 mid --strong --maxper 4
    completion/run.sh research/schur-lab/compress/solve_test.py 1 mid --scale jacobi
    research/schur-lab/compress/run_hodlr.sh L1-r10 field-L1-imchi2 100 research/schur-lab/data/L1/geometry.npz 1e-10 rel 0
    research/schur-lab/compress/certify_hodlr.sh L1-r10
