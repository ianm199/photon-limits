# Sources for the Methods section of the paper draft (2026-11-11)

Compiled by a read-only agent from the repo's docs and code, then used to write Section 8 of
`docs/paper-draft-2026-11-11.md`. Paths are relative to the repo's `bounds/` directory. Where
the agent found the docs disagreeing or silent, it says so.

## 1. Forward model
- Units, equation, five-point operator, stretched-coordinate PML: builder/ldos.py:1-24, 137-150.
- PML grading of order 3, sigma_max = -(m+1) ln R / (2 npml h), R = 1e-8 hard-coded, 20 cells of PML and 20 of margin: builder/ldos.py:116-127, 36-39. Only gcd/make_spec_and_y.py:23-39 reads PML_LNR.
- Why ln R = -30: at Im chi 1e-4 and 10 lambda the R = 1e-8 operator has six negative eigenvalues in its passivity form (gain above Im chi/|chi|^2 = 4e-6); zero at ln R = -30: docs/10lambda-negative-eigs-2026-11-09.md, "Low loss: the spec operator is not passive".
- Effect of the regrade: vacuum LDOS 4.3e-7 relative; low-loss values at 3-7 lambda move -0.15%, -0.18%, +0.06%, -0.18%, -0.02%: docs/gcd-calibration.md, "Low loss on the ln R -30 spec". The low-loss series mixes the two gradings: docs/review-2026-11-10-publication-assessment.md 3.3. 1 lambda rebuilt at ln R = -30: 4.573307 against 4.5733051: docs/audit-dossier.md:314.
- Source, normalization, eta = 1 + rho_sca/rho_vac: builder/ldos.py:186-202, 1-24; vacuum power near omega/8: audit/spec_check.py:49.
- Geometry (8 cells to the nearest pixel centre, 7.5 cells to the edge): builder/ldos.py:37, 168.
- Offset and axis families: builder/ldos.py:59-66.

## 2. Relaxation and dual
- Per-pixel identity as two real equalities, m = 2N + 1: builder/ldos.py:11-18, 98-120; certifier/README.md, "The instance".
- Dual, y_nu, bound = offset + scale*kappa*y_nu: certifier/README.md, "dense-ldos mode"; builder/ldos_field.py header.
- Field form, L = [M, -omega^2 Pi, 0], positive definite on null(L): certifier/README.md, "sparse-ldos mode"; builder/ldos_sparse.py:1-27.
- Completion solver's design-field coordinates: docs/sparse-ldos-ipm.md, "Design-field form".
- Epsilon shift, cost about eps*tr X*: completion/field.py:64; docs/precision-research.md, "The model".

## 3. Dense interior point
- HKM direction, Mehrotra corrector, Schur matrix from GEMM products: ipm/README.md; docs/l1-ldos-route.md, "Why the interior-point method works".
- SDPT3 step rule: ipm/ldos_ipm.py:141-154.
- GPU port, FFT products, options: docs/l1-ldos-route.md, "GPU port", "FFT products", "Solver options".
- Largest case (4 lambda, H200, 95 iterations, 7,768 s, about 140 GB, 27.601784): docs/l1-ldos-route.md, "GPU port"; docs/cost-to-frontier.md 1(b).
- Why it stops (about 13 dense n x n matrices): docs/cost-to-frontier.md 2(b).

## 4. Sparse (completion) interior point
- Chordal extension, max-determinant completion, SDPA-C style: completion/cipm.py:1-20. Literature as the repo cites it, from memory: Fukuda-Kojima-Murota-Nakata, SIOPT 11, 2001; Nakata et al., Math. Prog. 95, 2003; Yamashita and Nakata (SDPA-C 7.3, 2015); Vandenberghe and Andersen, Found. Trends Optim. 2015 (docs/ml-systems-tricks.md:295-310, 532-540). Yale appears as Gertler et al., arXiv 2303.17691, and Kuang's thesis, arXiv 2308.08698 (docs/audit-dossier.md:2839-2840, 3008).
- Pattern and dense boundary block: docs/sparse-ldos-ipm.md.
- Supernodes and cliques at 4, 10 and 14 lambda: completion/README.md; docs/2d-10lambda-2026-11-07.md, "10λ probe"; docs/cost-to-frontier.md.
- Schur complement sizes, in-place and out-of-core factorization: completion/README.md; docs/ooc-schur.md, "Design"; iterate match 8e-11 and 36 s at 10 lambda: docs/2d-10lambda-2026-11-07.md.
- Mirror handling: completion/README.md, "--mirror".
- Stopping rules and saved best iterate: completion/cipm.py:179-301, 413-420; docs/l1-ldos-route.md, "Certifying without R".
- Iterations and times at 4, 7, 10 lambda; the 10 lambda stop on schur_not_pd at iteration 64, gap 1.1e-6: docs/cost-to-frontier.md 1(a); docs/2d-10lambda-2026-11-07.md, "Full run".

## 5. Fast GCD
- Method and provenance (dolphindes git 759ef85, arXiv 2504.10469): gcd/fast.py:1-22; gcd/README.md.
- Constraints added per iteration: gcd/fast.py:444-484; docs/gcd-fast.md, "What changed" 5.
- The six changes: docs/gcd-fast.md, "What changed" 1-6.
- --operator spec: gcd/fast.py:535; operator difference 3.9e-6 at 10 lambda: docs/10lambda-negative-eigs-2026-11-09.md, Test 3.
- Constraint counts, memory, times: docs/cost-to-frontier.md 1(c); docs/2d-10lambda-2026-11-07.md section 3; docs/gcd-fast.md, "10λ" and "Projected cost".
- Dual conversion and margins: gcd/make_spec_and_y.py:12-17, 78-79; docs/gcd-calibration.md, low-loss section.

## 6. Certifier
- Guarantee: certifier/README.md, "Guarantee".
- Saddle matrix, inertia, double-double LDL, shifts, Weyl: certifier/README.md, "How positivity on null(L) is proven"; docs/certifier-sharpening.md.
- Element growth and proof error at 7 and 10 lambda: certifier/README.md; docs/certifier-sharpening.md, top table.
- Correction step: certifier/README.md, "Correction"; docs/2d-10lambda-2026-11-07.md section 1.
- Outcomes and refusals: certifier/README.md, "Refusals".
- R-free: certifier/README.md, "Trace bound and R dependence".
- Dense mode memory: certifier/README.md, "Memory and time".
- Run times at 7 and 10 lambda (they differ by machine): docs/cost-to-frontier.md 1(d); docs/certifier-sharpening.md; docs/10lambda-negative-eigs-2026-11-09.md.
- Soundness reviews: docs/certifier-sharpening.md, "Independent review"; docs/2d-10lambda-2026-11-07.md section 1; docs/correctness-audit.md; docs/review-2026-11-10-publication-assessment.md 3.1.

## 7. Second checker
- Language, independence, differences, sparse mode: verify2/README.md (intro, "Differences", "Sparse mode").
- Where it refuses: bundles/README.md; docs/gcd-calibration.md, low loss; docs/10lambda-negative-eigs-2026-11-09.md.
- Agreement digit for digit, 257 certificates: verify2/README.md, results table; docs/correctness-audit.md, "Second certifier".

## 8. Bundles
- Contents and verify.sh: bundles/README.md; bundles/verify.sh header.
- Counts (41 bundles, 18 with a second checker, 14 of those LDOS): docs/bundle-table.md, last line.
- Spec check and its four planted errors: audit/spec_check.py docstring; commit 4b958065.
- Claims that cannot be bundled (3 and 4 lambda fast GCD, 4 lambda dense H200): bundles/README.md.

## 9. Hardware and prices
- GPU prices: ledger.jsonl; docs/cost-to-frontier.md, "Prices". AWS prices: pod/prices.json.
- Headline runs and their costs: docs/cost-to-frontier.md 1(a)-(d); docs/2d-10lambda-2026-11-07.md, "Spend"; docs/10lambda-negative-eigs-2026-11-09.md; ledger.jsonl.

## 10. Limitations the docs state
- Discrete instance, emitter-distance sensitivity (about 15% per cell, half-cell ambiguity about 7%), a fixed design moving 3% from lambda/40 to lambda/320: docs/review-2026-11-10-publication-assessment.md 3.3; docs/correctness-audit.md issue 2.
- Grid refinement range: docs/grid-study-2026-11-10.md section 1.
- The 10 lambda axis instance's 6.5e-6 asymmetry and the 96/4 blend: docs/10lambda-negative-eigs-2026-11-09.md; bundles/README.md.
- Low-loss precision limit: docs/precision-research.md.
- One-checker values: docs/bundle-table.md.
- GCD proof error growing with size: docs/gcd-calibration.md, "The proof error grows with size".

## Not found in the repo
- The CPU model of the AWS c8a machines.
- One clean timing pass at one code version.
- A PML-reflection or continuum-convergence study of the tight 10 lambda bound.
- A Yale matrix-completion citation beyond the two arXiv ids above.
