# Claims ledger: "Scaling 2D photonic limits"

Started 2026-11-21. One row per claim the paper makes. A claim goes in the paper only with the
evidence named here. Numbers come from `paper/data/` (run `pod/py.sh paper/build_data.py`).

The paper's frame: progress toward making computed photonic bounds scalable, measured against
what the field itself has said and done. It does not claim scale is solved.

Status words: **proven-2** (proof bundle, two independent checkers), **proven-1** (proof bundle,
one checker), **certified, no bundle** (a certificate exists in a run folder; no bundle yet),
**measured** (a recorded run time or cost), **scored** (a design scored by a fresh solve),
**projected** (a model, not run), **cited** (a statement about someone else's paper).

## A. What the field says and has done

| # | Claim | Source | How well checked |
|---|---|---|---|
| A1 | The field's 2026 tutorial lists three open challenges for automated bounds and puts scale first | Miller and Monticone, arXiv 2605.24738 v1, section 5.3, about p. 102 | Verified against the saved full text |
| A2 | Standard SDP solvers scale as N^3.5 or N^4 | Same, about p. 97 | Verified against the saved full text |
| A3 | The Yale group asks when their method will be viable on large 2D square regions and in 3D | Gertler, Kuang, Christie, Li, Miller, Sci. Adv. 11, eadl3237 (2025) | Verified 2026-11-21 against the full text (PMC11706238), Discussion section. The next sentences give two reasons: "First, the solution rank is not bounded by a small constant…" and "Second, standard SDP solvers… N^3.5 or N^4… Yet, there is auspicious recent progress" |
| A4 | Stanford 2022: 400 design pixels, first-order solver, bound 0.981 against a 0.966 design | Angeris, Diamandis, Vučković, Boyd, arXiv 2204.05243 | Reproduced from their code; journal reference not verified |
| A5 | DTU 2024: 1,849 design variables with a commercial interior-point solver; the authors say they are limited to small sizes | Dalklint, Christiansen, Sigmund, arXiv 2410.20375 | Read 2026-11-21 (arXiv HTML, first 100,000 of 118,908 characters, through a summarizing fetch; re-check quotes against the PDF). Sec. 7: "Using the proposed solution method, we are limited to small problem sizes and certain optimization problems." Sec. 7.1: "we cannot guarantee the tightness of the computational bounds presented herein due to the numerics involved." Sec. 6.1.2: at 1,849 design variables the bound solve passes the topology-optimization time; MOSEK through CVX. Design-to-bound gaps: 0.07% and 0.33% on the mode converter (two different objectives), 53.64% to 94.58% on the plate. **Re-checked against the PDF 2026-11-22** (docs/lit-review/2026-11-22-quote-recheck.md): both quotes exact (Sec. 7 and 7.1, p. 27); the sentence is "Already at Ld = 0.5 µm, which corresponds to 1849 design variables, the time to solve the bound optimization problem passes the time to solve the topology optimization problem" (Sec. 6.1.1, p. 18); 1,849 is the largest case; the plate uses a 30 × 30 mesh "due to the extensive memory requirements of the bound problem"; no validity check is described. A journal version is likely Struct. Multidisc. Optim. 68, 144 (2025), matched by authors and topic only |
| A6 | Yale 2025: sparse decomposition, an operator of 8,400 rows on a lens 100 λ long and 0.06 λ thick | Gertler et al., as A3 | Verified 2026-11-21: "8400 × 8400" and "slightly more than 10,000 s, under 3 hours" are exact; the width is "approaching 100λ"; the 0.06 λ thickness is the smallest thickness in the Fig. 3 caption; hardware for that run is not stated. Designs "almost exactly coinciding with (but not exceeding) the bounds" at four points of Fig. 3B. No validity check described in the main text (supplement not read) |
| A7 | Princeton 2025: few-constraint method to a 6 λ square, 57,600 pixels, at Im χ = 1e-4 | Chao, Amaolo, Molesky, Rodriguez, arXiv 2504.10469; Opt. Express 34(5), 7337 (2026) | arXiv v1 full text read 2026-11-21: "system matrices with size up to 57600 × 57600"; "up to 10 changing generalized constraints" (App. B.4); d = 0.2λ with no reference point stated; designs are grey ("Note the lack of feature size filtering or binarization…"); designs "approach the fundamental performance limits to within a factor of two". **Corrected:** no wall-clock time or hardware is given, so "about an hour at 4 λ" must not be cited. The journal version could not be opened (captcha). Bound values per size appear only in Fig. 2a. **PDF re-check 2026-11-22:** v1 is the only arXiv version; d = 0.2λ is measured from the L × L design region (Fig. 2 caption), which matches our 8 cells to the nearest pixel centre and 7.5 cells to the edge only under the pixel-centre reading; the text gives no wall-clock time or hardware. **Corrected again 2026-11-22:** the paper's Fig. 5 (App. B.4) is a timing figure whose markers decode to 3,751 s for GCD at 4 λ (docs/g5b-princeton-reference.md), so "about an hour at 4 λ, read off Fig. 5" is right and the 2026-11-21 note that it "must not be cited" was wrong. The same figure shows bounds of 864 to 1,052 at 4 λ against about 1,300 in Fig. 2a and our 995 design, so the two published figures are not one instance |
| A8 | Morrison et al. 2026: per-pixel relaxation with a trace penalty, MOSEK interior point with chordal decomposition, on 2D slices of four silicon photonic devices; 8.7e6 to 2.1e7 free variables in 0.65 to 3.3 CPU-hours on a workstation; the result seeds a design and no value is reported as a bound; they call 3D "an open scalability challenge" | Morrison, He, Zhai, Ma, PR Applied 26, 034051 (2026) | Read in full (author copy), docs/lit-review/2026-11-06-certificates-and-convergence.md item 6. The Berkeley affiliation is from the lab's page; Crossref says only "University of California" |
| A9 | Kuang's thesis puts local-constraint SDPs at O(N^4) and not past N of about 1,000 | Kuang, arXiv 2308.08698 | Full text read 2026-11-21. **Corrected:** Sec. 3.5.1, p. 35 says the "bound scales as O(N^4) with N being the number of grid points"; the N beyond 10^3 limit is in the Conclusion, pp. 82–83, attributed to standard interior-point methods. The thesis names Burer–Monteiro and Frank–Wolfe as routes to N = 10^7 |
| A10 | No published bound of this kind was computed on a GPU, and none describes a check that its reported value is a valid bound | About 35 literature searches (docs/lit-review/) | A failed search is weak evidence. Read 2026-11-21 (HTML through a summarizing fetch; re-check quotes): Lee, arXiv 2608.08492, is on plasmonic solar chemistry, not inverse design. It says "A dual largest-eigenvalue correction ensured positive-semidefinite slack" and calls the results "certified upper bounds". That is a shift in floating point with no rounding-error bound. Our claim must therefore be worded as proofs in bounded arithmetic, and must cite this paper. **PDF re-check 2026-11-22:** both phrases exact; the largest SDP bound is a nine-voxel benchmark; the arithmetic and solver are not stated |

| A11 | A 2025 topology-optimization paper reports a design 2.9 times below the bound at 3 λ with ε = 6 + 1e-4 i and Q near 39,000, using eigenfrequency tracking | Shaker, Martinez de Aguirre Jokisch, Chao, Johnson, "Eigenvalue-accelerated LDOS optimization of high-Q optical resonances", arXiv 2511.16643, Sec. 6.1 | Read 2026-11-21 (HTML through a summarizing fetch; re-check quotes). **PDF re-check 2026-11-22:** the paper calls it "the same 3λ0 × 3λ0, 0.2λ0 separation, ε = 6 + 10−4 i design problem" as the Princeton benchmark (Sec. 6.1, p. 22), "about 2.9× below the theoretical bound", Q ≈ 39000. Whether that design is binary is not stated. Published as Opt. Express 34(5), 7629 (2026) |

## B. What we did

| # | Claim | Evidence | Status |
|---|---|---|---|
| B1 | Tight bound (one multiplier per pixel) at every size from 0.5 to 7 λ on the axis family, Im χ = 1e-2: 1.6830, 4.2121, 12.899, 20.760, 27.748, 33.264, 38.429, 43.083 | Bundles `ldos-L{0p5,1,2,3,4,5,6}-axis-imchi2-completion`, `ldos-L7-axis-imchi2-completion-eps1e-10` | proven-2 at every size from 0.5 to 6 λ (the 2, 3, 5 and 6 λ second checks were run on the desktop on 2026-11-22 and recorded in the bundles); proven-1 at 7 λ, where the second checker refuses the sharp dual |
| B2 | (closed 2026-11-21) The 0.5, 1 and 4 λ values now have bundles, each re-proven by both checkers and matching its original certificate to the last digit | Bundles `ldos-L{0p5,1,4}-axis-imchi2-completion` | proven-2 |
| B3 | 7 λ, 78,961 pixels, with two checkers: 43.623 | Bundle `ldos-L7-axis-imchi2-completion-eps2e-8` | proven-2 |
| B4 | 7 λ tight solve: 67 minutes on one H100, $4.47 | docs/cost-to-frontier.md 1(a) | measured. This is the shift 2e-8 solve that certifies 43.623; the shift 1e-10 solve that certifies 43.083 took 4,267 s and $4.73 |
| B5 | Tight solve time grows as pixels^1.38 ± 0.06 from 6,561 to 58,081 pixels; slopes between neighbouring sizes rise to 1.8 and 1.9 at 7 and 10 λ; 1.52 ± 0.07 over all seven runs (paper/figures.py prints these) | paper/data/costs.json; fit in docs/cost-to-frontier.md 2 | measured, four points from one session plus three from older code and a second GPU type. **Soft: mixed versions** |
| B6 | Few-constraint bound at 10 λ, 160,000 pixels: 56.403 (Im χ 1e-2), 3,376.67 (Im χ 1e-4) | Bundles `ldos-L10-imchi2-gcd-eps1e-7`, `ldos-L10-imchi4-gcd-lnR30` | 56.403: proven-2 (second check inside the bundle since 2026-11-21). 3,376.67: proven-1 |
| B7 | Few-constraint bounds at Princeton's loss from 3 to 7 λ: 695.68, 1,167.92, 1,610.41, 2,019.84, 2,395.20 | Bundles `ldos-L{3..7}-imchi4-gcd-lnR30` | proven-1 |
| B8 | Tight bounds at Princeton's loss: 1.6531, 4.5733, 205.116 (0.5, 1, 2 λ), 687.16 (3 λ) | Bundles `ldos-L0p5-imchi4-lowloss`, `ldos-L1-imchi4-princeton`, `ldos-L2-imchi4-completion`, `ldos-L3-imchi4-lowloss` | proven-2 to 2 λ, proven-1 at 3 λ |
| B9 | The cheap bound lies within 1.4% of the tight one where both exist | Four pairs, docs/gcd-calibration.md | proven for each value; three per-pixel pairs plus one against the 10 λ blend. The pairs differ in loss, family and constraint count and show no trend with size; the few-constraint values have no bundle; the 4 λ per-pixel certificate sits up to 1.15% above the solver's primal value (docs/constraint-selection-survey.md) |
| B10 | Measured cost of every run from 2 to 10 λ, both methods | paper/data/costs.json | measured; transcribed by hand from docs, each row with its source |
| B11 | The proof step changed results: a published 0.981 converges to 0.979; a GPU solver's "solved" dual certifies only 83.85; a non-passive boundary at 10 λ; an instance asymmetry of a few parts per million | docs/correctness-audit.md; docs/10lambda-negative-eigs-2026-11-09.md | proven for the certificates. **The first item is withheld from the paper until the Stanford authors have seen it** (and docs/g1-formulation-questions.md has a larger open question about their public code) |
| B12 | Refining the grid from λ/40 to λ/120 moves the tight bound by −0.4% to −1.8% up to 2 λ | Bundles `ldos-L{0p5,1,2}-axis-imchi2-grid120`; docs/grid-study-2026-11-10.md | proven-1 |
| B13 | Binary designs at Princeton's loss reach 56%, 88%, 85%, 76%, 70%, 66% and 53% of the bound at 2, 3, 4, 5, 6, 7 and 10 λ, each scored on the same absorbing layer as its bound (52% at 10 λ if scored on the default layer; corrected 2026-11-22) | paper/data/designs.json; docs/low-loss-designs-2026-11-11.md | scored by a fresh solve; 2 and 3 λ also by the certifier-form scorer. `bundles/designs-lowloss/verify.sh` re-scores all seven and passes |
| B14 | Starting the design search from the bound's own solution is worth a factor of 1.5 to 3.2 over a blank start | docs/low-loss-designs-2026-11-11.md, "Evidence for each step" | scored; one to three runs per cell |
| B15 | Each reported bound can be re-checked with one command | bundles/; 44 bundles, 26 with two checkers, plus the design record | Works on the author's machines and in the clean release repo (one bundle re-verified there). No outside test |

## C. What going further costs

| # | Claim | Basis | Status |
|---|---|---|---|
| C1 | Few-constraint bound at 20 λ: $35 to $53 per solve on existing code (corrected from $56 by the 2026-11-22 audit) | docs/cost-to-frontier.md 4(c) | projected, not run |
| C2 | Tight bound at 14 λ: $110 to $175 on one 180 GB GPU, the largest size that fits one GPU | docs/cost-to-frontier.md 2(a) | projected; the probe was never run |
| C3 | With multi-GPU code, the tight method would cost about $340 to $910 at 20 λ, $2,800 to $7,000 at 30 λ and $14,000 to $33,000 at 40 λ | The same two-term model, extended on 2026-11-21 | hypothetical; the dense Schur term grows as the cube |
| C4 | The few-constraint method would cost a few hundred dollars at 40 λ | Per-iteration growth 1.34 to 1.52 | hypothetical; tightness and the proof at that size are unknown |

## D. What stays open (the paper says so)

- Tightness at 2 λ, where the best design is at 56% of the bound.
- Tight bounds at Princeton's loss past 3 λ, and proofs for the cheap method at that loss past 10 λ. Both need higher-precision arithmetic that is not written.
- A second independent checker past 7 λ.
- Anything three-dimensional at scale.
- Other devices. This is one emitter problem and one small mode converter.
- The comparison with Princeton's published curve at 1 λ, which waits on the authors.

## E. Gaps this ledger found

1. **B2 (closed 2026-11-21):** the three ladder values are bundled with both checkers.
2. **B13 (closed 2026-11-21):** `bundles/designs-lowloss/` holds the seven designs and a verify script.
3. **B5:** the cost curve mixes code versions. It cannot be rerun without compute spend, so the paper states it as a limit.
4. **Sources (mostly closed 2026-11-21):** A3, A6, A7, A9, A10 and A11 were read in full; reports are in docs/lit-review/2026-11-21-read-*.md. The DTU, Lee, Shaker and Princeton (arXiv v1) quotes were re-checked against the PDFs on 2026-11-22 (docs/lit-review/2026-11-22-quote-recheck.md), and the reference list against arXiv and Crossref (paper/refs-check.md). Still open: Princeton's journal version (blocked by a captcha), and whether the Struct. Multidisc. Optim. paper is the DTU preprint's journal version.
5. **B6 (closed 2026-11-21):** the second check of 56.403 is in its bundle (651 s on the desktop).
6. **The low-loss table mixes two boundary gradings** (docs/paper-methods-sources-2026-11-11.md, section 1). State it in the table.
