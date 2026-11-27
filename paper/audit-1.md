# Audit 1: numbers and quotations in paper.md (abstract to end of Section 8)

Date 2026-11-22. Scope: every quantitative statement and quotation in `paper/paper.md`, checked against
`paper/data/*.json`, `docs/bundle-table.md`, the bundle manifests, the docs named in the task, the lit-review notes
and the tutorial full text. Ratios were recomputed with `pod/py.sh` (scripts in the scratchpad `audit/` folder).
No file other than this report was edited. No solver was run.

**OK rows: about 360** (every table cell of Tables 1, 2, 3, 5 and 6 not listed below; Table 4 gaps and the
Table 4 values; every quotation; all pixel counts; all ratios in the abstract; the 1.4 / 1.5 / 1.6 exponents,
which recompute to 1.38 / 1.52 / 1.60; the 6% to 13% gap (5.6% to 12.7%); 27% to 47% (26.7% to 46.7%); 1.5 to 3.2
(1.49 to 3.19); the 15% Schur share; about half at 20 lambda (42% to 61%) and most at 40 lambda (74% to 93%);
398 GB and 1.65 TB (398 GB and 1,651 GB recomputed); the $340 to $910, $2,800 to $7,000 and $14,000 to $33,000
hypothetical costs, which the two-term model reproduces; 44 bundles and 22 with both checkers; the Table 2 and
Table 3 Checkers columns against the `checkers` field of the matching bundle).

## Rows that are MISMATCH or NOT FOUND

| Location in paper | Value in paper | Value in source | Source file | Verdict |
|---|---|---|---|---|
| 4.4, "The first two few-constraint values are certificates kept in run folders, without a bundle" | 2 of 4 without a bundle | All four Table 4 few-constraint values have no bundle: 27.607937 (A10G, "No bundle"), 43.425382 (no bundle), 56.296379 (no bundle), 696.7444 (R = 1e-8 value; the only 3 lambda low-loss bundle is the ln R -30 value 695.68) | docs/results-register.md lines 103, 111, 117, 129; bundles/ listing | MISMATCH |
| 7 Trust, "Past 7 λ no bound here has a second independent checker" | none past 7 lambda | `ldos-L10-imchi2-gcd-eps1e-7` (56.403, 10 lambda offset, Im chi 1e-2) has checkers = two (verify2-dd). Section 4.2 of the paper itself says "both checkers" | paper/data/bounds.json; docs/bundle-table.md | MISMATCH |
| 7 Tightness, "At Im χ = 10⁻⁴ the per-pixel bound is certified to 3 λ only" | 3 lambda | A certified per-pixel bound at Im chi 1e-4 exists at 4 lambda on the axis family: `ldos-L4-axis-imchi4-completion`, 1172.688, one checker | paper/data/bounds.json | MISMATCH |
| 8.6, "Those are the one-checker rows of Tables 2 and 3" (rows where verify2 refuses) | one-checker rows come from verify2 refusals | Table 2 rows at 2, 3, 5, 6 lambda are "Certifier only" with no refusal recorded (verify2 not run on them). Table 3 3 lambda per-pixel is dense mode, which verify2 does not implement. Refusals are documented for 7 lambda eps 1e-10, the 10 lambda blend and low-loss GCD duals at 3, 4, 7 lambda; "I did not run verify2 on 5λ to 7λ" for the ln R -30 rows | bundles/README.md; docs/gcd-calibration.md; docs/grid-study-2026-11-10.md | MISMATCH |
| 8.1, "the few-constraint values at Im χ = 10⁻⁴ use ln R = −30 and every other value uses the default" | all low-loss few-constraint values on ln R -30 | Table 4 row 4 uses 696.74, which is the R = 1e-8 (default) value; the ln R -30 value is 695.68 (Table 3) | docs/gcd-calibration.md (tables "R = 1e-8" and "ln R −30 spec") | MISMATCH |
| 8.7, "The seven designs of Table 3 have their own record" | seven | Table 3 shows eight design values (1, 2, 3, 4, 5, 6, 7, 10 lambda). The record has seven (2, 3, 4, 5, 6, 7, 10). The 1 lambda 3.8333 comes from the 2026-11-02 filtered-density search | bundles/designs-lowloss/designs.jsonl (7 lines); paper/data/designs.json | MISMATCH |
| 5.3, "Few-constraint bound at 20 λ ... \$35 to \$56" | \$56 upper end | $35 to $53 on an H200 (60 iterations, 400 to 605 s per iteration). $56 appears only in costs.json, whose source note ("low-loss end from the 10-wavelength cold solve") has no derivation in the docs | docs/cost-to-frontier.md 2(c), 4(c); paper/data/costs.json | NOT FOUND ($53 in source) |
| 5.4, few-constraint "\$105 to \$190 at 30 λ and \$225 to \$460 at 40 λ" | low ends 105 and 225 | Using the stated growth 1.34 to 1.52 on 76 s per iteration at 10 lambda, 60 iterations: $96 (H100) to $189 (H200) at 30 lambda and $208 to $453 at 40 lambda. The high ends reproduce; the low ends match only with 65 iterations. No doc holds these figures | paper/data/costs.json; docs/cost-to-frontier.md 2(c) | NOT FOUND (low ends not reproducible, about 9% high) |
| 6 last paragraph, "The whole search for 2 to 7 λ ran on one 64-core CPU machine in 3.5 hours for \$12" | pod ran the whole 2 to 7 lambda search | The 2 lambda design in Table 3 (114.65) is Codex's release and re-fix result from desktop sessions (a further 45 minutes plus three earlier sessions); the pod's best 2 lambda was 101.705. The pod is a c8a.16xlarge with 64 vCPU, not stated as cores | docs/low-loss-designs-2026-11-11.md ("Release and re-fix", "Cost") | MISMATCH |
| 8.5, "relative safety margin of 10⁻⁶ on the normalization multiplier, or 10⁻⁴ at low loss" | 1e-4 at low loss | Low-loss bundles use 1e-6 at 3, 4, 5, 6 lambda and 1e-4 only at 7 and 10 lambda | bundles/ldos-L{3,4,5,6,7,10}-imchi4-gcd-lnR30 claims; docs/gcd-calibration.md | MISMATCH |
| Abstract, 4.1 and Table 6, "67 minutes for \$4.47" attached to the 7 λ per-pixel bound 43.083 | 67 min, \$4.47 | 4,032 s and \$4.47 belong to the eps 2e-8 run, which certified 43.623 (two checkers). The run that gave 43.083 (eps 1e-10) took 4,267 s, \$4.73 | docs/cost-to-frontier.md 1(a); runs/20261104T2132Z-H100-completion-L281m-full/result.json | MISMATCH (value and time come from different runs) |

## Questionable ROUNDING or unsupported wording

| Location | Value in paper | Value in source | Source file | Verdict |
|---|---|---|---|---|
| 6, "resonances are about 0.05% wide in frequency" | 0.05% | 0.05% was measured on the old polished 2 lambda masks (eta 16 to 20). The final designs have Q 16,600 to 72,000, so 0.0014% to 0.006% wide; the 0.55% shift is "80 linewidths at 2λ and 290 at 3λ" (0.007% and 0.002%) | docs/design-floors.md line 147; docs/low-loss-designs-2026-11-11.md | ROUNDING (questionable: right for the first searches, 10x too wide for the final designs) |
| 6, "2 λ and 3 λ designs keep 92% and 80% of η" on the λ/120 grid | designs of Table 3 | The 2 lambda test used the 101.705 mask, not the 114.65 design of Table 3 | docs/low-loss-designs-2026-11-11.md ("The same masks on a grid three times finer") | ROUNDING (different design) |
| 6, "the relaxation is within about 15% of the best binary structure" at 3 and 4 lambda | 15% | design ÷ bound = 88.3% and 85.2%, so the bound exceeds the design by 13.3% and 17.4% | recomputed | ROUNDING |
| 5.3, 14 λ per-pixel "This is the largest size that fits one GPU" | stated as fact | Source: "likely passes at 14λ"; device state 100 to 124 GB if the estimate holds, up to about 235 GB if not (card is 180 GB); the probe was never run; host RAM of 515 GB was not obtained (container limit 283 GB, no host with 480 GB per GPU) | docs/cost-to-frontier.md 2(a) probe notes, 4(a) | ROUNDING (status overstated) |
| 5.4, "36 of the 237 seconds ... 15%" | 237 s | Table 2(a) gives 237 s (36 + 201). The finished 10 lambda run is 255 s per iteration in the probe paragraph (36 s of it factorization, 14%), and 15,999.6 s / 65 = 246 s | docs/cost-to-frontier.md; runs/20261108T0013Z-H200-completion-L401m-eps1e-10/result.json | ROUNDING (source disagrees with itself) |
| 4.1, "about nine times the largest per-pixel bound in Table 1" | 9 | 78,961 / 8,400 = 9.4, but 8,400 is operator rows, not pixels (against 1,849 design variables the ratio is 42.7) | Table 1; claims.md A6 | ROUNDING (unit) |
| Table 1, Gertler "0.06 λ thick" | 0.06 lambda | Caption gives 0.06 lambda as "the smallest thickness" for panels C and D; the sentence with 8400 x 8400 does not state it; width is "approaching 100λ" | docs/lit-review/2026-11-21-read-kuang-thesis-and-gertler.md B2 | ROUNDING (plausible, not stated) |
| 2, Lee "applies a largest-eigenvalue correction in floating point" | floating point | The paper is silent on arithmetic; "floating point" is inferred from "near-machine-precision residuals" | docs/lit-review/2026-11-22-quote-recheck.md B3 | ROUNDING (inference) |
| 5.2, "the 4, 7 and 10 λ points come from ... a second GPU type" | second GPU type | 4 and 7 lambda ran on an H100 like the grid-session points; only 10 lambda ran on an H200 | docs/cost-to-frontier.md 1(a) | ROUNDING |
| 5.1, "Table 6 gives ... every run from 2 to 10 λ" | every run | Omits the dense 4 lambda run (7,768 s, \$11.4) and the Im chi 1e-2 GCD runs at 5, 6, 6.5 lambda (bundles exist) | docs/cost-to-frontier.md 1(b) | ROUNDING |
| 8.7, "every bundled problem file passes" the physics check | all | spec_check = pass for 36 of 44 bundles; 8 are "n/a (no sparse spec)" (dense and SDPA bundles) | paper/data/bounds.json | ROUNDING |
| 4.5 bullet 1, "our certified values for that problem agree with 0.979" | 0.979 | 0.9790 (published-code formulation) and 0.9786 agree; 0.9771 (phase) and 0.9748 (1,600 px) round to 0.977 and 0.975 | paper/data/bounds.json | ROUNDING |
| 8.4, "5,383 supernodes per symmetry block" | 5,383 | even block 5,383, odd block 5,237 (largest cliques 1,793 and 1,725) | runs/20261108T0013Z-H200-completion-L401m-eps1e-10/result.json | ROUNDING |
| 8.4, Schur matrix "one per mirror orbit" | one row per orbit | m = 2 x 80,601 + 1 = 161,203: two rows per orbit plus the normalization row | docs/ooc-schur.md line 3 | ROUNDING (wording) |
| 8.8, "values after fixing were between 2 and 20" | 2 to 20 | 1.92 to 22.6 | docs/low-loss-designs-2026-11-11.md | ROUNDING |
| 7, "our own three-dimensional results stop near one cubic wavelength" | about 1 lambda | Measured voxel bounds reach 512 voxels (8 cells per side, 0.33 to 0.67 lambda at lambda/12 to lambda/24); the 1 lambda cube is projected only; ball zone bounds are R = 0.3 lambda | docs/cost-to-frontier.md 1(e), 1(f), 2(f) | ROUNDING |
| 8.9, "64-core" and "16-core" CPU machines | cores | c8a.16xlarge is 64 vCPU, c8a.4xlarge is 16 vCPU | docs/low-loss-designs-2026-11-11.md; docs/cost-to-frontier.md | ROUNDING |
| 6, Shaker et al. "on the 3 λ benchmark" | same benchmark | Authors call it a "similar geometry"; binarity of that run is not stated | docs/lit-review/2026-11-22-quote-recheck.md C1, C2 | ROUNDING |

## Statements that cite a status the sources contradict

1. Abstract, "Every reported bound is backed by a proof ... that a separate program checks", and 3.2, "Each reported bound is stored as a bundle". The four few-constraint values in Table 4 (27.608, 43.425, 56.296, 696.74) are certified in run folders with no bundle (CERTIFIED-1 in docs/results-register.md).
2. 4.4, "The first two ... without a bundle". All four lack one.
3. 7 Trust, "Past 7 λ no bound here has a second independent checker". The 10 lambda 56.403 bundle records both checkers, as paper 4.2 says.
4. 7 Tightness, "certified to 3 λ only" at Im chi 1e-4. The 4 lambda axis bound 1172.688 is certified (one checker).
5. 8.6, one-checker rows attributed to verify2 refusals. For Table 2 rows 2, 3, 5, 6 lambda the second checker was not run, and for dense-mode rows it does not exist.
6. 8.1, low-loss few-constraint values all on ln R = -30. Table 4 row 4 is on the default layer.
7. 8.7, "every bundled problem file passes" the physics check. 8 of 44 have no spec check.

## Checked and consistent (selected, for the record)

- Table 2: pixels, bounds (4 to 5 digits), Checkers (2, 2, 1, 1, 2, 1, 1, 1) and all five design ÷ bound ratios (65, 77, 70, 74, 68%).
- Table 3: pixels, bounds, Checkers (2, 2, 2, 1, 1, 1, 1, 1, 1), designs and shares (84, 56, 88, 85, 76, 70, 66, 52%).
- Table 4: values and gaps (+0.02, +0.79, +1.34, +1.39%). Table 5: values and changes (-0.38, -1.83, -0.56%).
- Table 6: all 28 time and dollar cells against costs.json and the source docs; prices $3.99, $5.29, $6.88 to $8.94, $3.45 per hour reproduce the dollar figures.
- Fit exponents: 2 to 6 lambda 1.378, all seven runs 1.523, per-iteration 4 to 10 lambda 1.60 +/- 0.02; 2^1.5 to 2^1.6 = 2.8 to 3.0; 2^3.5 to 2^4 = 11.3 to 16.
- Methods: ln R -18.4; 4e-6 = 1e-4/25; vacuum change 4.3e-7; regrade -0.18% to +0.06%; designs re-scored +0.05% (7 lambda) and +0.4% (10 lambda); 95 iterations x 83 s; 13 matrices; 54/58/65 iterations and 699, 4,032, about 16,000 s; 49.5 GB, 72.3 GB, 105 GB, 162 GB; 8e-11; 79,243 and 161,203 rows; 1,793 clique; gap 1.1e-6; tolerances 1e-9 and 1e-5; 178 to 70 to 80 factorizations; 17 constraints per iteration (1 + 1 + 15); six differences; 410 constraints, 25 iterations, 2,076 s, 80.8 GB; 1.1 to 1.2 kB; 1,022 constraints; 1.5e8 growth; 6.6e-13 proof error; 345,380 saddle; 27 s; 155 s and about 660 s; 6.5 ppm asymmetry; four planted errors; 2,500 to 8,000 grey iterations; 75% to 97% kept free; refresh 300 to 600; 14,000 to 22,000 pixels.
- Quotations: all tutorial quotes, Gertler, Kuang, both Dalklint quotes, Lee's term "certified upper bounds" and nine voxels, match the saved full text or the 2026-11-22 recheck.
