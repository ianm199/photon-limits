# Track B: structured high-Q seeds

Completed 2026-11-11. χ = 5 + 10⁻⁴ i; h = λ/40; offset source row.

## Outcome

| Size | Best new binary η(1) | Certified ceiling | Ceiling share | Method |
| --- | --- | --- | --- | --- |
| 2λ (80 × 80 pixels) | 5.180767978 | 205.11629 | 2.5258% | weak-single-flips:triangular_rods |
| 3λ (120 × 120 pixels) | 11.995592633 | 687.16316 | 1.7457% | weak-single-flips:onion |

Neither new binary design beats the pre-existing floors of 24.366 at 2λ or 74.956 at 3λ. Those floors remain the best values supplied by the brief. Frequency peaks elsewhere are diagnostics, not improvements to the fixed-frequency floor.

The exact winning masks are in [designs.jsonl](designs.jsonl), with source-run provenance and the required `L_cells`, `imchi`, `mask`, `eta_polished`, `method`, and `params` fields. [2λ mask](best-L2.svg) and [3λ mask](best-L3.svg) show the binary pixels and source. The `params` on optimized masks describe their starting family; the mask string is authoritative after pixel changes.

## Independent validation

The harness, `ldos_score.fdfd_eta`, and an explicit ω=2π operator rebuild agree exactly on the existing bound-seeded 80-cell mask: **3.6686596889419203**, absolute error **0** against the required 10⁻⁹ tolerance. The existing mask was only a validation case, never a search seed. The final selected masks were freshly solved by the unmodified CLI scorer, separately under each size’s ceiling. All 45 final verification rows agree with their stored optimizer scores to <10⁻⁹ (maximum error 0); none exceeds its ceiling. `--no-dense` selects the scorer’s independent full-grid FDFD solve and avoids the large dense matrices under the 6 GB limit.

Verification files: [2λ](../../../runs/20261111T154337Z-desktop-lowdesign-codex-final2/designs.scores.jsonl), [3λ](../../../runs/20261111T154337Z-desktop-lowdesign-codex-final3/designs.scores.jsonl). The combined winning file was also re-scored by the CLI under the larger ceiling; its 80-cell row separately passed the smaller ceiling above.

## Scoring and geometry

`experiment.py` imports `Grid`, `conic_filter`, `run_start`, and `flip_polish` from the unmodified builder. At each nonunit frequency it rebuilds `ldos.vacuum_operator(nx, ny, 1/40, 20, omega=2πf)` and subtracts `(2πf)²χρ` on the design pixels. The score is Im x_s(f)/Im x0_s(f). Only the scalar vacuum normalization is cached for repeated (L,f). At f=1 it uses the imported grid’s identical operator and normalization.

Pixel centres are x=(i+½)/40 measured inward from the source-facing edge and y=(j−L_cells/2)/40 relative to the source row; the source is x=−0.1875. Geometry is clipped to the design square, with row-major mask index i·L_cells+j. All lengths below are in vacuum wavelengths.

- **Onion:** radial material bands start at `core + k·period`, with width `period·duty`, for k=0,…,rings−1; the core is either air or material. `thin=.5` halves the width of the innermost band on the front half-plane x<c; `thin=1` leaves it intact. A filled core joins the first material band.
- **Rods:** square or triangular lattice centred at (c,0), radius `rod`, with the central rod radius multiplied by `defect` (0 removes it). Triangular rows have pitch √3·period/2 and alternate half-period offsets.
- **Disc/ring:** material where inner≤r≤radius; inner=0 for a disc. These are geometric whispering-gallery candidates, not eigenmode classifications.

## Search coverage

The deterministic coarse sweep (NumPy seed 73) used 64 onions, 40 square-rod arrays, 40 triangular-rod arrays, 24 discs, and 24 rings. Onion c∈{.25,.4,.6,.8,1}, core∈{.15,.22,.3,.4,.5}, period∈{.28,.32,.35,.38,.42}, duty∈{.25,.3,.4,.5}, rings∈{3,4,5,6}, thin∈{.5,1}, and alternating empty/filled core. Rod periods were {.32,.36,.40,.44,.48}, radius/period∈{.16,.20,.24,.28}, c∈{.35,.5,.7,.9}, and defect∈{0,.5,1.4}. Disc radii were sampled uniformly in [.38,.99], with c−radius∈{0,.025,.075}; ring thicknesses were {.10,.15,.20,.30}. This is sampling of the Cartesian parameter ranges, not enumeration.

At 2λ, each family’s strongest coarse peak received 20 local perturbations (100 total): one or two continuous family parameters received Gaussian changes of standard deviation .025, with bounds enforced by `perturb`. Ranking was by detected peak height. The five best resulting seeds received denser characterization, tuning, and topology refinement.

For 3λ, disc/ring lengths were scaled by 1.5, onion ring count was increased by 3, and the triangular lattice was extended at the same period. Each extended seed received 16 perturbations (standard deviation .05), for 68 points total. Disc/ring/onion were selected for their structured peaks; triangular rods were added because they produced the best optimized 2λ binary design. Square rods were not extended.

| Size | Family | Parameter points | Best detected peak η | Best binary η(1), possibly a different mask |
| --- | --- | --- | --- | --- |
| 2λ | disc | 44 | 15.3845 | 1.33564 |
| 2λ | onion | 84 | 4.7166 | 3.96817 |
| 2λ | ring | 44 | 7.26991 | 1.31577 |
| 2λ | square_rods | 60 | 1.91433 | 1.57897 |
| 2λ | triangular_rods | 60 | 2.26553 | 2.26553 |
| 3λ | disc | 17 | 5.33643 | 1.16975 |
| 3λ | onion | 17 | 7.32067 | 1.53921 |
| 3λ | ring | 17 | 3.87147 | 1.36142 |
| 3λ | triangular_rods | 17 | 2.69986 | 2.38785 |

Coarse scans used 49 frequencies from .94 to 1.06 (Δf=.0025), then bounded maximization around up to three sampled local maxima. Local refinements used 31 points within ±.025 of the parent peak, plus an explicit f=1 score. Characterization used 121 broad-scan points at 2λ and 1,201 at 3λ, local maximization, and 81 linewidth points after adaptive half-height bracketing. Final optimized-mask diagnostics used 121 points from .985 to 1.015 before linewidth refinement. Later characterization also evaluates the parent’s known peak frequency explicitly, avoiding loss of a previously found narrow peak.

**Resolution limitation:** a coarse grid can miss a narrow mode altogether. Every quoted peak is the largest detected peak for that mask, not a certified maximum over frequency or the family. The disc linewidth is far narrower than the coarse spacing. Local maximization and linewidth resolution validate the peaks found, but cannot prove that other peaks were absent. Some broad peaks land near a scan boundary; they do not support a finite Q claim.

## Best characterized structured seeds

Q is f_peak/FWHM. The fit is a Lorentzian plus a linear background. A valid Q requires fit RMS/peak-amplitude <5% and agreement with interpolated, background-subtracted half-height crossings within 10%. A dagger marks a rejected fit; its number is only a rough diagnostic. “Unresolved” means no isolated linewidth was obtained.

| Size | Family | Peak η | f_peak | η(1), same mask | Q fit / half-height | Fit RMS/amplitude |
| --- | --- | --- | --- | --- | --- | --- |
| 2λ | disc | 15.3845 | 1.034769233 | 0.793271 | 32130.4 / 32100 | 0.00699412 |
| 2λ | onion | 4.7166 | 1.015962285 | 0.752427 | 497.742 / 480.666 † | 0.0538292 |
| 2λ | ring | 7.26991 | 0.993180970 | 0.80551 | 10092.6 / 10045.4 | 0.0172456 |
| 2λ | square_rods | 1.91433 | 1.052300021 | 0.857267 | 52.6347 / 40.1626 † | 0.181197 |
| 2λ | triangular_rods | 2.38064 | 1.007444015 | 2.26553 | unresolved / unresolved † | unresolved |
| 3λ | disc | 7.63372 | 0.973613523 | 0.841967 | 20228.8 / 20121.2 | 0.0189971 |
| 3λ | onion | 7.32067 | 1.039505615 | 0.359152 | 1006.78 / 990.777 | 0.0344457 |
| 3λ | ring | 3.87147 | 0.957481521 | 1.03057 | 18671.4 / 18629.7 | 0.0106587 |
| 3λ | triangular_rods | 2.69986 | 0.956764864 | 1.20707 | 20.6538 / 20.7084 † | 0.094267 |

Exact parameters for those table rows:

| Size/family | Parameters | Mask ID |
| --- | --- | --- |
| 2λ disc | `{"c": 0.9660486981394028, "radius": 0.9656762045095527}` | `5ef31382acf4aa7e8e65` |
| 2λ onion | `{"c": 0.4, "core": 0.4, "core_fill": true, "duty": 0.25, "period": 0.4211180030725525, "rings": 6, "thin": 0.5}` | `ecf35aebd8bfda8ec1a2` |
| 2λ ring | `{"c": 0.9777478504662854, "inner": 0.7165083109534122, "radius": 0.9527478504662854}` | `f1ad040ead69d90f7d7d` |
| 2λ square_rods | `{"c": 0.4820074508799542, "defect": 0.5, "period": 0.4, "rod": 0.064}` | `9f65e907fbd34f6b4b78` |
| 2λ triangular_rods | `{"c": 0.8956432310923639, "defect": 0.5, "period": 0.30370184071184414, "rod": 0.08960000000000001}` | `ab7a5559054145b945c0` |
| 3λ disc | `{"c": 1.449073047209104, "radius": 1.4647995461214784}` | `eed6bd97660ac6db1950` |
| 3λ onion | `{"c": 0.3914840129023013, "core": 0.38996904881688704, "core_fill": true, "duty": 0.25, "period": 0.4211180030725525, "rings": 9, "thin": 0.5}` | `f087192b14a5c4d0046f` |
| 3λ ring | `{"c": 1.4666217756994282, "inner": 1.0953211350826066, "radius": 1.429121775699428}` | `668ffc83fa9907891c66` |
| 3λ triangular_rods | `{"c": 0.8956432310923639, "defect": 0.5, "period": 0.30370184071184414, "rod": 0.09934192306913635}` | `8631e8877414ba91a4ca` |

## Fixed-frequency refinement

Family tuning tried 31 dimensional scale factors f_peak±.015, then 60 local parameter proposals (.015 standard deviation for the first half, .005 for the second), accepting only increases in η(1). It then tried up to 20 greedy single-pixel improvements, inspecting up to 60 gradient-ranked candidates per step. This is an attempted tuning procedure; it did not reliably preserve and move the original high-Q mode.

The separate topology branch started from each characterized binary seed, used a 1.5-pixel conic filter, β=(8,16,32,64,128,256,512,1024), at most 32 L-BFGS-B iterations per stage, and the imported 300-evaluation flip polish. χ stayed at the target loss throughout. Reported continuous scores are the final β=1024 scores, not binary floors. These are finite budgets, not convergence certificates.

| Size/seed | Initial η(1) | Continuous | Thresholded | Polished binary | Separate tuning + single flips | Pixels changed by topology branch |
| --- | --- | --- | --- | --- | --- | --- |
| 2λ disc | 0.793271 | 3.77687 | 3.77489 | 4.12233 | 2.57108 | 630 |
| 2λ onion | 0.752427 | 4.41518 | 4.24104 | 4.31799 | 4.36725 | 31 |
| 2λ ring | 0.80551 | 2.10267 | 2.10267 | 2.79255 | 2.35351 | 264 |
| 2λ square_rods | 0.857267 | 2.86458 | 2.85964 | 3.07387 | 2.41647 | 280 |
| 2λ triangular_rods | 2.26553 | 5.11407 | 5.11002 | 5.12718 | 2.64441 | 401 |
| 3λ disc | 0.841967 | 4.76249 | 4.69719 | 4.75326 | 4.57665 | 824 |
| 3λ onion | 0.359152 | 16.1334 | 11.2391 | 11.2391 | 6.06455 | 190 |
| 3λ ring | 1.03057 | 3.92368 | 3.91916 | 3.93209 | 1.8664 | 400 |
| 3λ triangular_rods | 1.20707 | 4.8824 | 4.87738 | 4.9348 | 3.07013 | 430 |

The stronger binary branch for each seed was scanned again:

A final bounded pass on the strongest binary design at each size sampled both signs of the gradient over logarithmically spaced ranks, rather than only the largest predicted gains. Each trial was a single-pixel flip accepted only after a fresh solve, with a 400-trial cap. This tests weak-field tuning heuristically; gradient rank is not a direct field-energy measurement.

| Size | Before pass | After pass, binary η(1) | Accepted single pixels | Trials |
| --- | --- | --- | --- | --- |
| 2λ | 5.12718 | 5.18077 | 3 | 400 |
| 3λ | 11.2391 | 11.9956 | 2 | 400 |

| Size/seed | η(1) | Peak η | f_peak | Q fit |
| --- | --- | --- | --- | --- |
| 2λ disc | 4.12233 | 4.13282 | 0.999928094 | 436.771 |
| 2λ onion | 4.36725 | 4.50037 | 0.999750822 | 372.341 |
| 2λ ring | 2.79255 | 2.81709 | 0.999893562 | 181.574 † |
| 2λ square_rods | 3.07387 | 3.07725 | 0.999127708 | 21.1925 |
| 2λ triangular_rods | 5.18077 | 5.19417 | 0.999818637 | 151.516 |
| 3λ disc | 4.75326 | 4.79839 | 0.999922222 | 710.575 |
| 3λ onion | 11.9956 | 14.5339 | 0.999889702 | 2052.15 |
| 3λ ring | 3.93209 | 3.96324 | 0.999766540 | 258.599 † |
| 3λ triangular_rods | 4.9348 | 4.96714 | 0.999566155 | 97.5936 |

## Mechanism tests, confidence, and negative results

**Confidence: high for these computed responses, moderate for the loss interpretation. Falsifier:** after independently resolving the same modes and loss dependence, a large onion enhancement from removing absorption or a qualitatively different linewidth trend would overturn the inference. At the target-loss peak frequency, keeping the exact mask and changing only Im χ gives:

| 2λ family | Fixed f | Imχ=0 | 5e−5 | 1e−4 | 1e−3 | Zero/target ratio |
| --- | --- | --- | --- | --- | --- | --- |
| onion | 1.015962285 | 4.74753 | 4.73201 | 4.7166 | 4.45708 | 1.00656 |
| ring | 0.993180970 | 8.51447 | 7.83843 | 7.26991 | 3.42529 | 1.17119 |
| disc | 1.034769233 | 31.0706 | 20.4893 | 15.3845 | 3.47318 | 2.01961 |

The onion changes only 0.66% on removing absorption, the ring about 17%, and the disc roughly doubles. This supports nonabsorption leakage/interference as the main limitation of this onion seed, while absorption materially limits the selected disc. This is a fixed-frequency driven-response test, not a lossless peak search or a direct eigenmode decomposition; it cannot uniquely separate radiation, source overlap, and background interference. Lossless rows are diagnostic only and are never counted as target-loss results.

**Confidence: moderate. Falsifier:** a same-size binary disc/ring with a much larger verified peak and retained source coupling would invalidate an explanation based on weak coupling in these geometries. The 2λ disc already has Q≈32,130 but peak η≈15.38; the ring has Q≈10,093 but peak η≈7.27. The disc is consistent with the brief’s order-10–20 estimate, but it is not at the absorption-only Q limit. High Q by itself did not yield a large source LDOS, and the tested tuning/optimization paths did not retain the original high-Q peaks at f=1. No mode-volume or evanescent-overlap ceiling has been proved.

**Confidence: high for the finite tests, low for family-wide claims. Falsifier:** a different depth, core, band-gap parameter range, dense frequency scan, or better local search producing a competitive binary mask. The sampled near-edge Bragg structures and rod defects did not approach the proposed η≈200 at 2λ. Square rods had no reliable isolated high-Q fit; triangular rods became the best 2λ seed after topology refinement, with Q≈151 before the final single-pixel pass. Their low sampled performance does not prove that a finite TM gap or a better defect cavity cannot exist.

**Confidence: high within the stated runs. Falsifier:** a longer or differently initialized optimization that first reaches a competitive continuous score and then suffers a large thresholding loss. Here the continuous designs were already weak. Most thresholding losses were small; the important exception was the 3λ onion, which dropped from 16.13342 to 11.23908 (about 30%). Its binary spectrum still reached 16.09489 at f=.999869057, Q≈2439, consistent with much of that drop being detuning. Its 300-evaluation gradient-guided polish found no improvement, but did not exhaust all single flips. The subsequent rank-spanning pass accepted two flips and reached 11.99559, directly demonstrating that the earlier endpoint was not a single-flip local optimum. Even the continuous value is far below the old binary floor and the ceiling. High-β continuation preserved much of each seed and reached low-scoring basins under this budget. Thus rounding matters for that seed, but does not explain most of the gap to the ceiling.

Direct tuning was especially weak for the 2λ disc: its original peak was 15.38, but the tuned binary score was only 2.57 at f=1. Onion tuning did better, retaining about 93% (2λ) and 83% (3λ) of the respective original detected peak heights as target-frequency scores; this does not establish same-mode continuation. Changing family dimensions on a λ/40 raster changes pixels discretely, and the largest disc is already near the square boundary. Both are plausible tuning obstacles, but we did not isolate their causal contributions with a full modal continuation study. Finite candidate lists and flip budgets also leave possible improvements untested.

## Artifacts, resource use, and reproduction

The completed primary runs contain 360 swept parameter points, 32,922 logged direct frequency/material solves and 5,216 logged optimizer/gradient evaluations (excluding the aborted logger attempt and independent CLI validation). All frequency samples are in per-process `evaluations-*.jsonl`; all swept masks, parameters, and peak summaries are in `points.jsonl`; tuning proposals are in `tuning.jsonl`; optimizer histories and continuous arrays are preserved. At most four single-threaded solver workers ran at nice 10. The largest observed worker peak RSS was 176.1 MiB, comfortably below the 6 GB total track limit with four workers and the small coordinator. No pods, spending, git commits, or edits outside Track B and its own run directories were used.

The only implementation interruptions were Python’s sandbox-incompatible default forkserver startup (changed to explicit fork) and a continuous-density logging hash that initially accepted only binary arrays (fixed without altering the solver). The unsuccessful optimization logs remain in `*-optimize2-initial-error`; all final optimization numbers come from the complete corrected run. Builder source hashes are in [builder-sha256.txt](builder-sha256.txt).

Exact desktop launch sequence (from repository root; output directories are append-only, so use a fresh stamp for a repeat):

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3
PREFIX=runs/20261111T154337Z-desktop-lowdesign-codex
nice -n 10 "$PY" research/lowdesign/codex/experiment.py validate --out "$PREFIX-validation"
nice -n 10 "$PY" builder/ldos_score.py "$PREFIX-validation/designs.jsonl" --ceiling 205.11629 --no-dense
nice -n 10 "$PY" research/lowdesign/codex/experiment.py coarse --L 80 --workers 4 --out "$PREFIX-coarse2"
bash research/lowdesign/codex/continue2.sh
# In the actual session the logger fix was followed by resume2.sh, which repeats
# only optimization, final diagnostics, and independent scoring. A fresh run of
# continue2.sh with the corrected code does not need that recovery step.
bash research/lowdesign/codex/continue3.sh
bash research/lowdesign/codex/weakpasses.sh
nice -n 10 "$PY" research/lowdesign/codex/finish.py
nice -n 10 "$PY" builder/ldos_score.py "$PREFIX-final2/designs.jsonl" --ceiling 205.11629 --no-dense
nice -n 10 "$PY" builder/ldos_score.py "$PREFIX-final3/designs.jsonl" --ceiling 687.16316 --no-dense
nice -n 10 "$PY" builder/ldos_score.py research/lowdesign/codex/designs.jsonl --ceiling 687.16316 --no-dense
nice -n 10 "$PY" research/lowdesign/codex/report.py
```

Every run has a `config.json` with command, parameters, and a predicted duration. The launch scripts preserve the exact stage commands. The primary run prefix is `runs/20261111T154337Z-desktop-lowdesign-codex-`. The 2λ parameter archive is [structured2.jsonl](structured2.jsonl); the focused 3λ sweep is in `*-extend3/points.jsonl`.

### Larger follow-ups, prepared but not run

[large-sweeps.sh](large-sweeps.sh) is the exact command list for Claude to run after launching an authorized CPU pod with this checkout and the pinned interpreter. It includes a 2,401-point frequency audit of the top five unique masks per family (~60,000 solves), a 3,840-point wider 2λ coarse search, 2,000 local refinements, and a 1,920-point 3λ coarse search including square rods. These are hour-scale to multi-hour jobs; none was launched here. The first priority is the denser frequency audit, because peak aliasing is the largest remaining uncertainty in the family ranking.
