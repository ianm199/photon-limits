# Binary designs under the low-loss ceilings (2026-11-11)

Problem: a 2D TM dipole 0.2λ from an L×L square of binary pixels, χ = 5 + 10⁻⁴i, grid λ/40
(the "offset" instances). The certified ceilings at this loss run from 205 at 2λ to 2,395 at
7λ. Until today the best binary designs reached 12% of the ceiling at 2λ and 11% at 3λ, and
there were none past 3λ. This note records a design method that closes most of that gap, the
experiments behind it, what failed, and what other fields do with the same kind of problem.

## Result

| Size | Pixels | Best design before | Best design now | Ceiling | Share of ceiling | Q | Pixels holding material |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2λ | 6,400 | 24.366 | **114.655** | 205.116 (tight, two checkers) | 55.9% | 16,600 | 41% |
| 3λ | 14,400 | 74.956 | **606.778** | 687.163 (tight, one checker) | 88.3% | 53,200 | 24% |
| 4λ | 25,600 | none | **995.076** | 1,167.92 (fast GCD, one checker) | 85.2% | 62,300 | 14% |
| 5λ | 40,000 | none | **1,225.746** | 1,610.41 (fast GCD, one checker) | 76.1% | 67,000 | 9% |
| 6λ | 57,600 | none | **1,407.055** | 2,019.84 (fast GCD, one checker) | 69.7% | 71,600 | 6% |
| 7λ | 78,400 | none | **1,582.664** | 2,395.20 (fast GCD, one checker) | 66.1% | 67,700 | 4% |
| 10λ | 160,000 | none | **1,768.188** | 3,376.67 (fast GCD, one checker) | 52.4% | 65,900 | 2% |

The 2λ design is Codex's (`runs/20261111T190035Z-desktop-lowdesign-codex4-final-validation/`,
Q from the fit of a closely related 112.05 mask). The others are under
`runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L<size>/`, listed in "All pipeline
runs" below, and summarized in `site/data/low-loss-designs.json`. The ascents at 4λ to 6λ
stopped on a time limit, and from 5λ up most of the search ran on a 14,000 to 22,000 pixel
subset, so the values from 4λ to 7λ are floors with visible room above them. At 3λ the fast GCD ceiling is 1.2%
above the tight one, so the shares at 4λ to 7λ would read slightly higher against a tight
ceiling.

Every value is a binary 0/1 mask scored at the target frequency by a fresh solve
(`builder/ldos_score.py`). The 2λ and 3λ winners are also confirmed by the scorer that uses
the certifier's dense form (114.65470343750651 and 606.7778486688213). No design scores above
its ceiling.

One mismatch, checked: the fast GCD ceilings at 4λ to 7λ are certified on an instance whose
absorbing boundary is graded to ln R = −30, and the design code uses the builder's default
(ln R = −18.4). Re-scored on the ln R = −30 operator (`research/lowdesign/claude/pmlcheck.py`,
`runs/20261111T194225Z-desktop-lowdesign-claude-pmlcheck/`), the winners read 606.781, 995.082, 1,225.781, 1,407.308 and 1,583.442 at 3λ to 7λ.
That is a change of 0.05% at most, so the shares stand.

The 10λ design came from a second, smaller pod the same evening (slot `lowdesign`, one
c8a.4xlarge, 19:57 to 23:33 UTC, 3.58 h, **$3.15** of a $10 budget;
`runs/20261111T195850Z-c8a.4xlarge-lowdesign-claude-fix-L10/`). The seed is the dual of bundle
`ldos-L10-imchi4-gcd-lnR30`. Four runs from that seed, one core each:

| Run | Grey | After fixing | After exact flips | Share of ceiling |
|---|---:|---:|---:|---:|
| 2,500 grey iterations, keep 75%, full fixing | 1,289.5 | 198.3 | **1,768.188** | 52.4% |
| Same, fixing stopped at 6% of pixels free | 1,289.5 | 0.70 | 1,474.310 | 43.7% |
| Keep 90%, fixing stopped at 6% free | 1,289.5 | 0.69 | 1,382.372 | 40.9% |
| 4,000 grey iterations, keep 75%, stopped at 6% free | 1,441.5 | 0.64 | 1,499.855 | 44.4% |

All four are re-scored by a fresh solve. The flips ran on the 14,000 most sensitive pixels
and each stopped at a local optimum of that subset. The winner took 157 minutes of grey
optimization and fixing and 53 minutes of flips (1,181 changes). On the ln R = −30 operator it
scores 1,775.43, which is 0.4% higher and 52.6% of the ceiling. Before the run I predicted
50% to 60% of the ceiling and about 5 hours for the full schedule; it took 3.5 hours.

The question this settles: a ceiling nine times above the best design could have meant a loose
relaxation or a weak search. At 3λ the design now reaches 88% of the ceiling, so there the
relaxation is tight to within 12% and the old gap was the search. At 4λ the design reaches
85% of the looser fast GCD ceiling.

## The method

Four steps. Code: `research/lowdesign/claude/` (`fixopt.py`, `exact.py`, `run_flip.py`) and
`research/lowerbound/bound_seed.py`.

1. **Start from the bound.** The certified dual solution gives a field E and a polarization P
   on the design pixels. The starting density is ρ = clip(Re(conj(χE)·P) / |χE|², 0, 1). This
   is the Princeton group's "bounds as blueprints" idea. It costs one evaluation of the dual.
2. **Optimize the grey density for a long time with no filter and no projection.** L-BFGS-B on
   −log η over ρ ∈ [0,1]ᴺ, 2,500 to 8,000 iterations. One sparse factorization gives η and its
   gradient.
3. **Fix pixels a few at a time.** Sort pixels by how close they are to 0 or 1. Fix the most
   decided ones. Re-optimize the pixels still free for up to 100 iterations. Repeat until none
   is free. The free pixels keep the resonance on the target frequency while the rest of the
   structure becomes binary. This step is Codex's (`research/lowdesign/codex2/`).
4. **Climb with exact flips.** With G = A⁻¹ restricted to the design pixels, the response
   after flipping any set S of pixels is exact and cheap (the Woodbury identity):
   x_s′ = x_s + λ_Sᵀ D (I − G_SS D)⁻¹ x_S. Every single flip costs O(1) and every pair O(1).
   The search applies the best single flip while one helps, then scans every pair, and stops
   when no single flip or pair helps. An accepted flip updates G by a rank-|S| formula. At 5λ
   and above G is kept for the 14,000 most sensitive pixels only, chosen again at each
   refresh. The final value is always a fresh solve.

Steps 3 and 4 work as a pair. The last fixing stages often detune the resonance and the value
collapses. The exact flips then retune it within a few dozen moves and keep climbing.

## Evidence for each step

**The bound's solution as a start is worth a factor of 1.5 to 3.2.** Same pipeline, same
compute, best seeded run against best run from a uniform or noise start:

| Size | From the bound's solution | From uniform or noise |
|---|---:|---:|
| 2λ | 101.7 | 58.7 |
| 3λ | 606.8 | 214.0 |
| 4λ | 995.1 | 311.5 |
| 5λ | 1,225.7 | 483.5 |
| 6λ | 1,407.1 | 942.9 |
| 7λ | 1,582.7 | 858.9 |

The unseeded designs fill 42% to 52% of the square with material and reach Q of 5,500 to
46,000. The seeded ones fill 4% to 41% and reach Q of 8,500 to 72,000. The two families are
different kinds of structure.

**The exact flips recover designs that fixing detunes.** Value after the last fixing stage,
then after the exact ascent: 1.92 → 76.0 (2λ), 7.14 → 588.7 and 2.45 → 591.1 (3λ),
4.28 → 851.7 and 2.10 → 896.0 (4λ), 2.48 → 1,407.1 (6λ), 22.6 → 1,582.7 (7λ). A low value
after fixing says the resonance moved off the target frequency. It says little about the
shape.

**The binary design ends above the grey one at every size.** Grey value before fixing, then
the final binary value: 70.7 → 101.7, 376 → 607, 795 → 995, 963 → 1,226, 1,173 → 1,407,
891 → 1,583. The grey optimizer was stopped on an iteration cap each time and had not
converged. So the grey stage's job is to find the right kind of structure, and the exact
flips do the fine optimization.

**How slowly to fix.** The share of free pixels kept at each stage, with 100 re-optimization
iterations per stage:

| Size | Keep 75% | Keep 90% | Keep 95% | Keep 97% |
|---|---:|---:|---:|---:|
| 2λ, 5,000 grey iterations | 80.4 | 91.4 | 98.1 | · |
| 2λ, 8,000 grey iterations | · | 94.8 | · | 101.7 |
| 3λ | 606.8 | 588.7 | 591.1 | · |
| 4λ | 851.7 | 896.0 | 995.1 | · |

Slower fixing helped at 2λ and 4λ and made no difference at 3λ. One run per cell, so this is
a trend to confirm. Cutting the re-optimization to 25 or 40 iterations per stage at 2λ gave
89.9 to 94.0 from the same grey design that gave 101.7 with 100, so the re-optimization
depth matters as much as the schedule.

### All pipeline runs

Every row's last value is re-scored by `builder/ldos_score.py`. Regenerate with
`research/lowdesign/claude/summarize.py runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude`.

| Size | Start | Grey iterations | Kept free per stage | Grey | After fixing | After exact ascent | Share of ceiling | Ascent stopped at | Q | Fill |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 2λ | noise (noise1-g5000-s75) | 5,000 | 0.75 | 33.01 | 38.82 | 53.237 | 26.0% | local optimum, 3751 moves | 5,546 | 44.4% |
| 2λ | noise (noise2-g5000-s75) | 5,000 | 0.75 | 35.03 | 31.46 | 55.440 | 27.0% | local optimum, 2883 moves | 5,885 | 42.9% |
| 2λ | bound seed (seed-g1500-s75) | 1,500 | 0.75 | 52.25 | 1.92 | 76.015 | 37.1% | local optimum, 2589 moves | 8,492 | 40.6% |
| 2λ | bound seed (seed-g5000-s75) | 5,000 | 0.75 | 64.22 | 78.06 | 80.393 | 39.2% | local optimum, 1843 moves | 9,463 | 40.1% |
| 2λ | bound seed (seed-g5000-s90) | 5,000 | 0.9 | 64.22 | 86.22 | 91.381 | 44.6% | local optimum, 1625 moves | 11,868 | 39.8% |
| 2λ | bound seed (seed-g5000-s95) | 5,000 | 0.95 | 64.22 | 51.98 | 98.088 | 47.8% | local optimum, 1272 moves | 13,310 | 39.1% |
| 2λ | bound seed (seed-g8000-s90) | 8,000 | 0.9 | 70.70 | 92.53 | 94.849 | 46.2% | local optimum, 955 moves | 12,637 | 37.5% |
| 2λ | bound seed (seed-g8000-s97-fi40) | 8,000 (reused), 40 per stage | 0.97 | 70.70 | 83.14 | 92.624 | 45.2% | local optimum, 1525 moves | 12,295 | 38.1% |
| 2λ | bound seed (seed-g8000-s97) | 8,000 | 0.97 | 70.70 | 99.74 | 101.705 | 49.6% | local optimum, 1074 moves | 14,313 | 39.0% |
| 2λ | bound seed (seed-g8000-s98-fi40) | 8,000 (reused), 40 per stage | 0.98 | 70.70 | 47.79 | 93.957 | 45.8% | local optimum, 1170 moves | 12,359 | 38.4% |
| 2λ | bound seed (seed-g8000-s985-fi25) | 8,000 (reused), 25 per stage | 0.985 | 70.70 | 31.05 | 89.897 | 43.8% | local optimum, 1314 moves | 11,530 | 38.0% |
| 2λ | uniform (uniform-g5000-s75) | 5,000 | 0.75 | 34.01 | 39.73 | 58.681 | 28.6% | local optimum, 5730 moves | 6,430 | 47.3% |
| 3λ | noise (noise1-g5000-s75) | 5,000 | 0.75 | 146.89 | 5.93 | 213.992 | 31.1% | time limit, 4200 moves | 20,610 | 51.7% |
| 3λ | noise (noise2-g5000-s75) | 5,000 | 0.75 | 132.02 | 154.16 | 192.118 | 28.0% | time limit, 4136 moves | 17,794 | 48.9% |
| 3λ | bound seed (seed-g5000-s75) | 5,000 | 0.75 | 376.24 | 156.80 | 606.778 | 88.3% | local optimum, 2095 moves | 53,206 | 23.9% |
| 3λ | bound seed (seed-g5000-s90) | 5,000 | 0.9 | 376.24 | 7.14 | 588.659 | 85.7% | local optimum, 2645 moves | 49,435 | 24.3% |
| 3λ | bound seed (seed-g5000-s95) | 5,000 | 0.95 | 376.24 | 2.45 | 591.110 | 86.0% | time limit, 4607 moves | 49,426 | 26.3% |
| 3λ | uniform (uniform-g5000-s75) | 5,000 | 0.75 | 139.63 | 134.60 | 192.620 | 28.0% | time limit, 4094 moves | 16,935 | 48.5% |
| 4λ | noise (noise1-g4000-s75) | 4,000 | 0.75 | 318.18 | 112.83 | 311.524 | 26.7% | time limit, 1652 moves | 25,966 | 43.4% |
| 4λ | bound seed (seedc-g4000-s75) | 4,000 | 0.75 | 794.59 | 4.28 | 851.668 | 72.9% | time limit, 1544 moves | 51,411 | 16.5% |
| 4λ | bound seed (seedc-g4000-s90) | 4,000 | 0.9 | 794.59 | 2.10 | 896.036 | 76.7% | time limit, 1013 moves | 57,406 | 15.9% |
| 4λ | bound seed (seedc-g4000-s95) | 4,000 | 0.95 | 794.59 | 322.56 | 995.076 | 85.2% | pod shutdown; mask saved at move 1500, 1500 moves | 62,264 | 14.5% |
| 4λ | uniform (uniform-g4000-s75) | 4,000 | 0.75 | 274.63 | 215.06 | 308.484 | 26.4% | time limit, 1500 moves | 24,613 | 46.5% |
| 5λ | noise (noise1-g2500-s75) | 2,500 | 0.75 | 465.09 | 59.45 | 482.084 | 29.9% | local optimum, 176 moves | 42,536 | 46.2% |
| 5λ | bound seed (seed-g3000-s75) | 3,000 | 0.75 | 963.49 | 497.63 | 1225.746 | 76.1% | time limit, 684 moves | 67,011 | 9.2% |
| 5λ | uniform (uniform-g2500-s75) | 2,500 | 0.75 | 471.93 | 36.54 | 483.508 | 30.0% | time limit, 1233 moves | 38,856 | 43.8% |
| 6λ | noise (noise1-g2500-s75) | 2,500 | 0.75 | 715.92 | 737.74 | 942.865 | 46.7% | local optimum, 662 moves | 45,874 | 50.1% |
| 6λ | bound seed (seed-g3000-s75) | 3,000 | 0.75 | 1172.71 | 2.48 | 1407.055 | 69.7% | time limit, 354 moves | 71,553 | 5.8% |
| 6λ | uniform (uniform-g2500-s75) | 2,500 | 0.75 | 724.12 | 49.79 | 892.371 | 44.2% | time limit, 1954 moves | 45,090 | 47.2% |
| 7λ | noise (noise1-g2500-s75) | 2,500 | 0.75 | 729.82 | 534.25 | 849.670 | 35.5% | time limit, 808 moves | 44,302 | 45.6% |
| 7λ | bound seed (seed-g2500-s75) | 2,500 | 0.75 | 890.75 | 22.64 | 1582.664 | 66.1% | local optimum, 2322 moves | 67,738 | 4.1% |
| 7λ | uniform (uniform-g2500-s75) | 2,500 | 0.75 | 822.81 | 473.71 | 858.866 | 35.9% | time limit, 1070 moves | 43,475 | 42.2% |


## What the designs look like

The material sits mostly along the rim of the square, and the interior is mostly empty with
thin curved lines one or two pixels wide. The share of pixels holding material falls with
size: 41% at 2λ, 24% at 3λ, 14% at 4λ, 9% at 5λ, 6% at 6λ and 4% at 7λ. The quality factor of
the resonance is about 16,600 at 2λ and 53,000 to 72,000 from 3λ up. The light is stored mainly in the empty interior, which
is how the resonance lasts this long in a material that absorbs.

These masks are exact binary designs on the λ/40 grid, which is what the bound is stated for.
They contain features one pixel wide (λ/40) and are not fabrication-ready. They answer the
question "how tight is the bound on this discrete problem". They do not yet answer "what
device should be built".

### The same masks on a grid three times finer

`research/lowdesign/claude/gridcheck.py` splits every pixel into 3×3 cells of a λ/120 grid,
keeps every physical length, finds the resonance again and scores the mask at its peak.
Runs: `runs/20261111T182032Z-desktop-lowdesign-claude-gridcheck-L{2,3}/`.

| Design | λ/40, at f = 1 | λ/120, at f = 1 | λ/120, at its peak | Peak frequency | Q at λ/40 → λ/120 |
|---|---:|---:|---:|---:|---:|
| 2λ (the 101.7 mask) | 101.705 | 1.22 | 93.10 (92%) | 1.00573 | 14,600 → 13,300 |
| 3λ | 606.778 | 1.03 | 484.33 (80%) | 1.00549 | 53,500 → 42,500 |

The finer grid moves the resonance up by 0.55% in frequency, which is about 80 linewidths at 2λ and 290 at 3λ,
so the value at f = 1 falls to about 1. At the shifted frequency the enhancement
keeps 80% to 92% of its λ/40 value. The designs are real resonators and their exact tuning
belongs to the grid. A design meant for a finer grid has to be tuned on that grid.

## What did not work

- **The old method at low loss.** Filtered density optimization with a projection ramp, then a
  polish. It gave 24.4 at 2λ and 75.0 at 3λ. On the pod at 4λ to 7λ it gave 3 to 68 against
  ceilings of 1,168 to 2,395. The resonance is lost when the projection sharpens.
- **Exact flips alone.** Starting from the old 2λ floor (24.37) the exact ascent stopped at a
  local optimum of 38.19 after 4,076 moves. The starting basin decides the outcome.
- **Structured cavities** (Codex, `research/lowdesign/codex/REPORT.md`). Rings, Bragg mirrors,
  whispering-gallery discs and defect cavities, tuned by parameter sweeps: best 5.18 at 2λ and
  12.0 at 3λ.
- **Tracking the resonance peak during optimization** (`peakopt.py`, 42 runs on the pod): peaks
  of 10 to 46 at 2λ. The tracker pinned itself at the edge of its frequency window.
- **Rounding the seed directly.** Thresholding or randomized rounding of the bound's density
  scores about 1. The seed is a starting point and carries no usable rounding probabilities.
- **Stopping the fixing early.** The late fixing stages look idle in the logs: the value sits
  flat or collapses once under about 6% of the pixels are free. Stopping there and handing
  the design to the exact flips was tested at 3λ from the same grey design
  (`runs/20261111T194759Z-desktop-lowdesign-claude-stopfree-L3/`). It reached 557.1 with the
  stop at 6% free and 441.6 with the stop at 20% free, both still climbing at a 55-minute
  limit, against 606.8 for the full schedule. So the late stages do matter, and the shortcut
  costs at least 8% at 3λ. At 10λ the same comparison gave 1,474.3 against 1,768.2, a cost of
  17%.
- **Kicks and restarts around a local optimum** (`ils.py`, six runs of two hours): 73.92 rose
  to 74.44 at best (unverified tracked values). Perturbing a few pixels and climbing again returns to nearly the same value.
- **Forced mirror symmetry, a lower-loss guide objective, and deeper triple-flip scans**
  (Codex, `research/lowdesign/codex3/REPORT.md`): symmetrized masks scored about 1, the
  lower-loss guide ended below the plain run (78.88 against 79.43), and 48 extra anchored
  scans found no triple that the cheap scan had missed.

## Release and re-fix (Codex)

Codex's third session improved a finished binary design by cycles: release about 500 pixels
on the material boundary to grey, optimize them with the source-response phase held fixed
(SLSQP), fix them again in stages, then run the exact flips. Four cycles took a 73.92 design
to 81.89 (`research/lowdesign/codex3/REPORT.md`; I re-scored its mask: 81.89113263767823
with the dense scorer).

A fourth session applied the cycles to the 101.7 design for 45 minutes and reached
**114.6547** (`research/lowdesign/codex4/REPORT.md`; re-scored: 114.65470343750651 with the
dense scorer). Three things from that session:

- Choosing which pixels to release mattered. Codex ranked pixels by the gain available after
  removing the direction that only detunes the resonance, and released the top 512 to 1,024.
  That gave 109.0 and 110.4 from a 103.2 parent, where a random boundary set gave 106.3.
- Crossing two good designs worked as a last step. Releasing exactly the 716 pixels where a
  113.16 design and a 110.41 design disagree, then re-fixing and climbing, gave the 114.65.
- Exact flips alone added 0.04% to the 101.7 design. The gains came from changing the shape.

Codex also measured where each design loses its energy. The 2λ designs lose about 75% of it
to radiation and 25% to absorption. The 3λ design loses 75% to absorption and 25% to
radiation. So the 3λ design already confines light about as well as the material allows, and
the 2λ designs still leak. Whether a 2λ square can confine much better is the open question
behind the 2λ gap.

## How other fields treat the same problem

Three reviews were written for this: `research/lowdesign/codex2/REVIEW.md` (Codex, from first
principles and across fields), `docs/lit-review/2026-11-11-design-methods-across-fields.md`
and `docs/lit-review/2026-11-11-low-loss-designs.md` (literature agents; they read abstracts
and HTML pages, so treat their numbers as leads). The points that shaped the experiments:

- **Exact discrete methods stop at a few hundred variables.** Branch and bound on mixed-integer
  semidefinite programs, Benders decomposition and sphere decoding all need a cheap, tight
  bound at every node. Our bound costs minutes to hours per evaluation and the problem has
  6,400 to 78,400 variables. No field solves this size exactly.
- **Relax, round, then improve locally, and report against the bound.** Sensor selection
  (Joshi and Boyd), MIMO detection by semidefinite relaxation, and truss sizing all work this
  way. The convex bound says how far the design is from optimal. This is the template we
  follow. The approximation guarantees those fields enjoy (for example 0.878 for Max-Cut)
  do not transfer, because our objective is a resonant rational function of the design.
- **Fix the decided variables and re-solve the rest.** Integer programming calls this diving,
  and compressed sensing calls it support selection and refit. It is step 3 above, and it was
  the single most effective transfer.
- **Local search with exact low-rank updates.** Direct binary search in computer-generated
  holography and a recent precomputed-Green's-function method in photonics (arXiv 2501.18054)
  both score a pixel flip exactly from a stored inverse. Step 4 is this idea with pairs added
  and with the update applied to the whole inverse.
- **Large-neighbourhood search.** Free a chosen subset, solve that subproblem well, keep the
  result if it is better. Codex's release and re-fix cycles are this.
- **Carry the resonance through rounding.** Structural and acoustic band-gap optimization and
  the high-Q photonics literature (Liang and Johnson; Shaker and co-authors, arXiv 2511.16643)
  widen the resonance during rounding with artificial loss or a frequency-averaged objective,
  or track the eigenfrequency. We tested one form of tracking and it failed. The fixing
  schedule solves the same problem a different way: the free pixels do the retuning.

## Published designs for comparison (leads, read from abstracts and HTML)

- Chao, Amaolo, Molesky and Rodriguez (arXiv 2504.10469) report designs within about a factor
  of two of their bound on this same setup. Their designs are grey: the text says no
  binarization was applied.
- Shaker, Martinez de Aguirre Jokisch, Chao and Johnson (arXiv 2511.16643) report a design
  about 2.9 times below the bound at 3λ with the same material, binary except for a one-pixel
  interface layer, with Q near 39,000.

Our 3λ design is binary and sits 1.13 times below our ceiling. I have not read either paper's
PDF in full, the instances may differ in emitter distance, and their designs may carry
feature-size limits ours lack. Check all three before quoting this comparison anywhere.

## Confidence and falsifiers

| Claim | Confidence | What would falsify it | Status |
|---|---:|---|---|
| The listed masks score the listed values on the λ/40 instances | 99% at 2λ and 3λ, 95% above | A solver that shares no code with the optimizer disagrees | Two scorers agree to 10 digits at 2λ and 3λ. Above 3λ one fresh sparse solve, which shares its operator assembly with the optimizer |
| At 3λ the relaxation is tight to within 12% | 90% | The 3λ ceiling (687.16, one checker) fails the second checker | Follows from design ÷ ceiling. The ceiling rests on one checker |
| Starting from the bound's solution is worth a factor of 1.5 to 3 | 80% | Unseeded runs given the same number of moves reach the seeded values | Seeded beats unseeded at every size from 2λ to 7λ. Unseeded runs at 3λ and 4λ stopped on the time limit and were still climbing slowly |
| Slower fixing gives better designs | 60% | Repeats with other seeds overlap, or 3λ repeats keep showing no trend | One run per setting. It helped at 2λ (80.4, 91.4, 98.1, 101.7) and 4λ (851.7, 896.0, 995.1) and did nothing at 3λ (606.8, 588.7, 591.1) |
| Most of the remaining 2λ gap (56% of the ceiling) is a search gap | 40% | A stronger relaxation that certifies well below 205, or repeated searches that stall near 115 | Unknown. Each new search idea today still raised the 2λ design (24 → 38 → 74 → 82 → 102 → 115), and the 2λ designs lose most of their energy to radiation |

## Cost

One AWS c8a.16xlarge (64 vCPU, 123 GB), slot `lowdesign`, 15:49 to 19:20 UTC, 3.52 h, **$12.19**
against a $15 budget. The ledger reads $502.10 afterwards. The four Codex sessions and the
scoring ran on the desktop.

Time for the winning design at each size, on that machine (fixing on one core, flips on two
to twelve):

| Size | Grey and fixing | Exact flips | Flip moves |
|---|---:|---:|---:|
| 2λ | 58 min | 5 min | 1,074 |
| 3λ | 31 min | 49 min | 2,095 |
| 4λ | 104 min | 61 min, cut off | 1,500 |
| 5λ | 49 min | 52 + 63 min, cut off | 1,388 |
| 6λ | 79 min | 49 + 56 min, cut off | 1,455 |
| 7λ | 106 min | 75 min | 2,322 |

Codex's 114.65 at 2λ took a further 45 minutes on the desktop. The 10λ run used a second pod:
one c8a.4xlarge (16 vCPU, 30 GB), 3.58 h, $3.15. The ledger reads $505.24 after both.

## What to try next

1. **Run the pipeline to the end at 4λ to 10λ.** The exact ascents there stopped on time
   limits or searched a subset of the pixels. A full-size G needs 10 GB at 4λ, 26 GB at 5λ, 53 GB at 6λ and 98 GB at 7λ, so one
   large-memory CPU machine covers all four.
2. **Slower fixing at 5λ and above.** It helped at 2λ and 4λ. At 5λ to 7λ only the fastest
   schedule (75%) has been run.
3. **Release and re-fix cycles on the 3λ to 7λ designs**, as Codex did at 2λ.
4. **Settle 2λ.** Either a better design or a lower ceiling from a stronger relaxation. More
   release and re-fix cycles are the cheap first step: they were still gaining when the
   45 minutes ran out.
5. **Tune a design on a finer grid.** The λ/120 check above shows the resonance survives and
   moves by 0.55%. Running the exact flips on the fine grid would retune it at f = 1.
6. **Feature-size limits.** Remove one-pixel features and measure the cost in η. This connects
   the designs to something that could be made.
