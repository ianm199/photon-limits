# Paper outline: certified photonic bounds at scale are cheap (draft, 2026-11-11)

Working thesis, in one sentence: **in 2D, a certified performance bound for a design region of
tens of thousands of pixels costs a few dollars on one rented GPU, a matching design costs a few
dollars of CPU, and the cost of going larger follows a measured law.**

Every number below is already in the repo. Sources: `docs/bundle-table.md`,
`docs/grid-study-2026-11-10.md`, `docs/cost-to-frontier.md`, `docs/low-loss-designs-2026-11-11.md`.

## What the paper can say, sorted by how well it is supported

### Demonstrated (ran, certified, on disk)

| Claim | Evidence |
|---|---|
| Every pixel priced, 0.5λ to 7λ, with a machine-checked proof | Tight ladder at Im χ 1e-2 on the mirror-symmetric family: 1.6830 to 43.0834 at 0.5λ to 7λ, one checker; 43.6230 at 7λ with two |
| 78,961 pixels in 67 minutes on one H100 for $4.47 | 7λ tight solve, 72 GB |
| A 160,000-pixel region certified | 10λ fast GCD: 56.403 (moderate loss, two checkers), 3,376.67 (low loss, one checker). The 10λ tight value 55.550 needed 4% GCD prices blended in |
| Solve time grows as the pixel count to the power 1.4 to 1.6 | Four tight solves from one session, 6,561 to 58,081 pixels, slope 1.4; the 7λ and 10λ runs sit at 1.6. A 2026 tutorial quotes 3.5 to 4 for standard solvers |
| The cheap bound gives up little | Fast GCD against tight at four sizes |
| Designs come close to the low-loss bounds | Binary designs at 56%, 88%, 85%, 76%, 70%, 66% of the bound at 2λ to 7λ and 52% at 10λ |
| The bound tells the design search where to look | Same search from the bound's solution against a blank start: 1.5 to 3.2 times better at every size |
| The proof step catches real errors | A published 0.981 that converges to 0.979; our own refused duals |
| Grid sensitivity is small and measured | λ/40 to λ/120 moves the bound by −0.4% to −1.9% |

### Projected (fitted from the runs above, never run)

| Claim | Projection | What it rests on |
|---|---|---|
| Fast bound, proof and design at 15λ | About $30 in total | Section "Recipe for a larger region" below |
| Fast bound at 20λ | $35 to $53 per solve, proof $3 to $17 | Memory scales with pixels times constraints, so fewer constraints always fit |
| Tight bound at 14λ | $110 to $175, 14 to 22 hours on one 180 GB GPU | Needs about 515 GB of host memory; the probe was never run |

The paper has to label these as projections. A reader can check them, which is their value.

### Not claimed

- Tight bounds past 14λ. One GPU's memory is the limit and no multi-GPU code exists.
- Tight low-loss bounds past 3λ (4λ on the mirror-symmetric family). Precision is the limit.
- A second independent checker past 7λ, or at low loss past 2λ.
- Anything in 3D at scale. Voxel bounds stop at a 1λ cube, and the ball values bound finite models only.
- Fabrication-ready designs. The designs have one-pixel features.

## Sections and figures

1. **The problem and why size was the obstacle.** One figure: the emitter beside the square.
2. **How a bound is proved.** Dual solution, then a separate checker in bounded arithmetic.
   One diagram of the three solvers and the proof step.
3. **Scale.** The tight ladder to 7λ and the 10λ point (explainer chart c3).
4. **Cost.** Time against pixel count with the fitted slope, and the price table (chart c5).
   This is the paper's central figure.
5. **Tight against cheap.** What fast GCD gives up at each size (chart c1).
6. **Low loss.** Bounds to 10λ and the designs under them (chart c2), with two design images.
7. **The bound as a design tool.** The four-step search, seeded against unseeded, cost in CPU hours.
8. **Recipe for a larger region.** The section below, as a worked projection.
9. **What the proof step caught**, and the grid study.
10. **Limits.** The "Not claimed" list, stated plainly.

## Recipe for a larger region (15λ, 360,000 pixels): designed, not run

Predictions are written down here so that a later run tests them.

| Step | Command family | Hardware | Predicted time | Predicted cost |
|---|---|---|---:|---:|
| 1. Build the instance and its sparse spec | `builder/` with `--L 15` | small CPU pod | minutes | under $1 |
| 2. Fast GCD bound, Im χ 1e-4, boundary graded to ln R = −30, about 300 constraints | `gcd/fast.py --operator spec` | one H200, 141 GB | 2 to 2.5 h | $11 to $13 |
| 3. Proof | `certify sparse-ldos` | CPU, 64 GB, 16 threads | 0.5 to 2.5 h | $1 to $4 |
| 4. Seed from the dual | `research/lowerbound/bound_seed.py` (one thread) | desktop | about 1 min | 0 |
| 5. Grey optimization, 2,500 iterations, and the full fixing schedule | `research/lowdesign/claude/fixopt.py` | one core each, three schedules | about 5 h | $6 to $7 for steps 5 and 6 |
| 6. Exact flips on a 14,000-pixel subset until 200 moves gain under 0.5% | `run_flip.py --cand 14000 --flat 0.005` | 3 cores each | 1 to 2 h | |
| 7. Re-score, and score on the ln R = −30 operator | `builder/ldos_score.py`, `pmlcheck.py` | desktop | minutes | 0 |

- **Predicted bound:** the low-loss bound grows by about 330 per wavelength between 7λ and 10λ
  (2,395 to 3,377). Continuing that gives roughly 5,000 at 15λ. Confidence 50% that it lands
  within 10% of that.
- **Predicted design:** 45% to 60% of the bound, from the downward trend of 88%, 76%, 66% at
  3λ, 5λ, 7λ with the fast schedule, and 52% at 10λ. The 10λ design was itself predicted at 50% to 60%
  before it was run.
- **Predicted total:** $24 to $33, and $50 with one failed certification attempt.
- **Most likely failure:** the dual does not certify at first. At 10λ it needed the regraded
  boundary and a correction search.
- **What would falsify the "cost follows a law" claim:** the fast GCD solve taking more than
  5 hours, or the proof needing more than 64 GB.

## What a referee will ask, and what we can answer today

| Question | Answer today |
|---|---|
| Is the 10λ tight number clean? | No. It uses 4% GCD prices. The clean tight route is certified to 7λ |
| Does the cost curve come from one code version? | No. Four points do; 4λ, 7λ and 10λ come from earlier versions and two GPU types |
| How do you compare with the published curve? | 6% to 13% below it from 2λ to 6λ; above it at 1λ, unexplained without the authors |
| Are the designs physical? | On a grid three times finer they keep 80% to 92% of their value at a resonance 0.55% higher in frequency |
| Is anything new versus the Princeton group's code? | Every-pixel pricing at this size, GPUs, the proof step, the cost law, binary designs near the low-loss bound. Fast GCD itself is theirs |

## Cheap work that would firm up the paper (none of it is required to write the draft)

1. One clean timing pass over every size on one code version and one GPU type. The 7λ solve cost $4.47 and the 10λ solve
   about $24, so the pass costs roughly what those two did plus a few dollars.
2. The 15λ recipe above, run once. About $30. It turns the projections into a tested prediction.
3. Read the two papers the design comparison cites, in full.
4. Ask the Princeton authors about the 1λ point and the emitter distance. The emails are deferred.

## Introduction, first draft (four paragraphs, the standard funnel)

1. **Why it matters.** Design software finds good photonic structures and cannot say how much
   better another structure might be. A performance bound answers that with a number no
   structure can beat.
2. **What exists and where it stops.** Bounds of this kind are semidefinite programs whose
   size grows with the number of pixels. Published solves that price every pixel stop near
   ten thousand unknowns, and the cheaper few-constraint method has been shown to 6λ.
3. **The gap, in the field's own words.** A 2026 tutorial (Miller and Monticone) puts the cost
   of standard solvers at the problem size to the power 3.5 to 4. A 2025 paper from Yale asks:
   "When will such a method be viable on large two-dimensional 'square' design regions". The
   Yale quote is verified against the source. The tutorial's wording is paraphrased from our
   notes and must be checked before it is quoted.
4. **Here we show.** A sparse interior-point solver on one GPU prices every pixel of a
   78,961-pixel region in 67 minutes, with cost growing as the pixel count to the power 1.4
   to 1.6. A 160,000-pixel region (10λ on a side) is certified with the few-constraint method.
   Every bound ships with a proof that a separate program checks. Starting a design search
   from the bound's own solution gives binary designs at 56% to 88% of the low-loss bound.
   Then one sentence per section as a roadmap.
