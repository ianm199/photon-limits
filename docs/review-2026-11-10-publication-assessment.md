# Assessment: validity, novelty and the path to publication

Date: 2026-11-10. Repository head 4d332d20 plus the uncommitted README and HANDOFF sync.
This is one reviewer's independent read. It uses the project's notes as input and reaches
its own conclusions. Confidence numbers are mine.

## How this was done

- I read README.md, HANDOFF.md, the results register, the 3D plan and log, the B1 write-up,
  the original report and the notes on Princeton's and Stanford's published numbers.
- Three independent checks ran in fresh agents that were given the code and no conclusions:
  a web literature search (about 35 searches), a line-level audit of `certifier/` and
  `verify2/`, and a first-principles audit of the problem formulation in `builder/`,
  `gcd/` and `research/3d/`.
- I ran `./check.sh` (11 of 11 pass) and re-ran five proof bundles on the current certifier
  build: 0.5λ, 1λ, 2λ, the 1λ low-loss bundle and the mode converter with the phase
  equality. All five reproduce their recorded values to the last digit.
- Not done: no new solves, no pod, no read of the Optics Express version of 2504.10469 or
  of the Miller group's sparse-QCQP paper, and no review by a physicist.

## 1. Bottom line

1. **The numerical core is sound.** The certified numbers are valid upper bounds on the
   discrete instances they are stated for. Confidence 0.9.
2. **The 2D emitter ladder is a publishable result.** It needs about two to three weeks of
   consolidation first.
3. **The physics-facing claims are weaker than the numerical ones.** Every number belongs to
   a λ/40 instance whose value moves about 15% when the source moves one grid cell. The
   project has never refined the grid under a bound.
4. **The comparison with Princeton is unresolved.** It rests on values read off a raster
   figure and on a reconstructed instance.
5. **The 3D work is promising and unfinished.** The B1 sentence "708 is 19% of 3,736" compares
   two different models and should be withdrawn as written.
6. **No domain expert has read any of it.** Every review so far came from a model. The note
   to a physicist is still a draft.

My recommendation: write one paper on certified 2D bounds at scale with the open toolkit,
send three emails this week, and hold the 3D work for a second piece.

## 2. What is done, by strength of evidence

| Result | Evidence | Confidence it holds as stated |
|---|---|---:|
| Proof pipeline: Rust certifier, second checker in Python, 32 bundles with one-command verification | Code audit found no path to a false certificate; five bundles re-ran today | 0.9 |
| 2D emitter, Im χ 1e-2, tight per-pixel bounds from 0.5λ to 4λ | Two solvers agree to 1e-9; two checkers through 4λ (3λ has one) | 0.95 |
| 7λ tight on the axis instance, 43.623003 (78,961 pixels) | Two checkers | 0.95 |
| 10λ fast GCD, 56.403403 (160,000 pixels) | Two checkers; the second ran outside the bundle | 0.93 |
| Low loss (Im χ 1e-4): tight at 0.5λ to 3λ; fast GCD at 3λ to 7λ and 10λ | 1λ has two checkers and a proved bracket; everything from 2λ up has one checker | 0.85 |
| Fast GCD lands within about 1.4% of the tight bound at 2λ to 10λ | Same-instance pairs at 4λ (+0.02%), 7λ (+0.79%), 10λ (+1.34%) and low-loss 3λ (+1.39%) | 0.85 |
| Design floors: 82% to 93% of the ceiling at Im χ 1e-2, 11% at low loss for 2λ and 3λ | Interval-verified scores; none above a ceiling; nothing past 3λ | 0.9 for the numbers |
| Mode converter: the published 0.981 is an unconverged solve; the converged value of the published code's SDP is 0.979039 | Original Julia rerun; two checkers | 0.9 |
| Mode converter: the published code doubles the excitation term | A real design satisfies the physical constraints to 4e-18 and violates 196 of 800 coded ones | 0.8 |
| 3D voxel cubes to 512 voxels, three constraint sets compared | Certified; grid is λ/12 | 0.9 for the numbers |
| 3D ball: 15.266431 and 12.954534 | Certified on truncated models only; values still rise with refinement | 0.9 for the finite model; not a bound on the ball |
| B1 GaP region: 3,736.14 at 8 nm voxels | Certified on eight blocks, one checker; solve stopped at gap 1e-3 | 0.9 for the discrete model; see section 3.7 |

## 3. Validity

### 3.1 The numerical proof chain holds

- **Every certified point is proved directly.** The solvers, the factorizations and the
  eigenvalue estimates only supply witnesses. A bad witness makes the proof fail.
- **The correction is proved at the corrected point.** When the certifier raises y_ν, it
  runs a full proof at the new value. Nothing is extrapolated.
- **The final arithmetic is exact.** The objective is a rational number, rounded to the safe
  side.
- **The rounding bounds re-derive.** The audit re-counted the main error terms and found
  about 2× slack.

Remaining risks, in order:

1. **The spec file defines the problem, and both checkers read the same spec.** A wrong
   normalization or source index at 7λ or 10λ would pass both. The conformance tests that
   tie a spec to an independent solve stop at 2λ. Confidence that such an error exists:
   0.05. One independent forward solve of a random design at 7λ and 10λ closes this for
   cents.
2. **Many headline numbers have one checker.** The list: every low-loss value from 2λ up, the
   7λ ε 1e-10 value, the blended 10λ value, 3λ tight, all 3D values and B1.
3. **No exact-rational test covers the whole sparse assembly.** The project's own notes list
   this as open.

### 3.2 The formulation is a valid relaxation

- The per-pixel constraints follow from the discrete Helmholtz equation for every binary
  design. The audit checked signs, conjugates and factors against the code and ran a
  numerical check: constraint residuals of 5e-15 on a random design, and the lifted objective
  equal to a fresh FDFD solve to 1e-15.
- Weak duality holds for any dual the certifier accepts. It does not depend on the ε shift,
  on the identity direction or on the conversion of GCD multipliers.
- The ε shift, the mirror solve and a non-passive PML can only loosen a bound or cause a
  refusal. None can produce a number that is too low.

### 3.3 The distance from the discrete instance to physics is the main weakness

The project's own audit table at 1λ, Im χ 1e-4 (docs/correctness-audit.md) shows how
sensitive the bound is:

| Change from the stated setup | Per-pixel optimum |
|---|---:|
| none | 4.5733 |
| source 7 cells from the design (one cell closer) | 5.3798 |
| source 9 cells from the design (one cell farther) | 3.9739 |
| design side 39 cells | 4.0675 |
| λ/20 grid | about 5.9 |

- **One cell of source distance moves the bound about 15%.** The near field of the dipole
  sets the value.
- **The source distance is ambiguous by half a cell.** The code places the source 8 cells
  from the nearest pixel centre, which is 7.5 cells (0.1875λ) from the design's edge. The
  notes call this 0.2λ. Half a cell is worth about 7%.
- **No bound has been recomputed on a finer grid at a fixed physical geometry.** The
  original report listed this check as required. A fixed design moves 2.7% from λ/40 to
  λ/320, and the bound could move more.
- **Two instance families and two PML gradings coexist.** Offset and axis values differ by
  10.6% at 1λ. The low-loss series mixes R = 1e-8 and ln R −30.

This does not make any number wrong. It limits what the numbers mean. A reader will ask how
the 10λ bound changes at λ/80, and the project cannot answer today.

### 3.4 The comparisons with published numbers are not settled

**Princeton (arXiv 2504.10469).**

- The comparison values come from pixel measurements of a raster figure. No data file or
  script is public.
- At 1λ the figure reads 4.37, below the proved lower end 4.5729808 of our relaxation. At
  2λ to 6λ the figure sits 6% to 14% above our certified values.
- The paper's own Fig. 5 gives 864 to 1,052 at 4λ, while its Fig. 2a gives about 1,300 at
  4λ. Our certified 4λ values are near 1,168. So the paper's two figures use different
  settings, and at least one differs from our instance.
- The half-cell ambiguity in section 3.3 is large enough to explain the 1λ gap. I put 0.5 on
  an instance difference, 0.3 on a figure or convergence issue on their side, and 0.2 on
  something else.
- The earlier note that calls the figure wrong at confidence 0.9 overstates it. The
  supportable sentence is: on our reconstruction of the setup, 4.37 is below the relaxation
  optimum.

**Stanford (arXiv 2204.05243).**

- The unconverged 0.981 is solid: the original Julia code reproduces it, and a converged
  solver gives 0.979.
- The doubled excitation term is probably a real bug in the published code. It moves the
  bound by 0.0004, and the paper's conclusion stands.
- The output weighting question matters more: the best design scores 0.966 with the code's
  weighting and 0.860 without it.
- The literature search found no erratum or reproduction. These points belong in an email to
  the authors before they appear in print.

### 3.5 The sandwich evidence is thin where it matters

- Designs were scored against ceilings only up to 3λ. Nothing tests the 4λ to 10λ ceilings.
- The reported score reuses the bound's own Green's matrix. A fresh FDFD solve agrees to
  1e-13, but both use the same operator code, so neither tests the discretization.
- At low loss the best designs reach 11% of the ceiling. Princeton reports bound-seeded
  designs within about a factor of 2 of their bound on this problem class. That figure comes
  from the project's primer; I did not re-read the paper for it. Our optimizer is probably
  the weak side at low loss. Confidence 0.6.

### 3.6 The 3D ball numbers are finite-model values

- Each certified value bounds a truncated spherical-wave model. A truncated model restricts
  the polarization, so its bound can rise as the basis grows. The certified values do rise:
  12.87, 13.05, 13.09 as l_max goes 24, 48, 64 on the capped layout.
- The headline moved from 16.4 to 15.8 to 14.9 to 15.27 and 12.95 within three days as the
  optimizer and the constraints changed. That history says the result is not yet stable.
- The project is holding this result to a standard the field does not use. The published
  bound on this instance (2008.08168) reports numerically converged truncated values with no
  continuum proof. A converged series in l_max and radial cells, with the two necessary
  conditions enforced, is publishable. The rigorous continuum chain has 0.30 odds by the
  project's own estimate and I would stop it.

### 3.7 B1 does not yet support its headline

- **The 708 value was not computed on the 8 nm grid.** The region's outline contains the
  device. Its material sits 4 nm from the dipole, and the grid's nearest material is 5.66 nm
  away, so the grid can hold only a staircased version. No voxel version of the device was
  built or scored, and 708 comes from another group's mesh.
- **The ceiling has no continuum limit as computed.** Each grid uses its own smallest
  keep-out, so the grid spacing and the keep-out change together. At a fixed 35.4 nm
  keep-out, refining from 50 nm to 16.7 nm voxels cut the ceiling from 198 to 52.
- **The divergence with separation is known physics.** Chao et al. (2209.08668) show LDOS
  bounds growing as the emitter approaches the material, as 1/d³ in 3D.
- **The relaxation is loose at this index.** The project's own voxel study found the
  per-voxel bound 2× or more above designs at χ = 12, growing with size. The best design on
  the 8 nm grid is 162 against 3,736.

The supportable statement today: on an 8 nm voxel model with material at least 5.66 nm from
the dipole, the per-component relaxation certifies 3,736. The sentence about room for
designs 5× better than 708 should go.

### 3.8 Process

- Numbers changed many times within hours, and the register lists 41 stale statements. The
  register is hand-kept, which is how the stale statements arose.
- All reviews were done by models. They caught real errors, including the zone source term
  and the withdrawn claims of 2026-11-04. They do not replace a physicist who works on
  bounds.
- Spend is $472 against a last written cap of $300.

## 4. Novelty

The literature search found the following. A failed search is weak evidence, so each verdict
carries a confidence.

| Claim | Closest prior art found | Verdict | Confidence it is new |
|---|---|---|---:|
| Rigorous floating-point certificates for photonic bounds | None in photonics. The method is standard in optimization (VSDP; rational certificates for sums of squares; arXiv 2512.17713 for quantum bounds) | New to the field, known elsewhere | 0.8 |
| Photonic bounds computed on GPUs | None. dolphindes is CPU only | New, as engineering | 0.85 |
| Per-pixel-constraint bounds on a square region of 160,000 pixels | 57,600 (2504.10469). The Miller group's sparse-QCQP paper reportedly reaches 100 wavelengths on elongated regions; its largest operator in our notes is 8,400 | A factor of 2.8 in pixels. Read the Miller paper before claiming a record | 0.7 |
| Tight per-pixel interior-point solve at 78,961 pixels | Interior-point bounds near 10⁴ unknowns | New in scale | 0.75 |
| Few-constraint bound against the per-pixel bound across sizes | One size in the dolphindes docs (2% to 3% at 400 unknowns) | The size sweep looks new. It speaks to the tutorial's open question 11 | 0.7 |
| Chordal completion for these SDPs | Published by the Miller group | The idea is published. The GPU implementation on square regions is new | 0.3 for the idea |
| Mirror-symmetry reduction | dolphindes lists symmetry options; symmetry reduction of SDPs is classical | Incremental | 0.3 |
| The 0.981 correction and the doubled term | No erratum found | New and small | 0.8 |
| 3D bounds with thousands of local constraints; 3×3 against scalar constraints | None found. Tensor constraints exist in 2D at small scale (Kuang and Miller) | New, on coarse toy instances | 0.6 |
| Polar-band bounds on the ball | None found | New if it converges | 0.6 |
| Published devices against per-device computed bounds | None found for these devices | New in principle; B1 does not deliver it yet | 0.6 |

My read of the whole:

- **The strongest claim is the combination.** Bounds that come with a proof anyone can
  re-run, at nearly three times the published size, with a measured dollar cost per bound.
- **The certificate earns its place through what it caught.** It exposed an unconverged
  published bound, GPU solvers that printed "Problem Solved" at wrong values, a PML that was
  not passive, and an instance that was not mirror symmetric. Those four cases are the
  argument a physicist will accept.
- **The scale claim is modest.** It is a factor of 2.8 in pixels. At Princeton's loss level
  the 160,000-pixel value has one checker.
- **None of the solver ideas is new by itself.** The contribution is the engineering and the
  measurement.

## 5. How I would organize the work

### 5.1 One paper now

Working title: certified per-pixel bounds for 2D photonic design at 100 square wavelengths
on one GPU.

Claims, in order:

1. A proof format and two independent checkers for photonic bound certificates.
2. Certified emitter bounds from 0.5λ to 10λ at Im χ 1e-2 and 1e-4.
3. The few-constraint method measured against the per-pixel bound at each size.
4. Time and dollars per bound on named hardware.
5. Four cases where certification changed a number.

In the paper: the completion interior point with the mirror split, fast GCD on a GPU, the
design floors, the mode-converter reproduction as a short section.

Out of the paper: the 3D ball, B1, the mode-converter design-class ceilings, the low-rank
solver history, 14λ and beyond.

### 5.2 Work before submission, in order

| # | Task | Why | Rough cost |
|---|---|---|---|
| 1 | Send three emails: the Princeton authors (data and script for Fig. 2a, the source-distance convention, the Fig. 5 settings), the Stanford authors (the doubled term and the weighting), and the physicist friend | Every comparison with published work depends on the answers. The original plan put this in week 1 | Free |
| 2 | Fix one canonical instance: one family, one PML grading, the source distance stated to the design edge | Removes the zoo of variants | Desktop |
| 3 | Grid study at 1λ and 2λ: λ/40, λ/80, λ/160 at fixed physical geometry, both loss levels, tight solves | Answers the first question a referee will ask | A few dollars of GPU |
| 4 | Independent forward solve of a random design at 7λ and 10λ against the lifted objective | Closes the spec-trust gap at the headline sizes | Cents |
| 5 | Regenerate the whole ladder from one commit on the canonical instance, bundle every value, and run the second checker wherever it accepts | One coherent table from one code state | About $100 to $150 at ledger prices |
| 6 | Tight 10λ on an exactly mirror-symmetric spec | Replaces the blended dual | About $25 |
| 7 | Extend the design floors to 4λ to 10λ, and use bound-seeded starts at low loss | Sandwich evidence at the headline sizes | Tens of dollars |
| 8 | Generate the register from the bundles | Ends hand-kept numbers | Desktop |
| 9 | Release work: a license, the cost table in the README, one outside person reproducing a bundle from a clean machine | The G7 "done when" list | Free |
| 10 | One read by someone who works on bounds | No expert has seen it | Free |

Tasks 1 to 4 decide the framing. If the bound moves more than about 5% between λ/80 and
λ/160, the paper presents discrete-instance bounds with their convergence curve. Princeton's
own values are at λ/40, so the result stays comparable.

### 5.3 The 3D work

- **Voxel constraint sets.** The comparison of traced, per-component and full 3×3
  constraints, with the selective-rows result, is the cleanest 3D finding. It needs finer
  grids than λ/12 and one physical instance. It could be a section of a second paper.
- **The ball.** Replace the continuum proof effort with a convergence study in l_max and
  radial cells, with both necessary conditions enforced on every rung. Report the limit with
  an error bar next to the published 20.8 and the 7.00 design.
- **B1.** Redo it as a ceiling against emitter-to-material distance on a grid that is
  refined at each fixed distance. Build and score a voxel version of the published device.
  Add a lossy run for the real film. Until then, keep B1 out of any public claim.

### 5.4 The repository

- Split the release (builder, solvers, certifier, second checker, bundles, check script,
  pod tools) from the lab notebook (research, logs, 1,135 run folders, dated docs).
- Freeze a claim set before the rerun. Add a number to the paper only when its bundle
  exists.
- Set a written budget for the consolidation. My estimate for tasks 3 to 7 is $150 to $250.

## 6. My main judgments, with falsifiers

| Judgment | Confidence | What would change it |
|---|---:|---|
| The certified 2D numbers bound their discrete instances | 0.9 | An exact inertia count that finds a negative eigenvalue on any bundled dual |
| A 2D paper along section 5.1 is acceptable at an optics journal after section 5.2 | 0.6 | An expert saying the λ/40 near-field sensitivity makes the values uninteresting, or the grid study showing no convergence |
| The 1λ gap to Princeton's figure is an instance difference | 0.5 | The authors' script |
| The published mode-converter code doubles the excitation term | 0.8 | The authors naming a convention under which the coded constraint is physical |
| The low-loss gap between designs and ceilings is mostly our optimizer | 0.6 | Bound-seeded designs that still stop below a quarter of the ceiling |
| B1's "708 is 19% of the ceiling" does not survive as a physical statement | 0.85 | A grid-converged ceiling at 4 nm separation near 3,700 |
| The rigorous continuum proof for the ball is not worth finishing | 0.7 | A short closing argument for obligation 2 |
