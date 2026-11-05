# 3D: the first certified per-voxel bound

Plan written 2026-11-05. Budget at the start: $238.92 of $300 spent, $61 left.

## End goal

A certified per-voxel upper bound on the Purcell enhancement of a dipole beside a
dielectric cube up to 1λ on a side, at moderate loss (Si-like χ ≈ 12 + 0.1i).
It is compared against the published global-constraint 3D bounds and against our
own 3D inverse design.

- **What is new, stated narrowly** (`docs/lit-review/2026-11-05-3d-bounds.md`, which
  corrects the earlier review's Q3):
  - The only per-voxel 3D vector SDP bound published is 9 voxels. It is Lee, arXiv
    2608.08492, a plasmonic absorption objective with a planar substrate Green tensor and
    a dual eigenvalue shift whose rounding control is not stated.
  - Published 3D bounds at wavelength scale use global or spherical-shell constraints
    (2008.08168, 2102.10175).
  - So the claim is scale (thousands of voxels) with a rounding-controlled certificate.
    It also includes the first measurement of traced vs per-component vs full 3×3 voxel
    constraints; no paper measures that.
  - One threat is unread. Morrison et al., PR Applied 26, 034051 (2026), describe SDPs
    with relaxed local Maxwell constraints for "fully three-dimensional" devices. Its full
    text is paywalled. Read it before any public claim.
- The earlier review listed what a reviewer needs: an instance matched to published 3D
  numbers, an explicit voxel constraint set with its tightening measured, a
  rounding-safe certificate with a grid-refinement study, and moderate loss. Each
  experiment below closes one of those items.
- A 1λ cube at λ/20 is 8,000 voxels and 24,000 complex unknowns, the size of our
  2D 4λ runs.

A device slab (220 nm SOI, a few µm wide) comes after this. It needs a layered
background Green's function, which nobody has published in a bound.

## What already carries over

- **The dense certifier.** `dense-ldos-v1` takes any dense N × N G, an incident
  field, a source coupling and a scalar χ, with one constraint per index. A
  per-component 3D set (one constraint per voxel and field component) is that
  format with N = 3 × voxels. Confidence 0.7 that it needs no certifier change.
- **The generic SDPA certifier** (`certify --sdpa`) checks any small SDP. That
  covers the full 3×3 voxel set at small sizes before the dense certifier learns
  it.
- **The completion IPM and GCD** read the same dense spec, so the per-component
  set runs on them unchanged too. Confidence 0.6.
- **The field-form approach.** 2D derives G from FDFD solves on the same grid
  the sparse certifier uses. 3D does the same on a Yee grid, so the dense and
  sparse routes keep one instance.

## Experiments, smallest first

Everything up to X5 runs on cloud CPU, at about $3.45/h for a c8a.16xlarge.
Nothing runs on the desktop. Sizes use λ/16 unless noted. A 0.25λ cube is 64
voxels (192 unknowns), 0.5λ is 512 (1,536), and 0.75λ is 1,728 (5,184).

| # | Question | Size | Falsifier | Confidence it passes |
|---|---|---|---|---:|
| X1 | Does a 3D Yee FDFD builder with PML give the right LDOS? | dipole alone, then beside a 0.25λ–0.5λ sphere | LDOS off the Mie series by more than the grid error, or G not reciprocal (G ≠ Gᵀ), or Asym G not PSD | 0.85 |
| X2 | How much do the full 3×3 voxel constraints tighten over per-component and traced sets? | 0.25λ and 0.5λ cubes, generic CPU SDP solver, every value certified | Tightening under 1%. Then the per-component set is the one to scale, and it needs no certifier change | 0.5 that 3×3 tightens by more than 1% |
| X3 | Does `dense-ldos` certify the per-component 3D set as is? | 0.5λ, cross-checked against `certify --sdpa` on the same y | The two certificates disagree by more than 1e-10, or the dense path rejects a y the SDPA path accepts | 0.7 |
| X4 | How do cost and certificate margin grow with size? | 0.25λ, 0.375λ, 0.5λ, 0.625λ, 0.75λ | Margin (shift over proof error) under 2 at 0.75λ. That would mean the 3D longitudinal block, which loss does not lift, breaks the f64 certificate before 1λ | 0.6 |
| X5 | Do we reproduce a published 3D bound? | 2008.08168 Fig. 2(b): a voxelized ball, χ = 10 + 0.01i, dipole at d = 0.1λ, global and 8-shell constraints, radiative objective | Our global and shell values are off theirs by more than the discretization error plus the figure-reading error | 0.6 |
| X6 | How far below the ceiling is a 3D inverse design? | the X2 and X4 sizes | none; this is the floor of the bracket | — |

Notes on each:

- **X1.** The voxel needs a definition, because Yee components sit at different
  points. Use the Yee cell with its three edge E components, and say so in every
  result. The lit review flags this as a modeling choice a reviewer will ask about.
- **X2.** This also answers an open question from the Miller–Monticone tutorial,
  which asks which minimal set of quadratic constraints gives the tightest bounds.
  It is a small publishable side result whichever way it goes.
- **X4.** Also measure the 3D chordal fill of the field form, with symbolic
  analysis only. `docs/sparse-certificate.md` predicts fill near n^{4/3} and
  names a measured exponent below 1.2 as the falsifier for "a 6 µm cube needs a
  non-direct proof". Also measure what symmetry buys. A z-dipole on the cube's
  axis has a group of order 8, so the Schur matrix splits into blocks.
- **X5.** The anchor is 2008.08168 Fig. 2(b). At R/λ = 0.5 it reads about 220 (global),
  83 (8 shells, radii listed in the caption) and about 15 (their density-optimized design).
  Their objective is radiative enhancement, which excludes absorption. That makes it a
  quadratic objective in P, so X5 adds it next to the total LDOS. Their dipole orientation
  and the reference point for d are unstated, so run both orientations. R/λ = 0.5 at λ/20
  is about 4,200 voxels, which is past CPU; X5 runs on the smallest R where the figure
  still reads cleanly. 1912.06699 has no dielectric Purcell bound and is dropped.
- **X4, symmetry.** Capek et al. (arXiv 2006.00829) report that splitting a bound by its
  point group can create a spurious duality gap, which they remove by combining
  solutions across irreps. The dual value from a block-split solve stays valid; a primal
  recovered from one block may not be.
- **X5, the per-voxel bound.** Our per-voxel bound must sit at or below the published value on a
  region inside theirs. If it sits above, the instance or the solver is wrong.

## Gate to the GPU run

The 1λ cube runs on one H100 once all of these hold:

1. X1 and X3 pass.
2. X4's fitted cost puts 1λ under 2 hours on one H100 with symmetry, which
   is roughly $10 at Runpod H100 prices.
3. X4's margin trend stays above 2 at 1λ.

If (2) fails, the per-component set runs through GCD on cloud CPU instead. If
(3) fails, the plan stops at 0.75λ and the precision work moves first: a smaller
ε and the double-double assembly. That is the same lever that unlocked 4λ low
loss in 2D.

## Blockers, ranked

1. **The 3D builder (X1).** Nothing downstream can start until it exists. It is
   new code with known answers to test against.
2. **Off-diagonal voxel constraints in the IPM and certifier.** Needed only if X2
   says 3×3 tightens by more than 1%. These changes stay on their own certifier
   branch, and merging is Ian's call.
3. **Low-loss conditioning in 3D.** The longitudinal part of Asym G gets no lift
   from loss, so the margin may fall faster than in 2D. X4 measures it before any
   GPU money is spent.
4. **Grid refinement.** λ/16 to λ/20 to λ/24 at 0.5λ on CPU. 2D showed 2.7% grid
   sensitivity, and a reviewer needs this measured in 3D.

## Cost

- **X1–X6 on cloud CPU:** about $10–15 in total. Most runs take minutes.
- **The 1λ GPU run:** priced from X4 before launch. It must fit the $61 left, and
  anything past the $300 cap needs Ian's approval first.
