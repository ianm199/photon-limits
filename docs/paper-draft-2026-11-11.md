# Certified photonic performance bounds at 10⁵ pixels on one GPU

First full draft, 2026-11-11. Written to the outline in `docs/paper-outline-2026-11-11.md`.
Every number comes from the proof bundles (`docs/bundle-table.md`), the explainer
(`site/2d-explainer.html`) or `docs/low-loss-designs-2026-11-11.md`. Marks in square brackets
are for us and come out before anyone else reads this: **[CHECK]** needs verifying against a
source, **[HOLD]** waits on someone outside, **[PENDING]** waits on a run.

Authors: [to fill]

## Abstract

Design software finds good photonic structures and cannot say how far they are from the best
possible. Performance bounds answer that, and their cost has kept them to small design
regions. We compute bounds for a two-dimensional emitter beside a square region of binary
pixels with a sparse interior-point solver on one GPU. It assigns a multiplier to every pixel
of a 78,961-pixel region (7 wavelengths on a side) in 67 minutes for $4.47, and its solve time
grows as the pixel count to the power 1.4 to 1.6. A cheaper method with a few hundred
multipliers reaches 160,000 pixels and lands within 1.4% of the full solve where both ran.
Every bound is accompanied by a proof that a separate program checks in bounded arithmetic.
The dual solution of the bound is also a good starting point for design: binary designs found
from it reach 56% to 88% of the bound at the low loss of the published benchmark from 2 to 7
wavelengths, and 52% at 10.

## 1. Introduction

Inverse design routinely produces photonic structures that outperform hand designs. It gives
no statement about what remains: a design that stalls may be near the limit of the physics or
far below it. A performance bound closes that question from above, with a number that no
structure in the design region can exceed.

For a region divided into pixels that each hold material or nothing, the tightest bounds in
current use come from a convex relaxation of the design problem [refs: Stanford, Princeton,
Yale groups, **CHECK** exact citations]. Each pixel contributes one constraint, and the bound is
the solution of a semidefinite program whose size grows with the pixel count. Published solves
that keep one multiplier per pixel stop near ten thousand unknowns **[CHECK: rests on about 35
literature searches; the largest we found is an operator of 8,400 rows]**. A cheaper variant
that combines the pixel constraints into a few hundred has been carried to a square of
6 wavelengths, 57,600 pixels [Chao et al., arXiv 2504.10469].

The field names this as its open problem. A 2026 tutorial puts the cost of standard solvers
at the problem size to the power 3.5 to 4 [Miller and Monticone, **CHECK wording**]. A 2025
paper asks: "When will such a method be viable on large two-dimensional 'square' design
regions" [Yale group, quote verified, **CHECK** citation details]. A third concern is trust: a
reported bound is the output of a numerical solver, and nothing in a paper shows that the
number is a valid bound [DTU 2024, **CHECK**].

Here we show that in two dimensions these bounds are cheap at the sizes the field asks about.
A sparse interior-point solver on one GPU keeps one multiplier per pixel up to 78,961 pixels,
with a measured growth of solve time far below the quoted rate (Section 4.1, 4.2). The
few-multiplier method reaches a 10-wavelength square of 160,000 pixels at two loss levels and
gives up about 1% (Section 4.3, 4.4). Each bound comes with a proof checked by a separate
program, and that check changed several numbers, one of them published (Section 4.6). The
bound's dual solution starts a design search that reaches most of the bound at low loss
(Section 4.5). Section 5 states what a larger region costs, and Section 7 states what we do
not claim.

### Relation to published work

Table 1 places this work beside the five groups that have published bounds computed from this
relaxation. The comparison is uneven, because the groups solve different devices with
different formulations, and a pixel count is a rough yardstick. **[CHECK every row against the
papers. Read in full so far: Yale (journal version), Berkeley, and the first arXiv version of
the Princeton paper. The DTU row rests on summaries.]**

| Group | Problem | Largest case | Method | Time and hardware | Check on the number |
|---|---|---|---|---|---|
| Stanford 2022 (Angeris, Diamandis, Vučković, Boyd) | 2D mode converter | 400 design pixels on a 60 × 96 grid | Full relaxation, first-order solver | Not reported | None described |
| DTU 2024 (Dalklint, Christiansen, Sigmund) | 2D mode converter, resonating plate | 1,849 design variables | Full relaxation, commercial interior point | Longer than the design run | None; the authors say the numerics prevent a guarantee |
| Yale 2025 (Gertler, Kuang, Christie, Li, Miller) | 2D metalens, multilayer film | Lens about 100 λ by 0.06 λ; operator of 8,400 rows | Sparse form with clique decomposition, interior point | A little over 10,000 s | None described |
| Princeton 2025 (Chao, Amaolo, Molesky, Rodriguez) | 2D emitter beside a square, Im χ = 10⁻⁴ | 6 λ square, 57,600 pixels | About ten combined constraints | About an hour at 4 λ | None described |
| Berkeley 2026 (Morrison and co-authors) | Four silicon photonic devices on a 2D slice | 8.7 to 21 million free variables of the lifted matrix | Per-pixel relaxation, chordal interior point | 0.65 to 3.3 CPU-hours | None; the solution seeds a design and no value is reported as a bound |
| This work | 2D emitter beside a square, two loss levels | 10 λ square, 160,000 pixels; one multiplier per pixel at 78,961 | Three solvers on one GPU | 35 to 67 minutes, $2 to $6 | Proof in bounded 64-bit arithmetic, second checker on headline values |

Two comparisons are like for like. Against the Princeton method on the Princeton problem we
reach 2.8 times the pixels. Against the methods that keep one multiplier per pixel we reach
roughly ten times the size, on a square region. The square is the hard shape for sparse
methods: the Yale decomposition relies on one long dimension, and that paper leaves large
square regions open.

The relaxation, the few-constraint method and the sparse decomposition all come from these
groups. Rigorous error bounds for semidefinite programs come from numerical analysis
**[CHECK: cite the verified-SDP literature, e.g. the VSDP line of work]**. One 2026 paper on a
9-voxel problem (Lee) applies an eigenvalue correction so that its dual values are upper
bounds; that is the idea of our correction step at small size **[CHECK: known to us from a
summary only; it limits any claim of being first]**. Our contribution is the combination:
bounds a reader can re-prove, at these sizes, with a known price.

Published work is ahead of ours in three respects that the reader should know. It covers many
devices (lenses, films, mode converters, filters, demultiplexers), where we have one emitter
problem. The Berkeley devices are specified across several wavelengths, and ours are
single-frequency. And all five papers are peer-reviewed.

## 2. The problem

A point emitter radiates beside a square design region of side L. Each pixel of the region
holds a material of susceptibility χ = 5 + i Im χ or vacuum. The figure of merit is the
enhancement η of the emitted power over its vacuum value, the local density of states at the
emitter. The fields are two-dimensional with the electric field out of the plane. The grid has
40 cells per wavelength, so the region has (40L)² pixels, and the emitter sits 7.5 cells
(0.1875 λ) from the region's edge. This follows the benchmark of Chao et al. and matches their
public code **[HOLD: the paper states 0.2 λ without a reference point; ask the authors]**. We
use two loss levels: Im χ = 10⁻² and the benchmark's 10⁻⁴.

Two instance families appear. In the *offset* family the pixel count per side is even and the
emitter sits half a cell off the square's centre line, as the public code builds it. In the
*axis* family the count is odd, the emitter is on the centre line, and the mirror symmetry
halves the solve. Values from the two families differ and are never compared with each other.
**[Decide: one family as the standard before submission.]**

The design problem maximizes η over the 2ᴺ binary fillings. The relaxation replaces the
filling by the polarization field it would induce and keeps, for every pixel, the one
quadratic identity that field must satisfy. A multiplier on each identity gives a dual
problem. For any multipliers for which one Hermitian matrix is positive semidefinite, the dual
value is an upper bound on η for every filling.

## 3. Bounds with proofs

Finding good multipliers is the expensive part and is done in floating point on a GPU.
Checking a given set of multipliers is one matrix test. We keep the two apart. The solvers
propose multipliers and are not trusted. A separate program, the certifier, reads the problem
file and the multipliers and proves positive semidefiniteness in 64-bit arithmetic with every
rounding error bounded. It has three outcomes: it certifies the multipliers as given; it
raises one multiplier slightly, proves the result at the new point and reports that looser
bound; or it refuses, and then no number exists. A second checker, written independently in
another language, repeats the proof for the headline values. Each reported bound is stored as
a bundle that re-runs the check with one command.

The proof covers the problem file. A script ties each file to an independent field solve, and
every bundled file passes. Of 41 bundles, 18 record both checkers.

Three solvers produce multipliers. Two interior-point methods keep one multiplier per pixel
and give the tightest bound the relaxation allows: a dense one, used to 4 wavelengths, and a
sparse one that exploits the sparsity of the grid operator through matrix completion
(Section 8.4), used to 7 wavelengths. The third is the few-multiplier method of the
Princeton group ("fast GCD"), rebuilt to run on a GPU.

## 4. Results

### 4.1 One multiplier per pixel from 0.5 to 7 wavelengths

*Figure 2 (explainer chart c3).* On the axis family at Im χ = 10⁻² the sparse solver certifies
the tight bound at every size:

| Side | Pixels | Tight bound | Best design | Design / bound |
|---|---:|---:|---:|---:|
| 0.5 λ | 441 | 1.6830 | | |
| 1 λ | 1,681 | 4.2121 | | |
| 2 λ | 6,561 | 12.899 | | |
| 3 λ | 14,641 | 20.760 | 13.481 | 65% |
| 4 λ | 25,921 | 27.748 | 21.411 | 77% |
| 5 λ | 40,401 | 33.264 | 23.324 | 70% |
| 6 λ | 58,081 | 38.429 | 28.287 | 74% |
| 7 λ | 78,961 | 43.083 | 29.165 | 68% |

Each value has one checker. A 7 λ solve with a larger safety margin gives 43.623 and passes
both. The bound rises by 4 to 6 per wavelength above 4 λ.

At 10 λ (160,801 pixels) the tight multipliers did not certify by themselves; the instance
was asymmetric by a few parts per million and the solver had assumed symmetry. A blend of 96%
tight and 4% fast-GCD multipliers certifies 55.550. **[Either rerun on an exactly symmetric
instance, about $25, or report 7 λ as the largest tight solve.]**

### 4.2 Cost

*Figure 3 (explainer chart c5), the central figure.* From 6,561 to 58,081 pixels the tight
solve time grows as the pixel count to the power 1.4. The 7 λ and 10 λ runs sit above that
line, at about 1.6.

| Bound | Hardware | Time | Rental cost |
|---|---|---:|---:|
| Tight, 4 λ | one H100 | 11 min | under $1 |
| Tight, 7 λ | one H100, 72 GB | 67 min | $4.47 |
| Tight, 10 λ (blended) | one H200 | 4.6 h | about $24 |
| Fast GCD, 10 λ | one H100, 81 GB | 35 min | $2.30 to $5.16 |
| Fast GCD, 10 λ, Im χ = 10⁻⁴ | one H100 | 40 min | about $2.70 |
| Proof check, 10 λ | CPU, 16 threads | 8 to 13 min | cents |

**[The fit rests on four solves from one session; the 4, 7 and 10 λ points come from earlier
code versions and two GPU types. One clean pass at one version makes this figure citable.]**

### 4.3 What the cheap method gives up

Where both methods certified the same instance, the few-multiplier bound lies within 1.4% of
the tight one:

| Instance | Tight | Fast GCD | Gap |
|---|---:|---:|---:|
| 4 λ, Im χ = 10⁻², offset | 27.602 | 27.608 | +0.02% |
| 7 λ, Im χ = 10⁻², axis | 43.083 | 43.425 | +0.79% |
| 10 λ, Im χ = 10⁻², axis | 55.550 | 56.296 | +1.34% |
| 3 λ, Im χ = 10⁻⁴, offset | 687.16 | 696.74 | +1.39% |

The gap grows with size. **[Four pairs is thin; a paper wants the pair at every size from 2 to
7 λ at both loss levels with one setting.]**

### 4.4 The benchmark's loss level, to 10 wavelengths

*Figure 4 (explainer chart c2).* At Im χ = 10⁻⁴ on the offset family:

| Side | Pixels | Tight | Fast GCD | Best binary design | Design / bound |
|---|---:|---:|---:|---:|---:|
| 0.5 λ | 400 | 1.6531 | | | |
| 1 λ | 1,600 | 4.5733 | | 3.8333 | 84% |
| 2 λ | 6,400 | 205.12 | | 114.65 | 56% |
| 3 λ | 14,400 | 687.16 | 695.68 | 606.78 | 88% |
| 4 λ | 25,600 | | 1,167.9 | 995.08 | 85% |
| 5 λ | 40,000 | | 1,610.4 | 1,225.7 | 76% |
| 6 λ | 57,600 | | 2,019.8 | 1,407.1 | 70% |
| 7 λ | 78,400 | | 2,395.2 | 1,582.7 | 66% |
| 10 λ | 160,000 | | 3,376.7 | 1,768.2 | 52% |

The values to 2 λ have two checkers and the rest one. From 2 to 6 λ our bounds sit 6% to 13%
below our readings of the published curve, as expected when more multipliers are used; at 1 λ
the published point reads below ours **[HOLD: authors]**. The 10 λ value required regrading
the absorbing boundary (Section 4.6).

### 4.5 The bound as a starting point for design

*Figure 5: two design images (3 λ and 7 λ).* A bound is most useful when a design comes close
to it. With a standard density method (filter, projection, polish) our best binary designs at
Im χ = 10⁻⁴ reached 12% and 11% of the bound at 2 and 3 λ, because the last rounding step
moves a narrow resonance (about 0.05% wide in frequency) off the target frequency.

The search that works has four steps. (i) Start from the density implied by the bound's dual
solution [Chao et al.; Molesky et al., arXiv 2504.14083 **CHECK**]. (ii) Optimize the grey
density for several thousand iterations with no filter. (iii) Fix the most decided pixels to
0 or 1 a few at a time, re-optimizing the free ones after each batch. (iv) Improve the binary
design by single-pixel and two-pixel changes, each scored exactly from a stored inverse by the
Woodbury identity, until none helps.

Three observations. The start matters: the same search from a uniform or random start reaches
26% to 47% of the bound, against 50% to 88% from the dual solution, at every size from 2 to
7 λ. Step (iii) often leaves the design detuned, with η between 2 and 20, and step (iv)
recovers it within a few dozen changes. And the designs put their material along the rim of
the region, 4% to 41% of the pixels, and store the field in the empty interior.

The 2 λ design was improved further, from 101.7 to 114.65, by releasing a few hundred pixels
to grey, re-optimizing and re-fixing them. At 3 λ the design reaches 88% of the tight bound, so
there the relaxation is tight to within 12%. The designs contain one-pixel features and are
exact for the λ/40 grid only: with every pixel split 3×3 on a λ/120 grid, the 2 λ and 3 λ
designs keep 92% and 80% of η at a resonance 0.55% higher in frequency.

The whole search for 2 to 7 λ ran on one 64-core CPU machine in 3.5 hours for $12, and the
10 λ design on a 16-core machine in 3.6 hours for $3. The fixing schedule cannot be cut short:
stopping it with 6% of the pixels still free cost 8% of η at 3 λ and 17% at 10 λ.
**[CHECK the two comparison papers in full before citing: Chao et al. report grey designs
within about a factor of two; Shaker et al., arXiv 2511.16643, report a nearly binary design
2.9 times below the bound at 3 λ.]**

### 4.6 What the proof step changed

- A published bound of 0.981 for a small mode converter converges to 0.979 when the paper's
  own program is run to convergence **[HOLD: the authors should see this first]**.
- An open GPU solver reported success on that problem with multipliers that certify only
  83.85, where the answer is below 1.
- At 10 λ and Im χ = 10⁻⁴ the certifier refused every set of multipliers. The discrete
  absorbing boundary added energy in six directions. Regrading it fixed the instance.
- The tight 10 λ multipliers were refused twice before the asymmetry of Section 4.1 was found.

### 4.7 Grid sensitivity

Refining the grid from λ/40 to λ/120 at fixed physical geometry, with tight solves on both
grids (axis family, Im χ = 10⁻²), moves the bound by −0.38% at 0.5 λ, −1.83% at 1 λ and −0.56%
at 2 λ (59,049 pixels on the fine grid). At 0.5 λ a bound carried to λ/360 lies 0.015% above
the λ/120 value. The geometry itself matters more: at 1 λ and low loss, moving the emitter
one cell changes the bound from 4.57 to 5.38 or 3.97. **[Untested above 2 λ, and at low loss
above 1 λ.]**

## 5. Going larger

The fitted costs make a larger region a planning exercise. For a 15 λ square (360,000 pixels)
at Im χ = 10⁻⁴ with existing code we predict: the few-multiplier bound in 2 to 2.5 hours on one
141 GB GPU, the proof in 0.5 to 2.5 hours on a 64 GB CPU machine, and the design search in
about 7 hours on a 16-core CPU machine, about $30 in rental. We predict a bound near 5,000 and
a design at 45% to 60% of it. We have not run this. The 10 λ design was predicted the same way before it was run: we
predicted 50% to 60% of the bound and about 5 hours, and found 52% in 3.5 hours. The tight bound is projected to reach
about 14 λ on one 180 GB GPU for $110 to $175; its limit is one GPU's memory.

## 6. Discussion

**What made the size affordable.** Three things, none of them new by itself. The sparse form
of the relaxation keeps the grid operator's sparsity, so the linear algebra of an
interior-point step grows far more slowly than a dense method's. The one dense block that
remains, a Schur complement of side 2N + 1, fits on an 80 GB GPU at 7 λ and is streamed from
host memory at 10 λ. And separating the proof from the solve lets
the solver stop early and run in fast arithmetic, because nothing it reports is trusted.

**What the proof step is for.** In our own work the certifier refused multipliers at 10 λ
for two separate causes, a boundary that was not passive and an instance that was not
symmetric (Section 4.6). In each case the solver had converged and reported a value. A bound is a claim
about every possible design, and a converged solver is weak evidence for it.

**Bounds and designs together.** At Im χ = 10⁻² designs reach 82% to 93% of the bound on the
offset family, and at Im χ = 10⁻⁴ they now reach 56% to 88%. A gap between a bound and a design
has two possible causes, and for most of this project we could not tell them apart at low
loss. The design search of Section 4.5 settled it at 3 λ and 4 λ: the bound was close and the
search had been weak. At 2 λ the question is still open. The designs there lose about three
quarters of their energy to radiation, where the 3 λ design loses three quarters to
absorption.

**Why the dual solution helps design.** The dual solution carries a field and a polarization
that are optimal for the relaxed problem. Where the relaxation is nearly tight they are
nearly those of the best design. Reading a density off them places the search in a different
family of structures: the seeded designs fill 4% to 41% of the pixels, in a reflecting rim
around a mostly empty interior, and the unseeded ones fill 42% to 52%.

## 7. Limits

- Past 7 λ no bound here has a second independent checker, and at Im χ = 10⁻⁴ none past 2 λ.
- At Im χ = 10⁻⁴ the tight solver is certified to 3 λ (4 λ on the axis family). Larger low-loss
  values use the few-multiplier method.
- The growth rate is fitted to a handful of runs on one problem and is not a general law.
- Every bound is for a discrete instance on a fixed grid. None is a continuum statement. One
  cell of emitter distance moves the 1 λ low-loss bound by about 15%.
- The low-loss table mixes two gradings of the absorbing layer (Section 8.1).
- The designs are not fabrication-ready.
- Three-dimensional regions at this scale are out of reach of these solvers. Our 3D results
  stop at about a cubic wavelength.

## 8. Methods

Sources for every statement in this section are listed by file in
`docs/paper-methods-sources-2026-11-11.md`.

### 8.1 Discrete model

Units are c = 1 and wavelength 1, so ω = 2π, and the grid spacing is h = 1/40. The field obeys
−∇²E − ω²(1 + χρ)E = iωJ with ρ ∈ {0, 1} on the design pixels. The vacuum operator
M = −∇²ₕ − ω² is the five-point stencil with a stretched-coordinate absorbing layer of 20 cells
behind 20 cells of vacuum margin. The layer's stretch is s = 1 + iσ_max d³/ω with
σ_max = −4 ln R / (2 · 20h). The builder uses R = 10⁻⁸ (ln R = −18.4). The source is one grid
node, 8 cells from the centre of the nearest pixel. The enhancement is the ratio of the power the source emits with and without the structure,
η = Re E(r_s) / Re E₀(r_s) for a unit current.

At Im χ = 10⁻⁴ and 10 λ the R = 10⁻⁸ operator is not passive: its discrete exterior has six
directions whose gain exceeds the material loss Im χ/|χ|² = 4·10⁻⁶. The certifier refused every
dual on it. Grading the layer to ln R = −30, the value in the Princeton group's public code,
removes all six. The regrade changes the vacuum emission by 4·10⁻⁷ and the low-loss bounds at
3 to 7 λ by between −0.18% and +0.06%. In this draft the fast-GCD values at Im χ = 10⁻⁴ use
ln R = −30 and every other value uses R = 10⁻⁸. **[Unify before submission, or state it in the
table.]** The binary designs of Section 4.5 were optimized on the R = 10⁻⁸ operator and
re-scored on the ln R = −30 operator; they change by at most 0.05%.

### 8.2 Relaxation and dual

With P the polarization on the N design pixels, G₀ = ω²M⁻¹ restricted to the design and E_i
the incident field, every binary design satisfies, for each pixel j,
conj(P_j)(P_j/χ − (G₀P)_j − E_i,j) = 0. The real and imaginary parts give 2N real quadratic
equalities, and a normalization row brings the count to m = 2N + 1. Dropping the rank
condition of the lifted problem gives a semidefinite program. Its dual minimizes κ y_ν subject
to F(y) = Σ y_i F_i − F₀ being positive semidefinite, where y_ν multiplies the normalization
row, and the bound is η ≤ 1 + scale · κ y_ν.

We use the dual in two forms with the same 2N + 1 multipliers. In the dense form F(y) is an
(N+1)-square Hermitian matrix built from G₀. In the field form the unknowns are the field on
every grid node, the polarization and a scalar, tied by the sparse equality Lz = 0 with
L = [M, −ω²Π, 0]; every term of F(y) is local, and F(y) must be positive definite on the null
space of L. The solvers add a small shift ε to F₀, which costs about ε tr X* in the bound and
keeps the iterates away from the boundary.

### 8.3 Dense interior point

A primal-dual interior-point method with the HKM direction and a Mehrotra corrector
**[CHECK refs]**, with the centering and step rule of SDPT3 **[CHECK ref]**. Each pixel
constraint touches one row and column, so the Schur matrix needs about a dozen n³ products per
iteration. Everything runs on one GPU. The largest case is 4 λ at Im χ = 10⁻² on a 141 GB GPU:
95 iterations, 83 s each. Memory is about 13 dense n × n complex matrices, which ends this
method at 4 λ.

### 8.4 Sparse interior point

The same interior-point method with the primal matrix stored only on a chordal extension of
the field form's sparsity pattern, completed by the maximum-determinant completion
(Fukuda, Kojima, Murota and Nakata 2001; Nakata et al. 2003 **[CHECK both]**; used for
photonic bounds by Gertler et al., arXiv 2303.17691 **[CHECK]**). The exterior is eliminated
exactly, leaving a 13-point pattern plus one dense block on the boundary ring. At 10 λ the
symbolic analysis gives 5,383 supernodes per symmetry block and a largest clique of 1,793.

The Schur complement is dense with m = 2N + 1 rows, or one row per mirror orbit when the
instance is symmetric (79,243 rows at 7 λ, 161,203 at 10 λ). At 7 λ it is factored in place
on the GPU (49.5 GB). At 10 λ it is 208 GB dense; its lower triangle is held as 105 GB of
pinned host memory and factored left-looking in super-panels on the GPU. That out-of-core
factorization reproduces the in-core 7 λ iterates to 8·10⁻¹¹.

Stopping: gap and dual infeasibility below 10⁻⁹ and primal infeasibility below 10⁻⁵, or a
guard on rising primal infeasibility. The best dual-feasible iterate is saved, and any
dual-feasible iterate can be certified. Runs: 4 λ, 54 iterations, 699 s on an 80 GB H100;
7 λ, 58 iterations, 4,032 s, 72.3 GB on the same GPU type; 10 λ, 65 iterations, about
16,000 s on a 141 GB H200 with 162 GB of host memory. The 10 λ run stopped when the Schur
matrix lost definiteness at a gap of 1.1·10⁻⁶.

### 8.5 Few-constraint method (fast GCD)

Generalized constraint descent as in the Princeton group's public code (dolphindes, commit
759ef85; arXiv 2504.10469). It optimizes k constraints that are linear combinations of the
pixel constraints and adds constraints as it goes. Our version differs in six ways: the dual
matrix is assembled from a fixed sparse map plus one dense product on the perimeter block; it
reports the true dual value; a cubic line search cuts the factorizations per iteration from
about 178 to 70–80; Newton steps are used throughout; constraints are added 17 at a time (the
largest violation, the lowest eigenvector, and 15 low-order cosine modulations of the
violation); and the factorizations run on the GPU. It can run on the certifier's own operator,
which is how the low-loss values were obtained. The 10 λ value at Im χ = 10⁻² used 410
constraints, 25 iterations, 2,076 s and 80.8 GB. Memory is about 1.1 to 1.2 kB per pixel per
constraint. Its multipliers are converted to the 2N + 1 form with a relative margin of 10⁻⁶,
or 10⁻⁴ at low loss, on y_ν; a margin of 10⁻⁴ costs 10⁻⁴ of the bound.

### 8.6 Certifier

The certifier (Rust) reads the problem file and y, and outputs a bound only after proving the
matrix condition. In the field form it builds the saddle matrix
K = [[F + β(EᴴL + LᴴE), Lᴴ], [L, 0]], which has the inertia of [[F, Lᴴ], [L, 0]]; if K has at
least n positive eigenvalues then F is positive definite on the null space of L. It
equilibrates K by powers of two, factors fl(K − σI) by an unpivoted LDLᴴ in double-double
arithmetic, counts negative pivots, bounds the factorization residual entrywise, and applies
Weyl's inequality: a residual bound below σ proves the count for K itself. Shifts
σ = scale · 2^(−20−2j) are tried for j = 0…16 and then bisected. Double-double is needed because
element growth reaches 1.5·10⁸ at 10 λ; with it the proof error at 10 λ is 6.6·10⁻¹³. The
objective is evaluated in exact rationals and rounded up.

If no proof exists at y, the certifier raises y_ν by t = 2⁻³⁰ max(|y_ν|, 1/κ) · 16ⁱ, bisects t,
and proves each candidate directly. Nothing is extrapolated from a failed attempt. The three
outcomes are: certified at y; certified at the raised y′ with the looser bound reported; or
refused. At 7 λ the proof takes 27 s on a desktop (saddle size 345,380). At 10 λ it takes
1 to 3 minutes without a correction and about 11 minutes with one, in 10 GB.

A second checker (Python) was written from the certificate's mathematics without reading the
certifier's source. It shares the input files and the inertia argument and no code. It
assembles entries as exact fractions, eliminates in a nested-dissection order with delayed
pivots, and never corrects y. It agrees with the certifier digit for digit wherever both run,
and it refuses when its own residual bound exceeds the shift, which happens for every low-loss
few-constraint dual and for the sharpest 7 λ and 10 λ values.

### 8.7 Proof bundles

Each reported bound is a bundle: a manifest with the claim, the SHA-256 of every input, the
expected status, bound and correction flag, and a script that re-hashes the inputs, re-runs
each check and compares. There are 41 bundles; 18 record both checkers. A separate script
rebuilds the operator from each problem file with its own code and checks the incident field,
the vacuum emission, the enhancement of a binary design against a direct solve, and the
constraints at that design's lifted point. Four planted errors fail it, and every bundled
problem file passes.

### 8.8 Design search

Grey stage: L-BFGS-B on −log η over ρ ∈ [0, 1]ᴺ from the density
ρ_j = clip(Re(conj(χE_j)P_j)/|χE_j|², 0, 1) read off the dual solution, 2,500 to 8,000
iterations, each one sparse factorization and two solves. Fixing: the fraction of free pixels
kept per stage is 0.75 to 0.97, with up to 100 iterations on the free pixels per stage. Exact
changes: with G the inverse of the design's operator restricted to the design pixels, the
response after changing a set S of pixels is x_s′ = x_s + λ_Sᵀ D (I − G_SS D)⁻¹ x_S, so all
single changes cost O(1) each and all pairs are enumerated; an accepted change updates G, x
and λ by the same formula, and G is rebuilt from a fresh factorization every 300 to 600
changes. Above 4 λ, G is kept for the 14,000 to 22,000 pixels of largest first-order
sensitivity. Every reported design is scored by a fresh solve, and the 2 λ and 3 λ designs
also by the dense form of Section 8.2.

### 8.9 Hardware and prices

GPU runs used rented single GPUs: H100 80 GB at $3.99 per hour, H200 141 GB at $5.29 per hour,
and an AWS H100 at $6.88 to $8.94 per hour. Design searches used a 64-core AWS CPU machine at
$3.45 per hour. Costs in Section 4.2 are solve time at the hourly price on the day of the
run; setup and certificates are extra.

## Figures

1. **The problem.** Emitter beside the square design region, with the grid and distances.
   (Explainer diagram.)
2. **Tight bounds from 0.5 to 10 λ**, with the best designs. Axis family, Im χ = 10⁻².
   (Explainer chart c3.)
3. **Solve time against pixel count**, logarithmic axes, fitted slope 1.4, with the slope 3.5
   quoted for standard solvers drawn for comparison. (Chart c5.) Central figure.
4. **Low loss: bounds to 10 λ, published readings, and binary designs.** Logarithmic axis.
   (Chart c2.)
5. **Two designs**, 3 λ and 7 λ, with their share of the bound.
6. **Solvers and proof step**: which program proposes and which proves. (Explainer diagram.)
7. **Grid refinement**: change in the bound from λ/40 to λ/120 and λ/360. (Chart c4.)
8. **Size of the largest case in each published work.** (Explainer bar chart.) Possibly
   supplement.

## Before submission

1. Verify every citation and quotation marked CHECK.
2. Send the three messages marked HOLD and wait for answers.
3. One clean timing pass at one code version (Figure 3).
4. Choose one instance family, or explain the two in one paragraph and one table.
5. Decide the 10 λ tight question (rerun or drop).
6. Have a physicist who works on bounds read it. No one outside this project has.
