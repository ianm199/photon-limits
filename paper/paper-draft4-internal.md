---
title: "Toward scalable computed bounds for 2D photonic design"
author: "[authors to fill]"
date: "Working draft, 2026-11-22 (fourth pass, after three internal review rounds)"
---

> **Draft status (comes out before anyone else reads this).** Every claim is a row of
> `paper/claims.md`, and every plotted number comes from `paper/data/`. Two items are marked
> **[HOLD]** because they concern another group's published numbers and those authors have
> not seen them. A comparison with a published mode-converter bound, and a test of a
> third-party GPU solver on that same problem, are left out of this draft for the same
> reason. No physicist outside this project has read the draft. Open decisions are in
> `paper/STATUS.md`. The three internal review rounds, the number audits and the responses
> are `paper/review-*.md` and `paper/audit-*.md`.

## Abstract

A computed bound tells a designer how well any photonic structure in a given region can
perform. A 2026 tutorial names cost as the first of three obstacles to routine use of such
bounds. The largest published bound of this kind that we found, with a constraint for every
pixel, is for a thin lens whose operator has 8,400 rows, and its authors ask how such
methods will fare on large square regions. We report progress on that question in two
dimensions, on a published benchmark: a line source beside a square of binary pixels on a
λ/40 grid, at one frequency. On a mirror-symmetric variant of the benchmark at the higher
loss Im χ = 10⁻², a sparse interior-point solver on one GPU computes a certified per-pixel
bound for a 78,961-pixel square in 67 minutes, \$4.47 of GPU time at the rental price. A fit
to its run times from 2 to 6 wavelengths gives growth as the pixel count to the power 1.4.
The growth steepens above that, and the method's cost is cubic in the limit. At the
benchmark's own loss of 10⁻⁴ the per-pixel bound is certified to 3 wavelengths, 14,400
pixels. A few-constraint method on the same GPU reaches 160,000 pixels at both losses, 2.8
times the pixels of the largest case the benchmark's authors report. In four comparisons on
the same instance, the certified values of the two methods differ by −0.03% to +1.4%. Each
reported bound is proven for the problem file it was computed from, with rounding errors
bounded, by a program separate from the solver; a floating-point check ties most problem
files to the discrete model. We give the measured cost of the runs from 2 to 10 wavelengths,
the projected cost of the next sizes on the same code, and a model of where the growth
steepens. At Im χ = 10⁻⁴ a design search seeded from the bound's solution finds binary
designs on the λ/40 grid that score 53% to 88% of the best certified bound we have, from 2
to 10 wavelengths; at 3 wavelengths a binary design reaches 88% of the per-pixel bound.
Scale is not solved by this work. Three dimensions, larger regions, per-pixel bounds at low
loss, the continuum limit and other devices remain open, and we say where each stops.

## 1. The problem the field has named

Design software now shapes photonic structures with very large numbers of free parameters.
It finds good structures and gives no statement about what it missed. A design that stalls
may sit near the limit of the physics or far below it. A performance bound answers that
question from above: it is a number that no structure in the design region can exceed. Miller
and Monticone open their 2026 tutorial on the subject with the case for it [1]:

> "…we argue that, to fully harness the vast opportunities offered by such high-dimensional
> design spaces, it is critical to establish, a priori, the fundamental bounds and limits on
> what is achievable."

For a region divided into pixels that each hold material or nothing, the strongest bounds in
common use come from a semidefinite relaxation of the design problem that keeps a local
constraint for every pixel [2, 3, 6, 27]. The tutorial describes where this could lead: a
designer specifies the region, the materials and the objective, "with the software
automatically producing an unsurpassable limit". It then says what stands in the way [1]:

> "Three open challenges stand between this vision and routine practice. First, scale: SDP
> relaxations remain expensive, and the sparsity exploited in Ref. [296] is one step among
> many needed to reach industrial-scale design problems. Second, tightness: […] Third,
> scope: […]"

Reference [296] of the tutorial is the sparse method of Gertler et al. [6]. Solver cost
grows steeply with problem size. For N degrees of freedom, "the computational runtime of
standard SDP solver scales as N^3.5^ or N^4^, which inhibits application at large scale" [1].

This paper is about the first challenge, in two dimensions, on one benchmark. We ask three
questions. How large a square region can a bound of this kind reach today, and at what
price? Can the reported number be trusted when the solver runs fast, in floating point, on
rented hardware? And are bounds at these sizes close to real designs, which is the tutorial's
second challenge? Section 2 reads the published record for where each group stopped. Section
3 states the benchmark and what we changed. Sections 4 to 6 give the results, the costs and
the designs. Section 7 lists what remains open.

## 2. Where published work stops, and why

Table 1 lists the works we found that solve this relaxation on a pixel grid, with the
largest case each reports and any limit its authors state. The works solve different devices
with different formulations, and their sizes are in different units, so the sizes are a
rough yardstick.

**Table 1.** Published solves of the per-pixel relaxation and its relatives. The last column
gives a limit only where the authors state one.

| Work | Problem | Largest case | Method | Limit the authors state |
|--------------|------------------|------------------|--------------------|--------------------|
| Angeris et al. [7] (Stanford) | 2D mode converter | 400 design pixels | Semidefinite relaxation of an efficiency metric, first-order solver | None stated |
| Dalklint et al. [8] (DTU) | 2D mode converter; elastic plate | 1,849 design variables | Full relaxation, commercial interior point | "limited to small problem sizes"; memory |
| Gertler et al. [6] (Yale) | 2D metalens; multilayer film | Lens near 100 λ long and thin, an operator of 8,400 rows | Sparse form with clique decomposition | Large square regions and 3D are posed as open |
| Chao et al. [9] (Princeton) | 2D line source beside a square, Im χ = 10⁻⁴ | 6 λ square, 57,600 pixels | Up to 10 combined constraints in the runs of their size study | None stated |
| Morrison et al. [10] | 2D slices of four silicon photonic devices | 8.7 to 21 million variables of the lifted matrix; 0.65 to 3.3 CPU-hours on a workstation | Per-pixel relaxation with a trace penalty, commercial interior point with chordal decomposition; the solution seeds a design and no value is reported as a bound | Three-dimensional material variation is "an open scalability challenge" |

Table 1 leaves out two kinds of earlier bound. Angeris et al. [2, 30] keep one multiplier
per pixel and solve a weaker, diagonal dual, which reaches 63,001 variables. Bounds from
conservation laws over the whole region or a few subregions [4, 5] cost far less and are
looser. Kuang and Miller [3] introduced the local conservation laws from which the per-pixel
relaxation descends.

The record shows four things.

**Dense interior-point methods are limited by memory and by time that grows steeply.**
Dalklint et al. state it plainly: "Using the proposed solution method, we are limited to
small problem sizes and certain optimization problems." At 1,849 design variables, solving
for the bound takes longer than the design optimization itself. Their plate problem is kept
to a 30 × 30 mesh "due to the extensive memory requirements of the bound problem" [8].
Kuang's thesis gives the scaling: the "bound scales as O(N^4^) with N being the number of
grid points" [11].

**Sparse formulations reach much larger problems.** Gertler et al. recast the relaxation so
that every constraint is local and solve a lens near 100 wavelengths long in under three
hours. They pose the other case as an open question [6]: "When will such a method be viable
on large two-dimensional 'square' design regions, or on three-dimensional design regions?"
They give two reasons for caution, that "the solution rank is not bounded by a small
constant" and the N^3.5^ to N^4^ cost of standard solvers. Morrison et al. solve the
per-pixel relaxation on two-dimensional slices of four devices with a chordal interior
point, at 8.7 to 21 million variables on one workstation [10]. That is the closest prior
work to our sparse solver. They use the solution to start a design optimization and do not
report or check its value as a bound.

**Few-constraint methods reach large squares by giving up some tightness.** Chao et al.
replace the per-pixel constraints by a handful of optimized combinations, a method they call
generalized constraint descent, and reach a 6-wavelength square of 57,600 pixels [9].
Section 4.4 measures what a small constraint count costs on this benchmark.

**We found no proof, with rounding errors bounded, of a reported bound.** A bound is a claim about every possible design,
and the number in a paper is the output of a floating-point solver. Dalklint et al. write
that "we cannot guarantee the tightness of the computational bounds presented herein due to
the numerics involved" [8]. Their concern is tightness; the same numerics also decide
whether a printed number is a valid bound at all. We found no paper in this literature that
proves its reported value with the rounding errors bounded. The closest is Lee [12]. Lee
applies a largest-eigenvalue correction to a nine-voxel problem and calls the results
certified upper bounds. The paper does not state the arithmetic used. Verified bounds for
semidefinite programs are established in numerical analysis [13, 29]; we have not found
them applied to photonic bounds. We also found no photonic bound paper that reports solving
on a GPU, although GPU solvers for semidefinite programs exist [31]. These statements rest on our literature search and may have missed work.

## 3. What we changed

### 3.1 The benchmark

We use the problem of Chao et al. [9], which follows earlier bounds on the same quantity
[32]; Figure 1 draws it. A line source, which is a point in the two-dimensional plane,
radiates beside a square design region of side L. Each pixel of the region holds either a
material of susceptibility χ = 5 + i Im χ or vacuum. The figure of merit is the enhancement
η: the power the source emits divided by its vacuum value. For this out-of-plane line
current the emitted power is proportional to the local density of states at the source. The
grid has 40 cells per wavelength. A region of nominal side L has 40L pixels per side in the
offset family below and 40L + 1 in the axis family. The source is 0.2 λ from the centre
of the nearest pixel and 0.1875 λ from the edge of the region. The benchmark's public code
builds it this way. Chao et al. state a separation of 0.2 λ from the design region **[HOLD:
confirm the reference point with the authors]**. We use two loss levels: Im χ = 10⁻², and
the benchmark's Im χ = 10⁻⁴.

![The benchmark, to scale at L = 3 λ. The pattern inside the square is our best binary design at that size (Section 6).](fig/geometry.pdf){width=50%}

Two families of instance appear, and values from the two are never compared with each
other.

- In the *offset* family the pixel count per side is even and the source sits half a cell
  off the square's centre line. This is the benchmark as its public code builds it, and all
  comparisons with the published benchmark use it.
- In the *axis* family the count is odd and the source is on the centre line, so the
  problem has a mirror symmetry. This is a variant of the benchmark and not the benchmark
  itself. We use it for the size ladder of Section 4.1 because the symmetry makes large
  solves much cheaper: it halves the rows of the dense matrix the solver must factor, which
  cuts that factorization about eightfold and its memory about fourfold.

One caveat on the axis family. The problem file is not exactly symmetric, because the two
outer edges of its absorbing layer carry different boundary conditions. Reduced to the
design region, the file's operator differs from its mirror image by 1.9 parts per million
at 7 λ and 6.5 at 10 λ. The solver works on a symmetrized operator, and the proof is made
against the file. Up to 7 λ the proof absorbs the difference. At 10 λ it did not (Section
4.2).

The design problem maximizes η over the 2^N^ binary fillings of N pixels. The relaxation
replaces the filling by the polarization field it would induce and keeps, for every pixel,
the one complex quadratic identity that field must satisfy [6, 27]. A multiplier on each
identity gives a dual problem. For any multipliers that make one Hermitian matrix positive
semidefinite, the dual value is an upper bound on η for every filling. We call the bound
that keeps every pixel identity, with two real multipliers per pixel, the *per-pixel bound*.
A *few-constraint bound* uses a small number of combinations of the pixel identities, and
its optimum is never below the per-pixel optimum. In both cases the number we report is the
certified value at the multipliers a solver found, which lies at or above the optimum of
that relaxation. The multipliers of a few-constraint bound are also feasible for the
per-pixel dual, so every certified value here is an upper bound on the per-pixel optimum as
well as on η. The two names say which search produced the multipliers. In every table,
certified bounds are rounded up at the displayed precision and design scores are rounded to
nearest.

### 3.2 Four changes

**The square region.** We keep every pixel identity and use the sparsity of the grid
operator on a square. The linear algebra of an interior-point step then splits into a sparse
part, handled by a chordal decomposition in the manner of [6, 10, 21–24], and one dense
matrix with two rows per pixel. That dense matrix is factored on the GPU, and at 10 λ it is
streamed through the GPU from host memory (Section 8.4).

**One GPU.** All three solvers run on a single rented GPU: a dense interior-point method used
to 4 λ, the sparse interior-point method used to 7 λ and tried at 10 λ, and a few-constraint
method used to 10 λ.

**More constraints in the few-constraint method.** The few-constraint method is the
generalized constraint descent of Chao et al., rebuilt for a GPU. Where the published runs
used up to 10 constraints, ours use several hundred, up to 1,500. The count trades cost
against tightness.

**Proofs.** Finding good multipliers is the expensive part and is done in floating point.
Checking a given set of multipliers is one matrix test. We keep the two apart (Figure 2). The
solvers propose multipliers and are not trusted. A separate program, the certifier, reads the
problem file and the multipliers and proves positive semidefiniteness with every rounding
error bounded. It has three outcomes. It certifies the multipliers as given. Or it raises
one multiplier slightly, proves the result at the new point and reports that looser bound.
Or it refuses, and then no number exists. A second checker, written separately in another
language, repeats the proof where it can. Each bound in Tables 2, 3 and 5 is stored as a
bundle that re-runs the checks with one command.

![Which program proposes a bound and which proves it. Nothing a solver reports is trusted; the certifier and the second checker each work from the problem file and the multipliers alone. The second checker covers the sparse form and the smallest dense cases.](fig/pipeline.pdf){width=95%}

**What is proven, and what is not.** Three links lead from the physics to a reported number,
and only the last is a proof.

1. *Physics to discrete model.* The model is a finite-difference grid at λ/40 with an
   absorbing layer and a one-node source. Nothing here is proven. Section 4.6 measures how
   far the bound moves with the grid, and the answer is known only up to 2 λ at the higher
   loss.
2. *Discrete model to problem file.* A separate script, which shares no code with the
   builders or the certifier, rebuilds the operator from the grid description and compares
   it with the file in floating point (Section 8.7). It passes on all 36 bundles that store
   a sparse problem file. The other 8 store none: four are bundles of this benchmark in the
   dense form, including the per-pixel values 687.17 and 1.6531 of Table 3, and four belong
   to a mode-converter problem outside this paper.
3. *Problem file to bound.* This is proven. For the numbers stored in the file, the reported
   value is an upper bound on η over all binary fillings, with rounding errors bounded.

The first link is the weakest. Section 4.6 shows the bound moving by a percent or more with
the grid and by more with the source position, and the third link is exact. The proof
removes one kind of failure, a reported number that the multipliers do not support for the
problem in the file. Section 4.5 gives two cases of it from this work.

None of these ingredients is new by itself. The relaxation, the sparse form and the
few-constraint method come from the groups in Table 1, the matrix-completion interior point
from the optimization literature [21–24], and verified bounds for semidefinite programs from
numerical analysis [13, 29]. The contribution is their combination on a square region:
bounds a reader can re-prove, at these sizes, with a measured price.

## 4. How far that gets

### 4.1 Every pixel constraint from 0.5 to 7 wavelengths

This section is on the axis family at Im χ = 10⁻²: the mirror-symmetric variant, at a loss a
hundred times the benchmark's. There the sparse solver gives a proven per-pixel bound at
every size from 0.5 to 7 λ (Table 2, Figure 3). The 7 λ case has 78,961 pixels.

**Table 2.** Per-pixel bounds on the axis family, Im χ = 10⁻². δ is the solver's shift
(Section 8.2); a larger shift gives a looser bound. "Checkers" counts the separate programs
that proved the value. The designs are binary and come from a filtered density search of a
few starts per size, which is a weaker search than that of Section 6. The 10 λ row is a
blend of two sets of multipliers (Section 4.2).

| Side | Pixels | δ | Certified bound | Checkers | Best design | Design ÷ bound |
|----------------|--------:|--------:|----------:|:-------:|----------:|----------:|
| 0.5 λ | 441 | 10⁻¹⁰ | 1.6831 | 2 | | |
| 1 λ | 1,681 | 10⁻¹⁰ | 4.2122 | 2 | | |
| 2 λ | 6,561 | 10⁻⁸ | 12.899 | 2 | | |
| 3 λ | 14,641 | 10⁻¹⁰ | 20.761 | 2 | 13.481 | 65% |
| 4 λ | 25,921 | 2 × 10⁻⁸ | 27.748 | 2 | 21.411 | 77% |
| 5 λ | 40,401 | 10⁻⁹ | 33.265 | 2 | 23.324 | 70% |
| 6 λ | 58,081 | 10⁻⁹ | 38.429 | 2 | 28.287 | 74% |
| 7 λ | 78,961 | 10⁻¹⁰ | 43.084 | 1 | 29.165 | 68% |
| 7 λ | 78,961 | 2 × 10⁻⁸ | 43.624 | 2 | | |
| 10 λ, blended | 160,801 | | 55.550 | 1 | 31.114 | 56% |

The two 7 λ rows are the same instance solved twice. With a shift of 10⁻¹⁰ the certifier
proves 43.084, after raising one multiplier by 3 parts per million, and the second checker
cannot: its own error bound exceeds the margin. With a shift of 2 × 10⁻⁸ both checkers prove
43.624, which is 1.25% higher. That solve took 67 minutes and \$4.47, and the sharper one
took 71 minutes and \$4.73.

Above 4 λ the bound rises by about 5 per wavelength of side, while the designs found flatten
near 30. A looser relaxation, an unfinished dual solve and a weak design search could each
contribute to that gap. These designs come from the weaker search. We cannot tell the
causes apart.

![Per-pixel bounds on the axis family at Im χ = 10⁻², with the best binary designs found. The triangle at 10 λ is a blend of per-pixel and few-constraint multipliers (Section 4.2). The 7 λ point is the δ = 10⁻¹⁰ value.](fig/ladder.pdf){width=68%}

### 4.2 Ten wavelengths

At 10 λ (160,801 pixels on the axis family) the per-pixel solver did not produce a
certificate by itself. Two solves ran. The first stopped after 4.4 hours when its dense
matrix lost definiteness, with the solver's gap statistic at 1.1 × 10⁻⁶ and a primal
residual of 0.049, short of its tolerances. The second was stopped at iteration 47 on the
same path. The certifier refused the multipliers of both. Our diagnosis is the asymmetry of
Section 3.1: along the direction that fails, the symmetrized operator the solver used sits
1.5 × 10⁻⁷ above the operator in the file, and against its own operator the solver's
multipliers show no violation. One test of this did not settle it. We built an exactly
symmetric problem file, by giving the two outer edges of the absorbing layer the same
boundary condition, and ran the certifier on the same multipliers. It refused them again;
its count of negative pivots is two above the limit there, against one on the original
file. The symmetric file also differs from the symmetrized operator the solver used, by an
amount we did not measure, so the multipliers fit neither file. A solve on the symmetric
file would show whether the per-pixel solver alone can produce a certificate at 10 λ. That
needs a GPU run we have not made.

The per-pixel multipliers alone give a dual value of 55.52, which is not certified. A blend
of 96% per-pixel and 4% few-constraint multipliers does certify, at 55.550. That value is a
valid upper bound on the per-pixel relaxation, found by blending two searches. The
per-pixel solver did not produce it alone, so we do not count it as showing that the solver
works at this size. The largest bound the per-pixel solver produced alone is the 7 λ one.

The few-constraint method reaches 10 λ at both loss levels. On the offset family, with
160,000 pixels, it gives 56.404 at Im χ = 10⁻² with both checkers, after the certifier
raised one multiplier by 1.0%, and 3,376.7 at Im χ = 10⁻⁴ with one checker. Both use the
benchmark's geometry and grid, at 2.8 times the pixels of the largest case its authors
report, and the second is at the benchmark's loss. We did not run the published code at
this size, so the size alone does not show that it would fail there.

### 4.3 The benchmark's loss level

Table 3 and Figure 4 give the bounds at Im χ = 10⁻⁴ on the offset family, beside the best
binary design at each size (Section 6). This is our reconstruction of the benchmark's
geometry and loss, built as its public code builds it. Here the per-pixel bound is
certified to 3 λ, 14,400 pixels, and the few-constraint method carries the bound from there
to 10 λ. The per-pixel solve is harder at this loss because the bound is far more sensitive
to the solver's shift (Section 8.2).

**Table 3.** Bounds and binary designs at Im χ = 10⁻⁴, offset family. "Checkers" refers to
the per-pixel value where one exists and to the few-constraint value otherwise. Per-pixel
values use the default absorbing layer and few-constraint values a more strongly graded one
(Section 8.1); from 3 to 7 λ the certified few-constraint outputs on the two layers differ
by at most 0.18%. Each design is scored, by a floating-point solve, on the same layer as
the bound it is divided by: the default layer to 3 λ and the graded layer above. Design ÷
bound uses the per-pixel bound where it exists. The 1 λ design comes from the earlier
filtered search, and the others from the search of Section 6.

| Side | Pixels | Per-pixel bound | Few-constraint bound | Checkers | Best binary design | Design ÷ bound |
|------|--------:|----------:|------------:|:--------:|------------:|----------:|
| 0.5 λ | 400 | 1.6531 | | 2 | | |
| 1 λ | 1,600 | 4.5734 | | 2 | 3.8333 | 84% |
| 2 λ | 6,400 | 205.12 | | 2 | 114.65 | 56% |
| 3 λ | 14,400 | 687.17 | 695.69 | 1 | 606.78 | 88% |
| 4 λ | 25,600 | | 1,168.0 | 1 | 995.08 | 85% |
| 5 λ | 40,000 | | 1,610.5 | 1 | 1,225.8 | 76% |
| 6 λ | 57,600 | | 2,019.9 | 1 | 1,407.3 | 70% |
| 7 λ | 78,400 | | 2,395.2 | 1 | 1,583.4 | 66% |
| 10 λ | 160,000 | | 3,376.7 | 1 | 1,775.4 | 53% |

![Bounds and binary designs at the benchmark's loss level, Im χ = 10⁻⁴. The grey squares are our readings of the published curve off its Fig. 2a, with a few percent of reading error. The dotted line marks the largest published case. The two bound curves use different gradings of the absorbing layer (Table 3).](fig/lowloss.pdf){width=74%}

From 2 to 6 λ our bounds read 6% to 13% below our readings of the published curve. We
cannot say how much of that comes from our larger constraint count, for two reasons
**[HOLD: both go to the authors]**.

First, at 1 λ the published point reads about 4.37. On our reconstruction a proven feasible
point of the relaxation puts the per-pixel optimum between 4.5729 and 4.5734, and a valid
few-constraint bound cannot lie below that optimum. So the published point is not a bound
on our reconstruction. Half a cell of source distance changes the bound by about 7% at this
size, so the two may differ by the source convention of Section 3.1, among other things.

Second, the published timing study at 4 λ (their Fig. 5) shows bounds of 864 to 1,052, where
their Fig. 2a reads about 1,300. Our binary design at 4 λ scores 995, above the lowest value
we read from Fig. 5. We cannot reconcile the two published figures with our reconstruction,
and we compare with Fig. 2a only.

On the axis family the per-pixel bound at this loss is also certified at 4 λ, at 1,172.7,
with a shift of 3 × 10⁻¹¹.
It is not comparable with the offset-family values of Table 3.

### 4.4 What the few-constraint method gives up

Table 4 lists comparisons of the two methods on the same instance. They are the pairs, with
several hundred constraints or more, for which we kept both certificates, and a fifth row
against the 10 λ blend of Section 4.2. In the four pairs the two certified values differ by
−0.03% to +1.4%.

**Table 4.** Selected comparisons of certified values on the same instance. The
few-constraint values here are certificates kept in run folders, without a bundle. Both
values in each row use the same absorbing layer. "Constraints" is the cap on the constraint
count, or the count held where it was recorded.

| Instance | δ of the per-pixel solve | Per-pixel | Few-constraint | Constraints | Difference |
|----------------------------|----------:|--------:|----------:|----------:|--------:|
| 3 λ, Im χ = 10⁻², offset | 10⁻⁸ | 20.695 | 20.690 | cap 1,000 | −0.03% |
| 4 λ, Im χ = 10⁻², offset | 2 × 10⁻⁸ | 27.602 | 27.608 | cap 1,500 | +0.02% |
| 7 λ, Im χ = 10⁻², axis | 10⁻¹⁰ | 43.084 | 43.426 | 971 held | +0.79% |
| 3 λ, Im χ = 10⁻⁴, offset | 3 × 10⁻¹² | 687.17 | 696.75 | cap 1,500 | +1.39% |
| 10 λ, Im χ = 10⁻², axis: against the blend of Section 4.2 | | 55.550 | 56.297 | cap 600 | +1.34% |

These differences are between two certified values and do not measure the gap between the
two relaxations. Each certified value sits above the optimum of its own relaxation by its
solver's remaining gap, its shift and its margins, and none of those is proven. The first
row shows it: there the few-constraint value is below the per-pixel one, which cannot
happen for the optima. The amount can be large. The 4 λ per-pixel value was solved at
δ = 2 × 10⁻⁸, and the solver's own primal estimate there was 27.289, which is 1.15% below
the certified 27.602, at a primal residual of 5 × 10⁻⁵. That estimate is not a proven lower
value, and the gap to the per-pixel optimum at 4 λ is unknown. The rows also differ in loss,
family and constraint count, and they show no trend with size.

The constraint count matters more than any of this. Running the public code with a cap of
10 constraints on the same instances at Im χ = 10⁻² gives certified values 4.6% to 12.6%
above the per-pixel value from 1 to 4 λ. With a cap of 100 the same code is within 2%.

### 4.5 What the proof step changed

The certifier is not a formality. Twice in this work it refused every set of multipliers a
solver had stopped on.

- At 10 λ and Im χ = 10⁻⁴ the certifier refused every set of multipliers. The discrete
  absorbing layer was adding energy: the vacuum operator in the file had six directions in
  which it supplied more power than the material can absorb (Section 8.1). The solver had
  been run on a differently graded layer than the file held. Grading the file's layer the
  same way removed all six, and the bound then certified.
- The 10 λ per-pixel multipliers were refused, as Section 4.2 describes.

In the first case the solver had solved a slightly different operator from the one in the
problem file, by our own mistake. Our diagnosis of the second is the same kind of mismatch,
and Section 4.2 says why it is not confirmed. A proof against the file catches that kind of
mistake, and a convergence report does not.

### 4.6 Grid sensitivity

Every bound here is for a discrete instance on a fixed grid. Refining the grid from λ/40 to
λ/120 at fixed physical geometry, with per-pixel solves on both grids, lowers the bound by
0.4% to 1.8% (Table 5). The 2 λ fine-grid instance has 59,049 pixels.

**Table 5.** Per-pixel bounds on two grids, axis family, Im χ = 10⁻². The λ/120 values have
one checker. The 2 λ pair was solved at δ = 10⁻⁸ on λ/40 and 10⁻⁹ on λ/120, so part of its
change may be the shift.

| Side | λ/40 | λ/120 | Change |
|---|---:|---:|---:|
| 0.5 λ | 1.6830 | 1.6766 | −0.38% |
| 1 λ | 4.2121 | 4.1351 | −1.83% |
| 2 λ | 12.899 | 12.827 | −0.56% |

Four things limit what this table shows. Refinement changes two things at once, the accuracy
of the discrete physics and the set of allowed designs, since finer pixels admit structures
the coarse grid cannot hold; the change is therefore not a pure discretization error. The
table stops at 2 λ. It is at the higher loss; at Im χ = 10⁻⁴ we have the pair only at 0.5 λ
(−0.40%), and the sharp resonances of that regime make it the more sensitive case. And the
source position matters: at 1 λ and Im χ = 10⁻⁴, moving the source by one cell changes the
bound by 13% to 18%, from 4.57 to 5.38 or 3.97. In the material the λ/40 grid has about 16
cells per wavelength, which is coarse for the resonators of Section 6.

## 5. What it costs, and what going further costs

### 5.1 Measured cost

Table 6 gives the solve time and GPU cost of the runs behind Tables 2 and 3.

**Table 6.** Solve time and cost of selected runs. Dollars are solve time at the hourly
rental price of the GPU used. The per-pixel column is on the mirror-symmetric axis family.

| Side | Per-pixel, Im χ = 10⁻² | Few-constraint, Im χ = 10⁻² | Few-constraint, Im χ = 10⁻⁴ |
|------|------------------------:|------------------:|------------------:|
| 2 λ | 2.0 min, \$0.13 | | |
| 3 λ | 4.8 min, \$0.32 | 5.0 min, \$0.33 | 10 min, \$0.67 |
| 4 λ | 11.7 min, \$0.77 | 4.0 min, \$0.60 | 25 min, \$1.68 |
| 5 λ | 23 min, \$1.54 | | 35 min, \$2.34 |
| 6 λ | 39 min, \$2.58 | | 41 min, \$2.71 |
| 7 λ | 67 min, \$4.47 | 38 min, \$2.50 | 61 min, \$4.05 |
| 10 λ | 4.4 h, \$24 (not certified by itself) | 35 min, \$5.16 | 2.4 h, \$9.43 |

Notes on reading it.

- The 10 λ per-pixel cell is the first of the two solves whose multipliers were refused
  (Section 4.2). It used a larger GPU.
- Without mirror symmetry the per-pixel solve costs more. The one such run we have, 4 λ on
  the offset family, took 48 minutes and \$3.22, against 11.7 minutes with symmetry on a
  later version of the code.
- The few-constraint runs at Im χ = 10⁻⁴ from 3 to 7 λ were each stopped at a time limit, so
  their cost reflects the limit chosen. The 10 λ figure there is two solves, one on each
  grading of the absorbing layer.
- The few-constraint cells at 3 and 4 λ with Im χ = 10⁻² are short runs with a cap of 600
  constraints. The 4 λ one certifies 27.614; the 27.608 of Table 4 came from a one-hour run.
  The 7 λ cell is 61 iterations at 37 seconds each, from a run that ended out of memory.
- The per-pixel bound at the benchmark's loss is not in the table. Its 3 λ solve, by the
  dense solver, took 19 minutes and \$1.29.

Three costs sit outside the table. The proof takes 27 seconds on a desktop CPU at 7 λ and 1
to 11 minutes at 10 λ; the second check of the 10 λ value 56.404 took 11 minutes. Most
failed attempts are not in the table: the first 10 λ per-pixel solve cost \$34 with its
probes, and the second, stopped at iteration 47, cost \$24 more. And by 2026-11-11 the whole
project, with every failed run, diagnostic and design search, and with work outside this
paper, had spent about \$505 of rental.

### 5.2 Growth of the solve time

A log-log fit to the five axis-family run times from 2 to 6 λ gives a slope of 1.38 ± 0.06
(Figure 5; least squares, one standard error). The error is the scatter about the line. It
is not an uncertainty on growth at fixed accuracy, because the runs differ in shift, code
version and stopping point. The growth steepens with size. The slopes between neighbouring
sizes are 1.1, 1.6, 1.5 and 1.4 up to 6 λ, then 1.8 from 6 to 7 λ and 1.9 from 7 to 10 λ. A
fit through all seven runs gives 1.52 ± 0.07, and the time per iteration at 4, 7 and 10 λ
grows with exponent 1.60 ± 0.02.

Two comparisons put this in context, and neither is a clean ratio.

*Against a dense method.* Figure 5 shows our dense interior-point solver, which uses no
symmetry. Its full runs come from its first GPU version and grow as the pixel count to the
power 3.3 to 3.4 from 2 to 4 λ. A later version was timed in double precision and not run
to completion, at 3.6 seconds per iteration at 3 λ and 18.5 at 4 λ, against 11.9 and 82 in
the plotted runs; on those timings the growth from 3 to 4 λ is about the power 2.9, close
to the cubic growth Dalklint et al. estimate [8]. The dense solver's memory ends at 4 λ.

*With and without symmetry.* At 4 λ on the offset family, without symmetry, the sparse
solver took 2,908 seconds and the dense solver 7,768. The later dense version would take
about 1,760 seconds at the same 95 iterations, so at 4 λ without symmetry the sparse solver
is the slower of the two by a factor of about 1.7. Its advantage over a dense method is
memory and growth. With symmetry the sparse solve takes 699 seconds. The two sparse runs
differ in code version as well as in symmetry.

We have not run an established chordal interior-point solver, such as the one Morrison et
al. use, on these instances. So we cannot say how much of the speed comes from the GPU, how
much from the formulation and how much from the symmetry.

![Solve time against pixel count for our per-pixel solvers, each on one GPU. The dashed line is a fit to the five symmetric sparse runs from 2 to 6 λ, with slope 1.38 ± 0.06. The sparse circles and the cross use the mirror symmetry of the axis family, which halves the dense matrix; the triangle and the dense runs do not. The cross is the 10 λ solve that stopped early and did not certify by itself. The dense points are from the first GPU version of that solver, and the sparse 4, 7 and 10 λ points from earlier versions than the others.](fig/time.pdf){width=72%}

These exponents describe seven runs on one problem and are not a general law. We have not
repeated the runs at one code version. The low exponent is also temporary by construction,
as Section 5.4 explains.

### 5.3 The next sizes on existing code

Two larger sizes can be priced on the code as it stands. Neither was run. The prices assume
60 iterations for the few-constraint method and 62 to 75 for the per-pixel method, at the
rental rates of Section 8.9, and a mirror-symmetric instance for the per-pixel method.

- **Few-constraint bound at 20 λ, 640,000 pixels: \$35 to \$53.** The time per iteration is
  scaled from the 10 λ run. The 141 GB GPU these prices assume holds about 185 constraints
  at that size (100 on an 80 GB card, 235 on a 180 GB card). The 10 λ run used 410. The
  tightness of a 20 λ bound with so few constraints is unmeasured. The proof is projected at
  1.5 to 10 hours on a CPU machine, \$3 to \$17.
- **Per-pixel bound at 14 λ, 314,721 pixels: \$110 to \$175.** This needs a card with
  180 GB, on a host with about 515 GB of memory to hold the dense matrix, for 14 to 22
  hours. It fits that card if the solver's state outside the dense matrix is 100 to 124 GB,
  as we estimate; if it is as large as the 235 GB the 10 λ run could imply, it does not. A second projection from the measured
  10 λ iteration time gives \$116 to \$215 and 14.5 to 27 hours. We tried to rent such a
  host and none was offered, so the estimate is untested. The 10 λ experience also applies:
  a solve that finishes need not certify.

Without mirror symmetry the dense matrix has twice the rows. It then needs about four times
the memory and eight times the factorization work, so the benchmark's own geometry reaches
these limits at smaller sizes.

### 5.4 Where the growth steepens

The per-pixel solver carries one dense matrix with two rows per pixel, and the cost of
factoring it grows as the cube of the pixel count. Dense methods are limited by the same
cubic term. The sparse form makes everything else cheap, so at our sizes this term is small.
At 10 λ that factorization is 36 of the roughly 240 seconds of an iteration, about 15%. In
a two-term model, where the factorization grows as the cube and the rest of the iteration
grows at the measured rate, the factorization takes about half of each iteration at 20 λ. The matrix is held in
host memory, and its lower triangle is 105 GB at 10 λ, 398 GB at 14 λ and 1.65 TB at 20 λ.
The rest of the solver's state stays on the GPU, and at 20 λ it is 220 to 300 GB, more than
one GPU holds.

Past 14 λ the per-pixel method therefore needs new code that spreads its GPU state over
several GPUs. If that code existed and matched single-GPU speed, the same two-term model
gives \$340 to \$910 of single-GPU time at 20 λ. We do not draw the model further. Extended to 40 λ it gives
tens of thousands of dollars and a dense matrix of 26 TB, and a number of that kind is an
order of magnitude at best. The few-constraint method has no cubic term, and its measured
growth extends to roughly \$100 to \$190 at 30 λ and \$200 to \$450 at 40 λ. Those figures
carry a different warning: at 40 λ one GPU holds only 25 to 60 constraints, and Section 4.4
shows what a small count costs.

![GPU cost of one bound against region size. Filled circles ran and have proofs. Where two few-constraint runs exist at one size, the circle is their geometric mean and the bar joins them. The triangle is the 10 λ per-pixel solve alone, whose multipliers certified only as a blend (Section 4.2). Dashed segments lead to sizes priced on existing code, which were not run. The dotted segment leads to a hypothetical cost that needs multi-GPU code. Bars span the measured or projected range. The per-pixel line is at Im χ = 10⁻² on mirror-symmetric instances; the few-constraint line spans both loss levels, on the benchmark's geometry except for the 7 λ higher-loss run, and includes runs stopped at a time limit, so the two lines are not a like-for-like comparison. Proof time is not included.](fig/cost.pdf){width=88%}

Figure 6 summarizes what was shown. On mirror-symmetric instances at the higher loss,
per-pixel bounds are proven to 7 λ for a few dollars each. At 10 λ the few-constraint method
gives proven bounds for under \$10, and the per-pixel method gave one only as a blend. The
per-pixel bound at 14 λ and the few-constraint bound at 20 λ are priced on existing code and
have not been attempted. Beyond that the per-pixel method meets its cubic term, and a
different treatment of the dense matrix is a research question.

## 6. Are the bounds close to achievable?

A bound far above every known design says little. The tutorial lists tightness as its second
challenge and names "guid[ing] the design itself" as the most ambitious use of a bound [1].
Chao et al. start a density optimization from the bound's solution and report grey designs
within a factor of two of the bound [9]. Shaker et al. report a design 2.9 times below the
bound on what they describe as the same 3 λ problem [14]. Instances and design rules may
differ between those works and ours, and a grey design is not one of the binary fillings the
bound is derived for. The numbers below are therefore not a head-to-head comparison.

**What the figure of merit rewards.** At Im χ = 10⁻⁴ and a single frequency, the designs we
find are resonators with a quality factor Q of about 17,000 to 72,000, tuned exactly to the
source. Their η depends on that tuning, which makes the figure of merit sensitive to small
changes in the structure or the grid. Formulations averaged over a bandwidth remove that
sensitivity [25, 26], and we do not use them here.

Our first searches did poorly for this reason. A standard density method with a filter and
projection reached 12% and 11% of the bound at 2 and 3 λ, because the final rounding to a
binary design moves the resonance off the source frequency by many linewidths.

The search that works has four steps (Section 8.8). It starts from the density implied by
the bound's solution, in the spirit of [9, 15]. It optimizes that grey density with no
filter. It fixes the most decided pixels to 0 or 1 a few at a time, re-optimizing the free
pixels after each batch. Last, it improves the binary design by single-pixel and two-pixel
changes, each evaluated through the Woodbury identity, until none helps or a time limit is
reached.

**The designs score 53% to 88% of the bound** from 2 to 10 λ (Table 7, Figure 7). Every design
is binary on the λ/40 grid and is scored by a fresh floating-point solve. The bound is 1.13
times the best design score at 3 λ and 1.17 times at 4 λ. At 10 λ it is 1.9 times.

**Table 7.** The best binary design at each size, Im χ = 10⁻⁴, offset family. The bound is
the per-pixel bound at 2 and 3 λ and the few-constraint bound above, and η is scored on the
same absorbing layer as that bound. The 2 λ value of Q was measured on a closely related
design.

| Side | η | Share of bound | Q | Pixels filled | How the last step ended |
|------|--------:|--------:|--------:|--------:|------------------------------|
| 2 λ | 114.65 | 56% | 16,600 | 41% | Further cycles (see text) |
| 3 λ | 606.78 | 88% | 53,200 | 24% | No single or pair change helps |
| 4 λ | 995.08 | 85% | 62,300 | 14% | Stopped when the machine was shut down |
| 5 λ | 1,225.8 | 76% | 67,000 | 9% | Stopped by a time limit |
| 6 λ | 1,407.3 | 70% | 71,600 | 6% | Stopped by a time limit |
| 7 λ | 1,583.4 | 66% | 67,700 | 4% | No change helps within the pixel subset searched |
| 10 λ | 1,775.4 | 53% | 65,900 | 2% | No change helps within the pixel subset searched |

The 2 λ design did not come from the four steps alone. They reached 101.7, and further
cycles that release a few hundred pixels to grey, re-optimize and re-fix them raised it to
114.65.

![Share of the bound reached by binary designs at Im χ = 10⁻⁴. The green line is the four-step search from the bound's solution, and the square is the 2 λ design after further cycles; labels give the best design at each size. The grey line is the same four steps from a uniform or random start.](fig/share.pdf){width=68%}

**Seeded starts did better at every size tested.** The four steps from a uniform or random
start reach 27% to 47% of the bound from 2 to 7 λ. From the bound's solution they reach 50%
to 88%, where the 2 λ figure is the 101.7 the four steps alone produced. The best seeded run
beats the best blank run by a factor of 1.5 to 3.2. The budgets were not matched: the
schedules differ between the best runs, and at 2 λ on a matched schedule the factor is 1.4.
The comparison rests on one to three runs per case, and several blank-start runs were
stopped by the same time limit while still improving. The two starts also lead to different
kinds of structure. The seeded designs fill 2% to 41% of the pixels, with the material
mostly along the rim of the region (Figure 8). The unseeded ones fill 42% to 52%.

![Binary designs at Im χ = 10⁻⁴; the panels are 3, 7 and 10 λ across, each showing the full design region. Black pixels are material, and the dot marks the source. The designs fill 24%, 4% and 2% of the region.](fig/designs.pdf){width=98%}

**At 2 λ the gap is open.** The best design there is at 56% of a per-pixel bound proven by
two checkers. That design loses about three quarters of its energy to radiation, where the
3 λ design loses three quarters to absorption in the material. We do not know whether the
search or the relaxation is short at 2 λ.

**These designs are not devices.** They are made of thin curved lines with one-pixel
features, and at 7 and 10 λ about a tenth of the material is single isolated pixels. They
are tuned to the λ/40 grid. We split every pixel of
the 3 λ design 3 × 3 onto a λ/120 grid. Its resonance moves up by 0.55% in frequency, about
290 linewidths. At the original frequency η falls to about 1. At the shifted frequency the
design keeps 80% of its η. The same test on the 2 λ design that the four steps produced
gives 92%. Cutting the fixing schedule short costs performance: in single runs, stopping
with 6% of the pixels still free cost at least 8% of η at 3 λ and 17% at 10 λ.

**The share falls with size above 3 λ,** from 88% to 53% at 10 λ. Three effects could
contribute. The relaxation may loosen with size. The few-constraint bound is looser than
the per-pixel bound by an amount measured only at the points of Table 4. And the searches
stopped on time limits at 4 to 6 λ and covered only a subset of the pixels at 7 and 10 λ. We
cannot separate them.

The search for 2 to 7 λ ran on one 64-vCPU machine in 3.5 hours for \$12, apart from the
further 2 λ cycles, which ran on a desktop. The 10 λ design ran on a 16-vCPU machine in 3.6
hours for \$3.

## 7. What remains open

We tie each open item to the tutorial's three challenges and add one of our own.

**Scale.** In two dimensions, on mirror-symmetric instances at the higher loss, the
per-pixel method is proven to 7 λ, gave only a blended bound at 10 λ, is priced and untested
at 14 λ, and needs new code beyond. At the benchmark's loss it is proven to 3 λ. Past about
20 λ its cubic term dominates the cost. Three dimensions are out of reach of these solvers:
a 10 λ cube at this grid has 64 million voxels. The growth exponents are fitted to a handful
of runs at mixed code versions on one problem, and we have not compared against an
established chordal solver on the same instances.

**Tightness.** The 2 λ gap at low loss is unexplained. The certified values of the two
methods differ by −0.03% to +1.4% in the four comparisons we have, and how loose the
few-constraint bound becomes past 10 λ, or with the smaller constraint counts that fit at
20 λ, is unmeasured. At
Im χ = 10⁻⁴ the per-pixel bound is certified to 3 λ on the offset family and 4 λ on the axis
family. The gap between bound and design is wider at 10 λ than at 3 to 4 λ at both loss
levels, and we cannot yet say how much of that is the bound.

**Scope.** This is one source problem at one frequency. Published work covers lenses, films,
mode converters and multi-wavelength devices that we have not touched, and
bandwidth-averaged objectives that would change the low-loss picture.

**Trust.** Section 3.2 says what the proof covers. Three gaps remain inside that. Past 7 λ
one bound has a second checker, the 10 λ value 56.404, and at Im χ = 10⁻⁴ none past 2 λ has
one. At that loss the proof is close to the limit of the arithmetic we use, and sizes past
10 λ may need higher precision. And the second checker shares the problem-file format and
the mathematical statement with the certifier, so an error in either of those would pass
both. Nobody outside this project has re-run a bundle.

## 8. Methods

### 8.1 Discrete model

Units are c = 1 and wavelength 1, so ω = 2π, and the grid spacing is h = 1/40. The field
obeys

$$-\nabla^2 E - \omega^2 (1 + \chi\rho) E = i\omega J$$

with ρ equal to 0 or 1 on each design pixel. The vacuum operator M is the five-point stencil
of −∇² − ω² with a stretched-coordinate absorbing layer of 20 cells behind 20 cells of vacuum
margin. The layer's conductivity is graded as the cube of the depth, with a peak set by a
target reflection R. The builder's default is R = 10⁻⁸ (ln R = −18.4). The source is one grid
node, 8 cells from the centre of the nearest pixel. The enhancement η is the ratio of the
power the source emits with and without the structure.

At Im χ = 10⁻⁴ and 10 λ the default operator caused a failure of its own. The
few-constraint solver starts from one particular direction of multipliers, and the
certifier's correction step moves along the same direction. That direction is positive
definite only if the discrete vacuum response, together with the material's loss
Im χ/|χ|² = 4 × 10⁻⁶, absorbs power in every direction of the design space. On the default
operator six directions fail this, and the certifier refused every set of multipliers.
Grading the layer to ln R = −30, the value in the benchmark's public code, removes all six.
The regrade changes the vacuum emission by 4 × 10⁻⁷, and from 3 to 7 λ the certified
few-constraint outputs on the two layers differ by between −0.18% and +0.06%. In Table 3
the few-constraint values use ln R = −30 and the per-pixel values the default; Table 4
compares values on the default layer. The designs of Section 6 were optimized on the default
operator and re-scored on the other; they change by at most 0.05% up to 7 λ and by 0.4% at
10 λ. We did not record this count for the other instances. A certificate proves the bound
for the file as given; it does not show that the file's absorbing layer is passive.

### 8.2 Relaxation and dual

Let P be the polarization on the N design pixels, G₀ the vacuum Green's operator restricted
to the design, and E_inc the incident field. Every binary design satisfies, for each pixel j,

$$\overline{P_j}\,\bigl(P_j/\chi - (G_0 P)_j - E_{\mathrm{inc},j}\bigr) = 0 .$$

The real and imaginary parts give 2N real quadratic equalities, and one more row fixes the
source amplitude, for 2N + 1 multipliers in all. Dropping the rank condition of the lifted
problem gives a semidefinite program, the standard relaxation of a quadratic program [27].
With F₀ the matrix of the objective and Fᵢ the matrices of the constraints, the dual
chooses multipliers y so that

$$F(y) = \sum_i y_i F_i - F_0 \succeq 0 .$$

For any binary design the lifted matrix X is feasible, so the inner product of F(y) and X
is non-negative, and that inequality is the bound: η is at most an affine function of the
multiplier on the amplitude row. Stronger relaxations of the binary problem exist; this is
the one in common use for photonic bounds.

We use the dual in two forms with the same 2N + 1 multipliers. In the dense form F(y) is an
(N + 1)-square Hermitian matrix built from G₀. In the field form, following [6], the unknowns
are the field on every grid node, the polarization and a scalar, tied by a sparse linear
equality Bz = 0. Every term of F(y) is then local, and F(y) must be positive semidefinite on
the null space of B. The certifier proves the stronger property that it is positive
definite there.

The interior-point solvers ask for more than feasibility. In polarization coordinates they
require F(y) − δI to be positive semidefinite for a small δ > 0. This keeps the iterates
away from the boundary of the cone and loosens the bound, to first order by δ times the
trace of the primal solution. The cost can be large. At 7 λ the two solves of Table 2, at
δ = 2 × 10⁻⁸ and 10⁻¹⁰, certify 43.624 and 43.084, a secant slope of 2.7 × 10⁷ per unit of
δ. Extrapolated linearly, the δ = 10⁻¹⁰ value carries about 0.003 of shift. The slope was
not measured at the other sizes of Table 2, and the 4 λ values at δ = 2 × 10⁻⁸ may carry
about 1% (Section 4.4). At Im χ = 10⁻⁴ the slope is thousands of times larger, 7.6 × 10¹⁰
per unit of δ at 4 λ, and the response is not linear. The low-loss per-pixel values
therefore use δ of 3 × 10⁻¹² to 3 × 10⁻¹¹ and stop at small sizes. This δ is separate from
the shift σ of the proof in Section 8.6 and from the certifier's correction.

### 8.3 Dense interior point

A primal-dual interior-point method with the HKM direction [16–18] and a Mehrotra corrector
[19], with the step rule of SDPT3 [20]. Each pixel constraint touches one row and column, so
the linear system for the multipliers needs about a dozen dense matrix products per
iteration, all on the GPU. Runs at Im χ = 10⁻²: 9 seconds at 1 λ, 74 seconds at 2 λ, 1,175
seconds at 3 λ, and 7,768 seconds at 4 λ on a 141 GB GPU (95 iterations). Memory is about 13
dense complex matrices of side N, which ends this method at 4 λ.

### 8.4 Sparse interior point

The same interior-point method on the field form, with the primal matrix stored only on a
chordal extension of the sparsity pattern and completed by the maximum-determinant
completion [21–24]. The exterior of the design region is eliminated exactly, which leaves a
13-point pattern plus one dense block on the boundary ring. At 10 λ the symbolic analysis
gives 5,383 and 5,237 supernodes for the two symmetry blocks, with a largest clique of
1,793.

The linear system for the multipliers is dense with one row per multiplier. On a
mirror-symmetric instance the multipliers pair up, which halves it: 79,243 rows at 7 λ and
161,203 at 10 λ. At 7 λ it is factored in place on the GPU in 49.5 GB. At 10 λ its lower
triangle is held as 105 GB of pinned host memory and factored left-looking in panels on the
GPU. That out-of-core factorization reproduces the in-core 7 λ iterates to 8 × 10⁻¹¹.

The solver stops when the gap and dual infeasibility fall below 10⁻⁹ and the primal
infeasibility below 10⁻⁵, or on a guard against rising primal infeasibility. It saves the
best dual-feasible iterate, and the certifier is then run on what was saved. Runs: 4 λ, 54
iterations, 699 seconds on an 80 GB GPU; 7 λ with δ = 2 × 10⁻⁸, 58 iterations, 4,032
seconds and 72.3 GB on the same GPU type; 10 λ, 65 iterations, about 16,000 seconds on a
141 GB GPU with 162 GB of host memory. The 10 λ run stopped when the dense matrix lost
definiteness at a gap of 1.1 × 10⁻⁶.

### 8.5 Few-constraint method

Generalized constraint descent as in the public code of Chao et al. [9]. It optimizes k
constraints that are linear combinations of the pixel constraints and adds constraints as it
goes. Our version differs in six ways. The dual matrix is assembled from a fixed sparse map
plus one dense product on the perimeter block. The value it reports is the dual objective at
the multipliers found, without the penalty term of the public code's inner problem. A cubic line search cuts the factorizations
per iteration from about 178 to between 70 and 80. Newton steps are used throughout. Each
step adds 17 constraints: the largest violation, the lowest eigenvector, and 15 low-order
cosine modulations of the violation. And the factorizations run on the GPU.

The solver can run on the certifier's own operator, which is how the low-loss values were
obtained. The 10 λ value at Im χ = 10⁻² used 410 constraints, 25 iterations, 2,076 seconds
and 80.8 GB. Memory is about 1.1 to 1.2 kB per pixel per constraint. The 7 λ run of Table 6
ran out of GPU memory at 1,022 constraints, and its certified value comes from a saved
iterate with 971. The multipliers are converted to the 2N + 1 form with a relative margin on
the amplitude multiplier: 10⁻⁶ in most runs and 10⁻⁴ for the low-loss values at 7 and 10 λ.
A relative margin raises the part of the bound above 1 by the same fraction.

### 8.6 Certifier and second checker

The certifier, written in Rust, reads the problem file and the multipliers and outputs a
bound only after proving the matrix condition. In the field form it builds a matrix K that
is congruent to the saddle matrix with blocks F(y), Bᴴ, B and 0, equilibrated by powers of
two. Let n be the dimension of F and r the rank of B. By a classical inertia argument [28],
the saddle matrix has r + p positive eigenvalues, where p counts the positive eigenvalues of
F(y) restricted to the null space of B. That null space has dimension n − r. So if K has at
least n positive eigenvalues, F(y) is positive definite there. To count the eigenvalues the
certifier factors K − σI by an LDLᴴ factorization in double-double arithmetic. The factorization is a witness and is not trusted. What is trusted
is a bound on the 2-norm of its residual, obtained from entrywise error bounds with an
explicit bound on every rounding. If that bound, plus the bounds on assembly and shift
rounding, is below the shift σ, and the witness has at least n positive pivots, Weyl's inequality
gives K at least n positive eigenvalues, in the manner of verified positive-definiteness
tests [29]. The test is sufficient and not necessary: valid multipliers can fail it. Double-double arithmetic is needed
because element growth in the factorization reaches 1.5 × 10⁸ at 10 λ; with it the residual
bound at 10 λ is 6.6 × 10⁻¹³. The objective is evaluated in exact rationals and rounded up.
What must be trusted is the certifier's source with its number parser and rational library,
the compiler, and IEEE double-precision arithmetic on the machine.

If the test fails at the given multipliers, the certifier raises the amplitude multiplier
by a small step, bisects on the step, and proves each candidate directly. Nothing is
extrapolated from a failed attempt. At 7 λ the proof takes 27 seconds on a desktop, for a
saddle matrix of side 345,380. At 10 λ it takes 1 to 3 minutes without a correction and
about 11 minutes with one, in 10 GB.

The second checker, written in Python, was produced from the mathematical statement of the
certificate without reading the certifier's source. It shares the input files and no code.
On the field form it uses the same inertia argument, assembles entries as exact fractions,
eliminates in a nested-dissection order with delayed pivots, and never corrects the
multipliers. Where both programs prove a bound without a correction they print the same
number to the last digit. The second checker refuses when its own residual bound exceeds the
shift, which happens for the sharpest 7 λ value and for the low-loss few-constraint values
on which it was tried. It has no mode for the dense form of this problem beyond the smallest
sizes, so it was not run on the 3 λ per-pixel value of Table 3.

### 8.7 Proof bundles

Each bundle holds a manifest with the claim, the SHA-256 of every input, the expected status
and bound, and a script that re-hashes the inputs, re-runs each check and compares. There
are 44 bundles. About 26 back numbers in this paper; the rest are variants at other
settings, smaller cases, and a mode-converter problem. The few-constraint values of Table 4
have no bundle. A separate script ties each sparse problem file to the model: it rebuilds
the operator with its own code and checks the incident field, the vacuum emission, the
enhancement of a binary design against a direct solve, and the constraints at that design's
lifted point, all in floating point. Four planted errors fail it. It passes on the 36
bundles that have a sparse problem file. The seven designs of Table 7 have their own record
and a script that re-scores them.

### 8.8 Design search

*Seed.* For certified multipliers y, let z be the vector of total field E and polarization
P that minimizes zᴴF(y)z on the null space of B with unit source amplitude. It is a
starting point and nothing more: z is the field of an optimal design only when the
relaxation is tight and the multipliers are optimal. The starting density at pixel j is
Re[conj(χEⱼ)Pⱼ] / |χEⱼ|², clipped to [0, 1], which is the least-squares fit of Pⱼ = ρⱼχEⱼ.

*Grey stage.* L-BFGS-B on −log η over the densities, 2,500 to 8,000 iterations, each one
sparse factorization and two solves.

*Fixing.* The most decided pixels are fixed to 0 or 1 in stages. Each stage keeps 75% to 97%
of the free pixels free and runs up to 100 iterations on them.

*Exact changes.* With the inverse of the design's operator stored on the design pixels, the
effect of changing any small set of pixels follows from the Woodbury identity, evaluated in
floating point. All single changes are scored at constant cost each, and pairs are
enumerated within the stored pixels until a time limit. An accepted
change updates the stored inverse by the same identity, and the inverse is rebuilt from a
fresh factorization every 300 to 600 changes. Above 4 λ the inverse is kept for the 14,000
to 22,000 pixels of largest first-order sensitivity.

This last step recovers designs that the fixing step leaves detuned: values after fixing
were between 2 and 23 in several runs and rose to their final values within a few thousand
changes. Every reported design is scored by a fresh solve, which shares its operator
assembly with the optimizer. The 2 λ and 3 λ designs are also scored by the dense form of
Section 8.2, which does not.

### 8.9 Hardware and prices

GPU runs used rented single GPUs: an 80 GB card at \$3.99 per hour, a 141 GB card at \$5.29
per hour, and an 80 GB card from a second provider at \$6.88 to \$8.94 per hour. Design
searches used a 64-vCPU machine at \$3.45 per hour and, for the 10 λ design, a 16-vCPU
machine at \$0.86 per hour. Costs in Section 5 are solve time at the hourly price on the day
of the run. The machine is rented for longer than the solve: the 7 λ run of \$4.47 sat on a
rental that cost \$5.84 in all. Proofs and failed runs are extra, and Section 5.1 gives
their size.

## Code and data

A release repository holds the three solvers, both checkers, the design search and the proof
bundles, with one command that rebuilds the environment and re-runs a bundle. The
few-constraint solver starts from the public code of [9]. **[Not yet public. Working name
`photonic-bounds`.]**

## How this work was produced

**[Draft for the author to rewrite.]** The solvers, both checkers, the design search, the
runs and this manuscript were produced by AI coding agents directed by the author. The
second checker was written by an agent in a separate session, from the mathematical
statement of the certificate and without the certifier's source. The manuscript was reviewed
twice by agents acting as referees, and its numbers were audited twice by other agents
against the data files. No physicist outside the project has yet reviewed the work.

## References

1. O. D. Miller and F. Monticone, "Fundamental limits in photonics and electromagnetics: a tutorial," arXiv:2605.24738 (2026).
2. G. Angeris, J. Vučković and S. P. Boyd, "Computational bounds for photonic design," ACS Photonics 6, 1232–1239 (2019).
3. Z. Kuang and O. D. Miller, "Computational bounds to light–matter interactions via local conservation laws," Phys. Rev. Lett. 125, 263607 (2020).
4. S. Molesky, P. Chao, W. Jin and A. W. Rodriguez, "Global T operator bounds on electromagnetic scattering: Upper bounds on far-field cross sections," Phys. Rev. Research 2, 033172 (2020).
5. P. Chao, B. Strekha, R. Kuate Defo, S. Molesky and A. W. Rodriguez, "Physical limits in electromagnetism," Nat. Rev. Phys. 4, 543–559 (2022).
6. S. Gertler, Z. Kuang, C. Christie, H. Li and O. D. Miller, "Many photonic design problems are sparse QCQPs," Sci. Adv. 11, eadl3237 (2025).
7. G. Angeris, T. Diamandis, J. Vučković and S. P. Boyd, "Bounds on efficiency metrics in photonics," ACS Photonics 10, 2521–2529 (2023); arXiv:2204.05243.
8. A. Dalklint, R. E. Christiansen and O. Sigmund, "On performance bounds for topology optimization," arXiv:2410.20375 (2024). **[A journal version appears to be Struct. Multidisc. Optim. 68, 144 (2025); confirm it is the same paper.]**
9. P. Chao, A. Amaolo, S. Molesky and A. W. Rodriguez, "Bounds as blueprints: towards optimal and accelerated photonic inverse design," Opt. Express 34, 7337 (2026); arXiv:2504.10469.
10. N. Morrison, X. He, S. Zhai and E. Y. Ma, "Convex preoptimization for electromagnetic inverse design," Phys. Rev. Applied 26, 034051 (2026).
11. Z. Kuang, "Fundamental limits of nanophotonic design," PhD thesis, arXiv:2308.08698 (2023).
12. S. Lee, "Fundamental limits of hot-carrier and photothermal plasmonic solar chemistry," arXiv:2608.08492 (2026).
13. C. Jansson, D. Chaykin and C. Keil, "Rigorous error bounds for the optimal value in semidefinite programming," SIAM J. Numer. Anal. 46, 180–200 (2007).
14. G. Shaker, B. Martinez de Aguirre Jokisch, P. Chao and S. G. Johnson, "Eigenvalue-accelerated LDOS optimization of high-Q optical resonances," Opt. Express 34, 7629 (2026); arXiv:2511.16643.
15. S. Molesky, P. Chao, A. Amaolo and A. W. Rodriguez, "Inferring structure via duality for photonic inverse design," arXiv:2504.14083 (2025).
16. C. Helmberg, F. Rendl, R. J. Vanderbei and H. Wolkowicz, "An interior-point method for semidefinite programming," SIAM J. Optim. 6, 342–361 (1996).
17. M. Kojima, S. Shindoh and S. Hara, "Interior-point methods for the monotone semidefinite linear complementarity problem in symmetric matrices," SIAM J. Optim. 7, 86–125 (1997).
18. R. D. C. Monteiro, "Primal-dual path-following algorithms for semidefinite programming," SIAM J. Optim. 7, 663–678 (1997).
19. S. Mehrotra, "On the implementation of a primal-dual interior point method," SIAM J. Optim. 2, 575–601 (1992).
20. K. C. Toh, M. J. Todd and R. H. Tütüncü, "SDPT3 — a Matlab software package for semidefinite programming, version 1.3," Optim. Methods Softw. 11, 545–581 (1999).
21. M. Fukuda, M. Kojima, K. Murota and K. Nakata, "Exploiting sparsity in semidefinite programming via matrix completion I: General framework," SIAM J. Optim. 11, 647–674 (2001).
22. K. Nakata, K. Fujisawa, M. Fukuda, M. Kojima and K. Murota, "Exploiting sparsity in semidefinite programming via matrix completion II: Implementation and numerical results," Math. Program. 95, 303–327 (2003).
23. M. Yamashita and K. Nakata, "Fast implementation for semidefinite programs with positive matrix completion," Optim. Methods Softw. 30, 1030–1049 (2015).
24. L. Vandenberghe and M. S. Andersen, "Chordal graphs and semidefinite optimization," Found. Trends Optim. 1, 241–433 (2015).
25. X. Liang and S. G. Johnson, "Formulation for scalable optimization of microcavities via the frequency-averaged local density of states," Opt. Express 21, 30812 (2013).
26. H. Shim, L. Fan, S. G. Johnson and O. D. Miller, "Fundamental limits to near-field optical response over any bandwidth," Phys. Rev. X 9, 011043 (2019).
27. Z.-Q. Luo, W.-K. Ma, A. M.-C. So, Y. Ye and S. Zhang, "Semidefinite relaxation of quadratic optimization problems," IEEE Signal Process. Mag. 27(3), 20–34 (2010).
28. N. I. M. Gould, "On practical conditions for the existence and uniqueness of solutions to the general equality quadratic programming problem," Math. Program. 32, 90–99 (1985).
29. S. M. Rump, "Verification of positive definiteness," BIT Numer. Math. 46, 433–452 (2006).
30. G. Angeris, J. Vučković and S. P. Boyd, "Heuristic methods and performance bounds for photonic design," arXiv:2011.08002 (2020).
31. Q. Han, Z. Lin, H. Liu, C. Chen, Q. Deng, D. Ge and Y. Ye, "Accelerating low-rank factorization-based semidefinite programming algorithms on GPU," arXiv:2407.15049 (2024).
32. P. Chao, R. Kuate Defo, S. Molesky and A. W. Rodriguez, "Maximum electromagnetic local density of states via material structuring," Nanophotonics 12, 549–557 (2023).
