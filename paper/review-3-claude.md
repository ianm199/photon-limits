# Referee report, round three (Claude)

Manuscript: "Toward scalable computed bounds for 2D photonic design", working draft of
2026-11-22. Read cold: `paper/paper.md`, all eight figure PNGs, `paper/claims.md`,
`paper/data/*.json`, `docs/bundle-table.md`, `docs/cost-to-frontier.md`,
`docs/g5b-princeton-reference.md`, `docs/10lambda-negative-eigs-2026-11-09.md`, parts of
`certifier/README.md` and the lit-review notes on Dalklint, Princeton and Morrison. No
solver was run.

## 1. Summary

The paper computes Shor-type per-pixel SDP bounds on the Chao et al. LDOS benchmark with a
chordal interior-point method on one GPU, certified by a separate verified-arithmetic
checker, up to 78,961 pixels on a mirror-symmetric variant at Im χ = 10⁻² and 14,400 pixels
on the benchmark at Im χ = 10⁻⁴. A GPU rebuild of generalized constraint descent with
hundreds of constraints carries certified bounds to 160,000 pixels at both losses, and a
bound-seeded binary search finds designs at 52% to 88% of the bound, with measured and
projected costs throughout.

## 2. Recommendation

**Major revision.**

The core results look sound and are unusually well documented. The certification step is
real, it is well designed, and the paper is candid about what failed. The revision is driven
by five things.

- The abstract sets the measured exponent of 1.4 against the field's N^3.5 to N^4. A reader
  will take that as an algorithmic scaling result. The paper's own Section 5.4 says the
  asymptotic cost is cubic, and the 1.4 is a pre-asymptotic, mixed-version total-time fit.
  The per-iteration exponent in the authors' own notes is 1.60.
- No established chordal interior-point solver is run on the same instance. Without that
  baseline, the reader cannot tell how much of the reach comes from the method, from the GPU
  and from the mirror symmetry. Morrison et al. already solve per-pixel relaxations of
  roughly this size on a CPU workstation.
- Several statements about other groups are stronger or less fair than the evidence allows.
  These include the "No reported value is checked as a bound" heading and the abstract's
  "stop near ten thousand unknowns". The Stanford mode-converter value 0.979 also appears in
  Section 4.5, although the draft box says that comparison is withheld.
- The paper calls the offset family "the benchmark itself". Its own evidence says the
  published curve is not for this instance, and the per-pixel values use a different
  absorbing layer from the public code.
- There are a few numerical and internal inconsistencies. One of them changes a stated
  exponent: the dense-solver per-iteration time at 3 λ is 2.35 s in the source, and the
  paper gives 3.6 s.

None of these needs a GPU run. One needs a CPU run.

## 3. Objections, most serious first

### 3.1 The growth exponent is framed so that it reads as a scaling law

**Where.** Abstract: "Its solve time grows as the pixel count to the power 1.4 from 2 to 6
wavelengths and steepens above that." Section 1 quotes the tutorial: "the computational
runtime of standard SDP solver scales as N^3.5^ or N^4^". Section 5.2: "the per-pixel solve
time grows as the pixel count to the power 1.38 ± 0.06 from 2 to 6 λ".

**What is wrong.**

- The introduction sets up N^3.5 to N^4, and the abstract then reports N^1.4. Most readers
  will conclude that the method beats the standard cost by two powers of N. Section 5.4 says
  the opposite about the asymptotics. The method carries a dense Schur matrix whose
  factorization grows as N³, and it is only small at these sizes. The cubic term appears only
  in Section 5.4, which an abstract reader will not reach.
- The exponent is a fit to total wall time. Total time folds in iteration counts, which
  depend on δ and on the stopping path. The fit uses five points at four δ values (10⁻⁸,
  10⁻¹⁰, 2 × 10⁻⁸, 10⁻⁹, 10⁻⁹). One of the five (4 λ) is from an older code version (Figure 5
  caption; claims B5).
- "Steepens above that" rests on two points. Both come from older code. The 10 λ point is
  also an unconverged run, stopped when the Schur matrix lost definiteness, on a different
  GPU. Its multipliers did not certify.
- The authors' own notes contain the cleaner quantity. `docs/cost-to-frontier.md` gives
  seconds per iteration against N with exponent 1.60 ± 0.02 over 4, 7 and 10 λ. The paper
  does not report it.

**Why an expert objects.** A total-time exponent at mixed δ and code versions is not a
property of the algorithm. The juxtaposition with N^3.5 to N^4 is the kind of thing a
reviewer will quote back as an overclaim.

**Smallest change.**

- In the abstract, replace the sentence with: "Its dominant cost, a dense factorization,
  grows as the cube of the pixel count. At these sizes that term is small, and the measured
  time per iteration grows as the pixel count to the power 1.6 from 4 to 10 wavelengths."
- In Section 5.2, report per-iteration times and iteration counts beside total times, and
  fit the per-iteration times.
- Move the first two sentences of Section 5.4 into Section 5.2.

### 3.2 No like-for-like baseline against an established sparse SDP solver

**Where.** Section 2: "Morrison et al. solve the per-pixel relaxation on two-dimensional
slices of four devices with a chordal interior point, at about ten million variables on one
workstation [10]. That is the closest prior work to our sparse solver." Section 5.2: "On 16
CPU threads the sparse solver takes 198 seconds per iteration at 3 λ. On the GPU the whole
53-iteration solve takes 287 seconds."

**What is wrong.**

- The only CPU comparison runs the authors' own GPU-oriented code on 16 threads. That is not
  a baseline any reader in optimization would accept.
- Table 1 gives Morrison's size as "8.7 to 21 million variables of the lifted matrix". The
  paper gives its own sizes in pixels. Neither is converted into the other's unit. Section 2
  calls Morrison the closest prior work, but the reader cannot place its size on Figure 6 or
  against "78,961 pixels".
- The paper reports three effects together and separates none of them: the chordal
  formulation (prior art [6, 10, 21–24]), the GPU, and the mirror symmetry. The symmetry
  alone changes the 4 λ solve from 48 minutes to 11.7 minutes (Section 5.1).

**Why an expert objects.** The paper's frame is progress on cost, measured against the
field. The obvious question is what MOSEK's chordal path, or Morrison's public code, takes on
the 2 λ and 3 λ axis instances. A referee from that community will ask it first.

**Smallest change.**

- Give the free-variable count of the lifted matrix for the 3 λ and 7 λ runs in Morrison's
  units. If the paper can state it, also give Morrison's design-pixel counts. This needs no
  compute.
- Relabel the "GPU against CPU" paragraph as a comparison of the same code on two platforms,
  and add: "We did not run an established chordal interior-point solver on these instances."
- Better: run MOSEK or ConvexPreOpt on the 2 λ and 3 λ axis instances. **Needs compute (CPU
  only, no GPU).**

### 3.3 A withheld comparison leaks through Section 4.5, and Section 3.2 contradicts it

**Where.**

- Draft box: "A third comparison, with a published mode-converter bound, is left out of this
  draft".
- Section 3.2: "four belong to a mode-converter problem outside this paper".
- Section 4.5: "was run at its default settings on a small mode-converter problem … the best
  certified bound on that problem is 0.979. With a tolerance of 10⁻¹⁰ and a rescaled dual,
  the same solver gives multipliers that certify 0.9787."

**What is wrong.**

- The bundle table names these bundles "Stanford mode converter, 60x96". It includes a bundle
  of "the published code's formulation" at 0.97904 and a "corrected formulation" at 0.97864.
- Table 1 lists Angeris et al. with a "2D mode converter, 400 design pixels". Any reader who
  knows the published 0.981 will connect the two numbers. So the withheld comparison is in
  the draft.
- Section 3.2 calls this problem "outside this paper". Section 4.5 then uses it as evidence.
- Within Section 4.5, the "best" value 0.979 appears larger than the cuLoRADS value 0.9787.
  The best value is 0.97864 rounded to three places. A reader trips on it.

**Why an expert objects.** The Stanford authors would see their problem used, and an
implied correction to their bound, before they had been consulted. That is exactly what the
draft says it avoids.

**Smallest change.**

- In Section 4.5, delete "and the best certified bound on that problem is 0.979". Say instead
  "a converged interior-point dual on the same problem certifies about 1".
- Change Section 3.2's "outside this paper" to "used only in Section 4.5".
- Alternatively, run the cuLoRADS example on the LDOS benchmark, if a stored run exists.

### 3.4 Statements about the literature are broader than the evidence

**(a)** Section 2 heading: "**No reported value is checked as a bound.**"

- The body is narrower and correct: "We found no paper in this literature that proves its
  reported value with the rounding errors bounded."
- Lee [12] does check its value. Per the paper itself, Lee applies a largest-eigenvalue
  correction in floating point.
- Gertler et al. compare designs against their bounds, which is a consistency check.

The heading says no one checks. The evidence says no one proves with bounded rounding. Fix:
"**No reported value is proven with rounding errors bounded.**"

**(b)** Abstract: "published values reported as per-pixel bounds stop near ten thousand
unknowns".

- Section 2 says Angeris et al. [2, 30] "keep one multiplier per pixel … which reaches 63,001
  variables". That is a per-pixel Lagrange bound reported as a bound, at 63,001 pixels.
- The abstract's phrase excludes it only through the paper's private definition of
  "per-pixel" (two real multipliers per pixel, full Shor relaxation).
- The sentence also does not appear or get argued in the body.

Fix: "published bounds from the full per-pixel semidefinite relaxation stop near ten thousand
unknowns; a weaker per-pixel dual reaches 63,001 [2]". Add one sentence to Section 2 that
states the comparison and its units.

**(c)** Section 2 says Morrison et al. "solve the per-pixel relaxation". Their constraint is a
product of the two material residuals at each pixel, with a trace penalty in the objective
(lit-review note, item 6). That is a per-pixel relaxation of a different form. Fix: "solve a
per-pixel relaxation of a related form (a product of the two material residuals at each
pixel, with a trace penalty)".

### 3.5 The paper calls the offset family "the benchmark itself" and then shows it is not

**Where.**

- Section 3.1: "This is the benchmark as its public code builds it, and all comparisons with
  the published benchmark use it."
- Section 4.3: "This is the benchmark itself."
- Section 4.3, two paragraphs later: "So the published point is not for our instance."

**What is wrong.**

- The paper's own evidence says the published curve was computed on a different instance.
  The 1 λ reading sits below a proven lower bound on the per-pixel optimum. The Fig. 5 values
  sit below a scored design.
- The per-pixel low-loss values in Table 3 (0.5 to 3 λ) use R = 10⁻⁸. The public code grades
  the layer to ln R = −30 (Section 8.1; `docs/10lambda-negative-eigs-2026-11-09.md`). The
  per-pixel values are therefore not "as its public code builds it" either.
- "From 2 to 6 λ our bounds sit 6% to 13% below our readings of the published curve. More
  constraints give a lower bound, so the direction is as expected." The second sentence
  attributes the offset to constraint count. The very next paragraphs show that the instance
  differs by an amount of the same order (about 7% for half a cell at 1 λ). So the
  attribution does not follow.
- Section 4.4: "Running the public code with a cap of 10 constraints, as in the published
  work, on the same instances at Im χ = 10⁻² gives certified values 4.6% to 12.6% above the
  per-pixel value". This is measured at 100 times the published loss. A reader will carry it
  over to the published curve, which is at 10⁻⁴.

**Smallest change.**

- In Section 4.3, replace "This is the benchmark itself" with "This is the benchmark's
  geometry, grid and loss as its public code builds them; the per-pixel values use a weaker
  absorbing layer (Section 8.1)".
- Delete "More constraints give a lower bound, so the direction is as expected."
- In Section 4.4, add after the 4.6% to 12.6% sentence: "We did not measure this at
  Im χ = 10⁻⁴."

### 3.6 The few-constraint tightness numbers do not support the use the abstract makes of them

**Where.** Abstract: "Its certified value lies 0.02% to 1.4% above the certified per-pixel
value at the three sizes where both exist."

**What is wrong.**

- Section 4.4 itself says these differences "do not measure the gap between the two
  relaxations". It adds that the 4 λ per-pixel value may itself be 1.15% loose. The abstract
  drops both caveats.
- The three calibration rows used caps of 1,500 or 971 held constraints. The headline 10 λ
  values were not run at those counts. The 56.403 used 410 constraints (Section 8.5). The
  3,376.67 came from a run stopped at a time limit, and its constraint count is not stated in
  the paper.
- The bundle table records that 56.403 is a corrected value: "y_nu raised 1.01 percent by the
  correction". Section 3.2 describes the correction as raising "one multiplier slightly". A
  1% raise is as large as every tightness number in the paper, and the paper never states
  it.

**Smallest change.**

- Rewrite the abstract sentence: "Where both methods give certified values, at three sizes
  and different settings, the few-constraint value is 0.02% to 1.4% higher; this does not
  measure the gap between the two relaxations."
- Add a column to Tables 2 and 3, or a sentence in Section 8.6, giving the size of the
  certifier's correction for each reported value.
- State the constraint count of the 3,376.67 run.

### 3.7 The 88% design figure needs its qualifiers in the abstract, and Table 3's ratio mixes operators

**Where.** Abstract: "at 3 wavelengths a binary design reaches 88% of the per-pixel bound."

**What is wrong.**

- Section 6 shows that the 3 λ design is a single-frequency resonance with Q = 53,200, tuned
  to the λ/40 grid. On λ/120 its resonance moves by 290 linewidths, and at the original
  frequency η falls to about 1. The abstract carries none of this.
- Readers in this area will immediately set 88% beside Chao's "factor of two" and Shaker's
  2.9×. Section 6 says that comparison is not head-to-head. The abstract invites it anyway.
- The denominator 687.16 has one checker. It is one of the four dense-form bundles that the
  floating-point model check does not cover (Section 3.2). Using the model-checked
  few-constraint value 695.68 gives 87%, so the claim survives. The paper should say so.
- For 4 to 10 λ, Table 3 divides a design scored on the default absorbing layer by a bound
  certified on the ln R = −30 layer. At 10 λ the default operator is not passive (Section
  8.1). Section 8.1 says the designs were re-scored on the other operator, but Tables 3 and 7
  do not use those numbers.

**Smallest change.**

- Abstract: "at 3 wavelengths a binary design on the λ/40 grid reaches 88% of the per-pixel
  bound at a single frequency."
- In Tables 3 and 7, score every design on the same file as the bound it is divided by. The
  values exist (Section 8.1).
- Add to the Table 3 caption: "The 3 λ ratio against the model-checked few-constraint value
  is 87%."

### 3.8 A transcription error changes the dense-solver exponent and the agreement with Dalklint et al.

**Where.** Section 5.2: "A later version was timed and not run to completion, at 3.6 seconds
per iteration at 3 λ and 18.5 at 4 λ … on those timings the growth from 3 to 4 λ is about
the power 2.9, close to the cubic growth Dalklint et al. estimate [8]."

**What is wrong.** `docs/cost-to-frontier.md` section 1(b) gives the round-4 dense timings as
2.35 s per iteration at 3 λ and 18.5 s at 4 λ. The value 3.6 s per iteration at 3 λ in the
same document belongs to the few-constraint method (section 1(c)). On 2.35 and 18.5, the
exponent is ln(7.87)/ln(1.78) ≈ 3.6. The summary table in the same document says "3.6 from
3λ to 4λ". The 3 λ and 4 λ timings also come from different GPUs (H100 and H200).

**Smallest change.** Correct the numbers and the exponent to about 3.6. Note the hardware
change. Delete "close to the cubic growth Dalklint et al. estimate", or replace it with
"steeper than the cubic growth Dalklint et al. estimate".

### 3.9 Figure 6 and Table 6 mix quantities that the reader will compare directly

**Where.** Figure 6 and its caption. Table 6. Abstract: "A few-constraint method on the same
GPU".

**What is wrong.**

- At 5 and 6 λ the few-constraint line in Figure 6 is drawn only from low-loss runs stopped
  by a time limit. At 3, 4 and 7 λ it blends two losses. The visible crossing of the two lines
  near 6 λ is therefore set by arbitrary time limits. The caption warns about this, but the
  figure still draws one line.
- The 10 λ per-pixel triangle is labelled "Ran; certified only as a blend". Its $24 is the
  cost of a solve whose multipliers were refused. The blend also needed a few-constraint
  solve, whose cost is not in that point.
- The "largest published case" line sits on a cost axis. No published cost exists at 6 λ.
  The one published timing, 3,751 s at 4 λ on unstated hardware (`g5b-princeton-reference.md`),
  is not shown.
- In Table 6, the few-constraint 7 λ cell at Im χ = 10⁻² is a 78,961-pixel run, which is the
  axis family (`paper/data/costs.json`). The 3, 4 and 10 λ cells in that column are offset
  family. The caption mentions only that the per-pixel column is on the axis family.
- The 10 λ low-loss cell ($9.43) includes a 6,112 s solve on a layer the proof refused
  (`costs.json` caveat). The note says only "two solves, one on each grading", which reads as
  two successful solves.
- The abstract's "on the same GPU" is wrong for the 10 λ run at Im χ = 10⁻². That run used
  the second provider's card at about twice the price (Section 5.1).

**Smallest change.**

- In Figure 6, plot the few-constraint runs at Im χ = 10⁻² and 10⁻⁴ as separate series, with
  the time-limited ones marked.
- Move the "largest published case" line to Figures 3 and 4 only.
- In Table 6, flag the 7 λ few-constraint cell as axis family. Rewrite the 10 λ note as "the
  first solve, 6,112 s, was on a layer the proof refused; the second, 2,400 s, warm-started
  from it."
- In the abstract, change "on the same GPU" to "on one GPU".

### 3.10 Section 8 states the shift and the relaxation too loosely for an SDP reader

**(a)** Section 8.2: "The interior-point solvers add a small multiple δ of the identity to the
constant term of F, which keeps the iterates away from the boundary of the cone and loosens
the bound".

- Read literally, adding δI to F's constant term relaxes the dual constraint.
- A relaxed constraint would make the solver's multipliers infeasible for the unshifted
  problem, and it would tighten the bound. It would not loosen it.
- The intended meaning must be that the solver requires F(y) ⪰ δI.

Fix: "The interior-point solvers require F(y) ⪰ δI in place of F(y) ⪰ 0. This keeps the
iterates inside the cone and raises the bound by about δ·tr X*, where X* is the primal
solution."

**(b)** Section 8.2 has no displayed objective, no primal SDP and no dual. The reader has to
infer the following:

- the form of η as a quadratic in (P, s);
- the matrices A_j of the pixel constraints;
- how F(y) is assembled;
- why "the bound is an affine function of the multiplier on the amplitude row".

For an Optics Express or PR Applied reader in this subfield, two displayed equations are
expected: the homogenized QCQP and the dual. Fix: add them.

**(c)** Section 8.6: "Where both programs prove a bound without a correction they print the
same number to the last digit." The printed number is the objective at fixed multipliers. Two
correct evaluations must agree, so this is not evidence of independence. The independent part
is the matrix test. Fix: "Both programs evaluate the same objective at the same multipliers
and agree to the last digit. The independent part of the second check is the proof of the
matrix condition."

**(d)** Section 8.6 lists the trust base. It omits that the error analysis assumes
round-to-nearest with no FMA contraction and no fast-math. The certifier README states both.
Fix: add "compiled without fused multiply-add contraction or fast-math" to the trust base.

**(e)** Section 5.4: "If the factorization grows as the cube and the rest of the iteration
grows at the measured rate". The measured rate in Section 5.2 is a total-time exponent, which
includes iteration-count growth. The model needs the per-iteration rate. Fix: use the
per-iteration exponent from objection 3.1.

**(f)** Section 5.4: "The few-constraint method has no cubic term." This holds at a fixed
constraint count. Memory grows as N·k (Section 8.5). The tightness of the method depends on k
growing with N, as Section 4.4 shows. Fix: "At a fixed constraint count the few-constraint
method has no cubic term; its memory grows as the pixel count times the constraint count."

### 3.11 Figures disagree with their tables or captions in small ways

- **Figure 4.** The 1 λ design is drawn as a filled "Best binary design" marker. Table 3 says
  "The 1 λ design comes from the earlier filtered search", and the caption says open green
  markers are that search. Draw it open, or explain it.
- **Figure 7.** The seeded point at 2 λ is 56%, which includes the extra release-and-refix
  cycles. The blank-start line beside it is the four steps alone. The text compares with the
  four-step 101.7 (50%), so the figure overstates the effect of the start at 2 λ. Plot 50%,
  or mark the 56% point as using extra cycles.
- **Figure 2.** The few-constraint box says "hundreds of multipliers". The method has hundreds
  of constraints and is converted to 2N + 1 multipliers before the proof (Section 8.5). Fix:
  "hundreds of constraints".
- **Figure 3.** The 10 λ blend is drawn in the per-pixel blue. Section 4.2 says the blend is
  not a per-pixel result. Use a neutral colour.
- **Figure 8.** At 2% fill, the 10 λ panel is downsampled, and single pixels may not render.
  State the rendering resolution, or enlarge the panel.

### 3.12 The only published timing is omitted from a paper about cost

**Where.** Section 4.3 cites Chao et al. Fig. 5 for its bound values. Section 5 gives no
published time for comparison, apart from Gertler's under three hours and Morrison's
CPU-hours.

**What is wrong.** Fig. 5 of Chao et al. gives about 3,751 s for their method at 4 λ, on
unstated hardware and apparently on a different instance (`g5b-princeton-reference.md`). A
paper that measures cost "against what the field has said and done" should state the one
number the benchmark's authors give, with its caveats. Omitting it looks selective, whichever
way the comparison falls.

**Smallest change.** Add one sentence to Section 5.1: "Chao et al. report about an hour for
their method at 4 λ with 10 constraints, on hardware they do not state and on an instance
that differs from ours (Section 4.3); we do not compare the two times."

## 4. Sentence-level problems

1. Abstract: "A 2026 tutorial names cost as the first of three obstacles". The tutorial's
   word is "scale". Rewrite: "A 2026 tutorial names scale as the first of three open
   challenges".
2. Abstract: "computes the per-pixel bound for a 78,961-pixel square in 67 minutes". This is
   the δ = 2 × 10⁻⁸ value 43.623, and a value 1.25% lower exists. Rewrite: "computes a
   certified per-pixel bound for a 78,961-pixel square in 67 minutes".
3. Abstract and Section 4.3: "the per-pixel bound is proven to 3 wavelengths". A bound is
   proven, but a size is reached. Rewrite: "per-pixel bounds are certified up to 3
   wavelengths".
4. Section 3.1: "Up to 7 λ the proof absorbs the difference." Rewrite: "Up to 7 λ the
   certifier still succeeds, because its margin exceeds the asymmetry."
5. Section 3.2: "one dense matrix with two rows per pixel". Experts call this the Schur
   complement or normal-equations matrix. Rewrite: "one dense Schur-complement matrix with a
   row for each multiplier, two per pixel".
6. Section 3.2: "Or it raises one multiplier slightly". At 10 λ the raise was 1.01%. Rewrite:
   "Or it raises the amplitude multiplier, proves the result at the new point and reports that
   looser bound; Section 8.6 gives the size of each raise."
7. Section 4.4: "The constraint count matters more than any of this." This states a ranking
   that the data do not establish. Rewrite: "The constraint count also matters."
8. Section 4.5: "The certifier is not a formality." This is rhetoric. Delete it. The next
   sentence carries the point.
9. Section 4.5: "the best certified bound on that problem is 0.979 … certify 0.9787". The
   first value is lower than it looks. Give both to four places (0.9786 and 0.9787), or
   delete the first (see objection 3.3).
10. Section 6: "So at those sizes the best binary structure on this grid lies within 13% and
    17% of the bound." This mixes "bound exceeds design by 13%" with "design is within 12% of
    bound". Rewrite: "So at 3 λ the best binary design on this grid has η between 88% and
    100% of the bound, and at 4 λ between 85% and 100%."
11. Section 6: "At this loss the bound mostly measures the highest quality factor the region
    can support". No evidence is given for this. Rewrite: "At this loss we expect the bound
    to be set mainly by the highest quality factor the region can support."
12. Section 8.7: "About 26 back numbers in this paper". Bundles are countable, and 26 is also
    the count of bundles with two checkers, which invites confusion. Rewrite: "N of them back
    numbers in this paper" with the exact count, and list them in the release.
13. Section 5.1: "And by 2026-11-11 the whole project … had spent about \$505". Dates and
    project totals belong in the acknowledgements or the methods. Move it to Section 8.9.
14. Section 2: "In our reading their clique decomposition benefits from the lens being thin."
    Rewrite: "Their clique decomposition is favoured by the thin lens: the cliques stay small
    across its thickness." Then cite the clique size if Gertler et al. give one.
15. Section 4.2: "The second was stopped at iteration 47 on the same path." "On the same path"
    is unclear. Rewrite: "The second, a repeat run, was stopped at iteration 47 after
    following the first run's iterates."

## 5. Structure

- **Two sections are missing for an outside reader.**
  - A table of instances. The paper uses two families, two losses, two absorbing-layer
    gradings and two grids. For each instance, the table should give pixel count, family,
    loss, layer and which tables use it. Half the caveats in Tables 3, 4 and 6 would collapse
    into it.
  - A displayed formulation in Section 8.2 (objection 3.10b).
- **The 10 λ per-pixel failure is told five times**, in Sections 4.2, 4.5, 5.1, 5.4 and 7.
  Tell it once, in Section 4.2. Elsewhere, refer to Section 4.2.
- **The "0.02% to 1.4%" sentence appears three times**, in the abstract, Section 4.4 and
  Section 7. Its caveat appears only in Section 4.4.
- **Section 3.2 is two things.** It holds four changes and also a statement of what is
  proven. Split "What is proven, and what is not" into its own Section 3.3. It is the paper's
  most important framing for a sceptical reader.
- **Section 4.6 (grid sensitivity) is about link 1 of Section 3.2,** and it is the main
  limit on physical meaning. It sits better directly after Section 3.3, or at the head of
  Section 7.
- **Section 5.2's dense-versus-sparse comparisons are methods detail.** The paragraphs "With
  and without symmetry" and "GPU against CPU" can move to Sections 8.3 and 8.4, with one
  summary sentence left in Section 5.2.
- **Section 6 is long relative to the paper's claim.** It is also the most likely part to be
  over-read. Keep the table, the seeded-versus-blank result and the "These designs are not
  devices" paragraph. Shorten the rest.
- **The abstract's "stop near ten thousand unknowns" needs a home in Section 2** (objection
  3.4b).

## 6. Is it ready for an outside physicist?

No, but it is close.

The results are real, carefully hedged in the body, and backed by an evidence trail that
few papers in this area have. The problems are in the framing, where the abstract and
headings say more than the body. Three things must change first.

1. Rewrite the abstract so that the asymptotic cubic cost, the mirror symmetry and the
   higher loss of the 78,961-pixel result sit beside the 1.4 exponent and the 88% design.
   Report the per-iteration exponent.
2. Remove the Stanford mode-converter value from Section 4.5. Narrow "No reported value is
   checked as a bound" and "stop near ten thousand unknowns" to what the evidence shows.
   Stop calling an instance the published curve does not describe "the benchmark itself".
3. Fix the dense-solver timing error. Give Morrison's size in pixels or this paper's in
   lifted variables. Ideally add one CPU run of an established chordal solver on a small axis
   instance, so that a reader can see what the GPU code adds.

A physicist in the Miller, Rodriguez or Johnson groups would raise each of these within the
first page or two.
