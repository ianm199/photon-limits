# Referee report: "Scaling 2D photonic limits" (working draft, 2026-11-22)

Reviewer role: a referee for Optics Express or Physical Review Applied who works on computational
bounds (QCQP duality, Shor relaxations, LDOS bounds, interior-point methods). I read the draft,
all nine figures, `paper/claims.md`, and the repo documents that the claims cite:
`docs/cost-to-frontier.md`, `docs/correctness-audit.md`, `docs/g1-formulation-questions.md`,
`docs/g5b-princeton-reference.md`, `docs/low-loss-designs-2026-11-11.md`,
`docs/10lambda-negative-eigs-2026-11-09.md`, `docs/bundle-table.md`, `bundles/README.md`,
`certifier/README.md`, `verify2/README.md` and `paper/data/*.json`. I ran nothing heavy. I re-fit
the solve-time exponent from `paper/data/costs.json` with awk.

## 1. Summary

The paper computes Shor-relaxation (one constraint per pixel) upper bounds on the LDOS enhancement
of a 2D line source beside a square of binary pixels, up to 78,961 pixels on one GPU, and a
generalized-constraint-descent (GCD) variant up to 160,000 pixels. Every reported value is
re-proven by a separate rounding-error-aware certifier for the discrete instance file. The paper
also prices larger runs, and shows binary designs that reach 52% to 88% of the bound at the
benchmark's low loss.

## 2. Recommendation: major revision

The core result is real and useful. Certified per-pixel bounds at 79k pixels, with a certifier
whose guarantee is stated precisely, are a step beyond anything I know in this literature. Three
problems keep the draft from being publishable as written.

1. **The cost and scaling story outruns the evidence.** Figure 6 and Section 5.2 compare a
   measured pre-asymptotic exponent with an asymptotic worst-case bound for a different class of
   solver. The paper's own Section 5.4 shows the same cubic Schur term. The words "routine" and
   "a matter of renting a larger machine" sit beside a 10 λ per-pixel run that never certified
   cleanly. They also sit beside a 14 λ run that has never been attempted.
2. **The proof language is broader than what is proven.** The certifier proves a bound for a
   binary64 instance file. The links from Maxwell's equations to that file are a finite-difference
   model, a PML, an emitter convention and floating-point data. Those links carry errors of 1% to
   100% at low loss, and the text mostly leaves them out of the claims. The comparisons with the
   Princeton benchmark rest on an instance match that the draft itself marks unresolved.
3. **The comparisons with other groups are not yet fair or complete.** Table 1 assigns "walls" the
   authors did not claim. The Stanford item in Section 4.5 is imprecise and leaves out the larger
   issue the repo documents. The Princeton timing statement contradicts the project's own reading
   of that paper. Several internal inconsistencies remain between the abstract, tables and Section
   7.

## 3. Major objections, most serious first

### 3.1 "Proof" and "certified" are stated for the physics; they hold for a file

**Text.** Abstract: "Every reported bound is backed by a proof, with rounding errors bounded, that a
separate program checks." Section 3.2: "proves positive semidefiniteness in arithmetic where every
rounding error is bounded." Abstract: "at these sizes the bounds are close to what can be built."

**What is wrong.** `certifier/README.md` states the guarantee exactly. F(y′) is PSD in exact
arithmetic "on the binary64 instance", with the PML arrays, incident field, ρ_vac and χ read as
data. That is a bound on the discrete model the file encodes. The paper says this only in Section
7 ("none is a statement about the continuum") and Section 4.6. It never says what ties the file to
the physics. Section 8.7 says a separate script "ties each problem file to the physics", but that
script is a floating-point consistency check against the authors' own builder. It also does not
run on every bundle. `docs/bundle-table.md` lists "Spec check: n/a (no sparse spec)" for six
bundles. One of them is `ldos-L3-imchi4-lowloss` (687.16). That value carries the 88% design claim
and the 1.39% row of Table 4. The dense-G bundles define the instance by a 3.3 GB Green's matrix
computed by sparse LU in floating point. `bundles/README.md` notes that a rebuild "differs in the
15th digit" on another CPU.

The modeling errors are orders of magnitude larger than the proof error (about 1e-12):

- At 1 λ and Im χ = 1e-4, moving the emitter by one cell moves the bound from 4.57 to 5.38 or
  3.97. That is ±15%. The paper states this in Section 4.6.
- `docs/correctness-audit.md` measures a fixed low-loss design changing by 3% from λ/40 to λ/320.
- At λ/120 the 2 λ and 3 λ low-loss designs shift resonance by 0.55%. That is 80 and 290
  linewidths, and at the target frequency η falls to about 1. The source is
  `docs/low-loss-designs-2026-11-11.md`, section "The same masks on a grid three times finer".
- The default PML is not passive at 10 λ and Im χ = 1e-4. Nothing reports whether the other
  instances were checked for passivity.
- Grid refinement (Table 5) is at Im χ = 1e-2 only and stops at 2 λ. The low-loss regime, where the
  resonances are sharp, is untested.

**Why an expert objects.** In this field a "bound" is read as a statement about a physical
structure class. DTU writes that their bounds "are only guaranteed to be valid for said mesh
resolutions" (2410.20375, Sec. 6.1.1). This paper should be at least as explicit, because its
selling point is rigor.

**Smallest fix.**

- Say "a proven bound on the discrete λ/40 model" in the abstract and at first use in Section 3.
- Add a short "What is proven" paragraph to Section 3.2. It should list three links:
  1. Physics to discrete model: unproven; the size of this error is Section 4.6.
  2. Discrete model to file: a floating-point check, run on N of 44 bundles.
  3. File to bound: proven, under the trusted base of `certifier/README.md`.
- State which headline values lack the spec check (687.16, and the dense 205.12 and 20.69).
- In Section 4.6, state that the low-loss grid dependence is untested. Give the λ/120 at-f = 1
  result for the designs.
- Report a passivity check for every instance. If it was not recorded, it is a cheap CPU
  eigenvalue count per instance (needs compute, CPU only).

### 3.2 The exponent comparison in Figure 6 and Section 5.2 is not like for like

**Text.** "At the measured rate, doubling the pixel count multiplies the time by about three, where
a standard solver's time would multiply by eleven to sixteen." Figure 6 shows a "pixels^3.5 to
pixels^4" wedge drawn from the 2 λ point.

**What is wrong.**

- The comparison is pre-asymptotic. The sparse IPM is a standard primal-dual IPM with chordal
  completion (the SDPA-C approach of [21–24]). Its per-iteration cost holds a dense Schur Cholesky
  in m = 2N + 1 rows, which is O(N³). Section 5.4 says so. The measured 1.4 holds only while that
  term is a small share of the iteration.
- The local slopes from `costs.json` already rise. From 2→3→4→5→6→7→10 λ they are 1.07, 1.56,
  1.54, 1.43, 1.79 and 1.94. My fit over 2–6 λ gives 1.38 ± 0.06. Over all seven runs it gives
  1.52 ± 0.07. "Doubling multiplies time by three" is already false at the top of the range, where
  the local slope gives ×3.8.
- The wedge is an asymptotic worst-case figure for dense IPMs, quoted from a tutorial. It is not a
  measurement. DTU measured about n³ for MOSEK on their problem ("We estimated the time dependency
  to scale with ∼ n^3", 2410.20375, Sec. 6.1.1). The paper's own dense GPU IPM ran 1 λ to 4 λ
  in 9.1 s, 74 s, 1,175 s and 7,768 s (`docs/cost-to-frontier.md` section 1(b)). That run is the
  honest "standard solver" curve.

**Fix.**

- Replace the wedge with the measured dense-IPM times.
- Give the fitted exponents with standard errors and the local slopes.
- Delete the "three versus eleven to sixteen" sentence, or restrict it to "over 6,561 to 58,081
  pixels" and add that the asymptotic per-iteration cost is cubic.
- Abstract: change "grows as the pixel count to the power 1.4 to 1.6 over the sizes we ran" to
  give the range and say the exponent rises with size.

### 3.3 "Routine", "a matter of renting a larger machine", and the cost projections

**Text.** Section 5.4: "Up to 10 λ in two dimensions, a bound of this kind now costs dollars and is
a routine computation. From 10 to 20 λ it is a matter of renting a larger machine." Section 5.3:
"Per-pixel bound at 14 λ … \$110 to \$175." Figure 7 shows per-pixel diamonds at 30 λ and 40 λ with
error bars.

**What is wrong.**

- **The per-pixel route did not produce a clean certified value at 10 λ.** Two full runs (ε 1e-10
  and ε 1e-8) were refused. The value exists only as a 96/4 blend with GCD multipliers, after a
  diagnosis that took a day. `docs/cost-to-frontier.md` records the 10 λ per-pixel attempt at \$34
  with probes, plus \$23.74 for the stopped rerun. Table 6 lists "4.4 h, about \$24".
- **The 14 λ probe never ran.** Host RAM blocked it, and no 2× B200 pod was in stock
  (`docs/cost-to-frontier.md` 2(a)). The same document puts confidence 0.15 on the "money problem"
  claim as written, and 0.55 on a restricted version.
- **Low-loss certification has a known precision wall** between 7 λ and 10 λ (same document,
  section 3). The paper notes this only in Section 7.
- **The 30 λ and 40 λ per-pixel figures leave out memory and communication.** At 40 λ the lower
  triangle of the Schur matrix is about 26 TB (m ≈ 2.56 M). The "\$14,000 to \$33,000" is a flop
  count at single-GPU speed with a constant iteration count. It is drawn in Figure 7 with error
  bars, as if measured.
- **Few-constraint memory limits are left out at 40 λ.** At 1.1–1.2 kB per pixel per constraint, 40
  λ leaves room for roughly 25 to 60 constraints. That is near Princeton's 10, and tightness there
  is unknown.
- **Figure 7 prices the solve only.** For a paper whose contribution is proofs, the proof is part of
  the bound. Section 5.3 projects the 20 λ proof at "1.5 to 10 hours on a CPU machine". Section
  8.9 still says "proofs are extra and small".

**Fix.**

- Delete "routine" and "a matter of renting a larger machine". Replace them with what was shown:
  "per-pixel bounds certified cleanly to 7 λ; at 10 λ only a blended dual certified; 14 λ is
  priced and has never been attempted."
- Report the total spend, failed runs included. The ledger has \$300.78 by 2026-11-08 and about
  \$505 by 2026-11-11. Report the cost per certified headline value including failures.
- Add the proof cost to Figure 7.
- Drop the 30 λ and 40 λ per-pixel diamonds, or present them as an order-of-magnitude text
  estimate with the memory figure.

### 3.4 "Within 1.4%" is a lower bound on the gap; Table 4 mixes unlike pairs

**Text.** Abstract: "stays within 1.4% of the per-pixel bound where both ran." Table 4, and Section
4.4: "The gap grows with size."

**What is wrong.**

- **Every certified per-pixel value is an upper bound on the per-pixel SDP optimum P\*.** The gap
  F/P\* − 1 is therefore at least F/P_cert − 1. "Within" needs a lower bound on P\*. The only
  source of one is the solver's primal objective, which is not certified. The draft never reports
  it.
- **The certified per-pixel value depends on the solver's ε at the level of the gaps being
  measured.** At 7 λ, ε = 2e-8 certifies 43.623 and ε = 1e-10 certifies 43.083, a difference of
  1.25%. The 43.623 value, the one with two checkers, lies above the GCD value 43.425. At 3 λ and
  low loss, ε = 1.5e-8 certified 36,107 against 687.16 at ε = 3e-12 (`docs/cost-to-frontier.md`
  section 3). Section 8.2 says the shift "costs a known small amount in the bound" and never gives
  the amount.
- **The 10 λ row is the blended dual.** Section 4.2 says "do not count it as a per-pixel result",
  yet Table 4 puts it in the "Per-pixel" column, and the abstract's 1.4% rests on it. The blend
  holds 4% GCD multipliers, so it is not an independent reference for GCD.
- **The rows differ in loss, family and constraint count.** The constraint count k is about 600
  at 10 λ, 1,022 at 7 λ and 1,500 at 3 λ, and is not stated at 4 λ. The largest gap is at the
  smallest size, 3 λ, at low loss. "Grows with size" is confounded with loss and k.
- **The 3 λ few-constraint value disagrees with Table 3.** Table 4 gives 696.74. Table 3 gives
  695.68. The first is on the default PML and the second on the regraded one, and nothing says so.

**Fix.**

- Add columns to Table 4 for loss, family, k, ε, the solver primal value and the certified value.
- Say that the gap is measured against the solver's primal value and is not proven. Or state it as
  "at least X%" from certified data alone.
- Move the 10 λ blend out of the per-pixel column.
- Delete "The gap grows with size". Restate the abstract.
- Report ∂bound/∂ε for each per-pixel headline value. The repo has 2.7e7 per unit ε at 7 λ and
  7.6e10 at 4 λ low loss.

### 3.5 The benchmark comparison rests on an unconfirmed instance

**Text.** Section 4.2: "This is the benchmark's problem at 2.8 times the pixels of its largest
published case, with the same grid and loss." Section 4.3: "From 2 to 6 λ our bounds sit 6% to 13%
below our readings of the published curve. That is the expected direction, since more constraints
give a lower bound." Figures 5 and 7 carry the label "published work stops here".

**What is wrong.**

- **The instance is not yet shown to match.** Section 3.1 flags the emitter reference point as
  **[HOLD]**. At 1 λ the published point lies below the per-pixel optimum, which is impossible on a
  matched instance. Half a cell of emitter distance is worth about 7% at 1 λ
  (`docs/correctness-audit.md`, follow-up 2, correction of 2026-11-10). That is the same size as the
  6–13% offset attributed to "more constraints".
- **The paper reads only Fig. 2a of the published paper.** Its Fig. 5 (App. B.4) gives GCD bounds of
  864 to 1,052 at 4 λ, per `docs/g5b-princeton-reference.md`. The 864 is below this paper's own 4 λ
  binary design (995). So the published figures do not share one instance. A reader who knows the
  paper will ask why the draft uses one figure and is silent on the other.
- **The Table 1 timing statement may be wrong.** Table 1 says of Princeton: "no run time or hardware
  is reported." `docs/g5b-princeton-reference.md` decodes App. B.4 Fig. 5 as a GCD time of 3,751 s
  at 4 λ, with hardware unstated. `claims.md` A7 says no wall-clock time is given. One of the two
  project documents is wrong. If the figure is a timing, the Table 1 statement is wrong and unfair
  to the authors.
- **"Published work stops here" reads as a limit the authors hit.** They reported no limit at 6 λ.

**Fix.**

- Resolve the [HOLD] with the authors before submission, or present the Princeton comparison
  qualitatively ("consistent with fewer constraints, or with a different emitter convention").
- Mention the Fig. 5 values.
- Correct the timing statement after checking the PDF.
- Replace "published work stops here" with "largest published case".
- In Section 4.2, write "the benchmark's geometry as built by its public code".

### 3.6 The Stanford mode-converter item and the Table 1 "wall" column

**Text.** Table 1: Stanford's wall is "Accuracy: see Section 4.5". Section 4.5: "A published bound
of 0.981 for a small mode converter [7] becomes 0.979 when the same program is run to convergence,
and our certified values for that problem agree with 0.979." Also: "An open-source GPU solver
reported success on that problem, and its multipliers certify only 83.85."

**What is wrong.**

- **The change is in the safe direction.** 0.981 sits above the converged 0.979, so the published
  number is loose by 0.2%. It is not invalid. Calling it a "wall", or an example of the certifier
  "changing a result", overstates it.
- **The sentence leaves out what the certifier actually showed.** SCS's own dual at its default
  tolerance certifies only to 1.52, above the trivial bound of 1
  (`docs/g1-formulation-questions.md`). That fact is the certifier's real contribution here, and
  the sentence does not say it.
- **The sentence also leaves out the larger issue.** The repo documents a factor-of-2 error in the
  excitation term of PhysicalBounds.jl. The Stanford design violates 196 of the 800 coded
  constraints, so the coded SDP "is not a relaxation of the physics". The figure of merit is also
  a weighted purity: the design scores 0.966 weighted and 0.860 unweighted. "Our certified values
  for that problem agree with 0.979" therefore certifies the coded SDP. The corrected formulation
  certifies 0.97864 (`modeconv-60x96`), and 0.97707 with the per-pixel phase equality. As written,
  the sentence is ambiguous at best.
- **The GPU solver goes unnamed and its tuned run goes unreported.** The solver is cuLoRADS at
  default settings. With `--phase2Tol 1e-10` and a dual rescale it certifies 0.978666
  (`docs/gpu-engineering-notes.md`). Leaving that out is unfair to its developers.

**Fix.**

- Remove "Accuracy" from Table 1. Use the column for each work's largest case and what the authors
  themselves say limits them, or drop the column.
- Either give the full mode-converter chain precisely, after the authors have seen it, or remove
  the item until they reply.
- Name cuLoRADS and state the tuned result.

### 3.7 Design claims are too strong

**Text.** Abstract: "so at these sizes the bounds are close to what can be built on the grid."
Section 6: "the relaxation is within about 15% of the best binary structure at those sizes." Also:
"The search that works has four steps."

**What is wrong.**

- **"Close" overstates the size of the gaps.** 52% at 10 λ is a factor of 1.9. That is the same
  "within a factor of two" the paper reports for Chao et al.'s grey designs.
- **"Within about 15%" understates 4 λ.** At 3 λ the bound exceeds the design by 13%. At 4 λ it
  exceeds it by 17% (1/0.852).
- **"Built" implies fabrication.** The designs have one-pixel (λ/40) features. At 7 λ and 10 λ
  they fill 4% and 2% of the square, mostly as isolated pixels (Figure 9). Their Q is 16,600 to
  72,000 (`docs/low-loss-designs`). At λ/120 they detune by 80 to 290 linewidths. The repo's own
  note says they "are not fabrication-ready" and "do not yet answer 'what device should be built'".
- **The best 2 λ design came from a different procedure.** Its value, 114.65, came from Codex
  "release and re-fix" cycles plus a crossover of two designs. The four-step pipeline reached
  101.7.
- **The 4–10 λ searches were stopped before convergence.** They stopped on time limits, from 5 λ
  up on a 14,000 to 22,000 pixel subset. Above 3 λ they were scored by one solver that shares its
  operator assembly with the optimizer.
- **The Shaker comparison assumes the same instance.** The draft writes "Shaker et al. report a
  design 2.9 times below the bound on the 3 λ benchmark". The claims ledger says their geometry is
  "similar … not stated to be identical". Their design may carry interface or feature constraints
  that this paper's designs lack. Placed before "Our first searches … did far worse … The search
  that works", the sentence reads as a head-to-head win.

**Fix.**

- Abstract: "binary designs on the λ/40 grid reach 52% to 88% of the bound; at 3 λ the bound is
  within 13% of a binary design."
- Add a design table with Q, fill fraction, loss split, the procedure used, whether the search
  converged, and the λ/120 value at f = 1 and at the peak.
- State the 2 λ provenance.
- Add "the instances may differ" to the Shaker and Chao sentences.

### 3.8 Statements about the checkers contradict each other

**Text and conflicts.**

- Section 7: "Past 7 λ no bound here has a second independent checker." Section 4.2: "56.403 at
  Im χ = 10⁻² with both checkers" at 10 λ. These contradict each other. `claims.md` B6 sides with
  Section 4.2.
- Section 3.2: "There are 44 bundles, and 22 of them record both checkers." Many of the 22 are
  small or superseded instances: 0.5–2.5 λ, 7 λ ε 1e-4 and 1e-5, 10 λ ε 3e-4. Among headline
  values, the second checker covers 0.5, 1 and 4 λ of Table 2, 0.5–2 λ of Table 3, and 56.403.
  It refuses the sharpest 7 λ value, all low-loss GCD values, and the 10 λ blend.
- Section 8.6: "It agrees with the certifier digit for digit wherever both run."
  `modeconv-60x96-published-code` differs by 5.75e-7, because the two checkers use different
  correction margins.
- **Independence.** The second checker reads the same spec format and was written from the same
  mathematical definition (`docs/sparse-certificate.md` and the formulas in the certifier README).
  A mistake in the instance definition, such as a sign in the objective row, would be common to
  both. "How this work was produced" is blank. If both checkers were written by AI agents in this
  project, that bears on how independent they are and must be disclosed.
- The certifier build differs across bundles (5ef66954, 82cb6753, c4ee1d2b). The paper does not
  say so.

**Fix.**

- Fix Section 7.
- Replace "22 of 44" with a per-headline-value table: checkers, σ, proof-error bound, and the
  certifier build.
- State the trusted base in the text, and the common-mode limit of the second checker.
- Write the provenance section.

### 3.9 Statistical support is thin and partly unstated

- **The time exponent** comes from 5 to 7 runs at three code versions and two GPU types, with
  iteration counts of 54, 58 and 65. The paper says "We have not repeated them at one version".
  That is honest, but the abstract still quotes "1.4 to 1.6" with no uncertainty. Give standard
  errors (see 3.2). A clean timing pass at one code version needs compute.
- **"Starting from the bound's solution is worth a factor of 1.5 to 3.2 at every size"** rests on
  one to three runs per cell. Several blank-start runs stopped on time limits and were still
  climbing (`docs/low-loss-designs`, confidence table: 80%). Say "in single runs, with the blank
  starts stopped at the same time limit".
- **"The fixing schedule cannot be cut short: … cost 8% of η at 3 λ."** The 3 λ stopped-early runs
  were "still climbing at a 55-minute limit". So 8% is an upper estimate.

### 3.10 Table 1 and Section 2 are selective, and one premise contradicts the paper's own data

**What is wrong.**

- **The selection leaves out works a referee would expect.** Table 1 omits Angeris, Vučković and
  Boyd 2019 [2] and the 2021 Opt. Express follow-up. Both use one multiplier per pixel, on a weaker
  relaxation, at up to 63,001 variables (`docs/audit-dossier.md`). It also omits Kuang and Miller
  2020 [3] and the Molesky/Chao T-operator papers [4, 5]. The abstract's "published bounds that keep
  one constraint per pixel stop near ten thousand unknowns" needs "on the Shor relaxation" and a
  reason for each exclusion.
- **The QCQP-duality antenna literature is missing.** Gustafsson, Capek, Jelinek, Schab and
  co-workers (e.g. "Upper bounds on absorption and scattering", New J. Phys. 2020) are not cited.
- **The size units differ across rows.** "Pixels or unknowns" mixes design pixels (this work and
  Princeton), design variables (DTU) and operator rows of a 100 λ × 0.06 λ lens (Yale). "About nine
  times the largest per-pixel bound in Table 1" compares 78,961 square pixels with 8,400 operator
  rows of a different device. Drop the multiplier, or state it as a pixel count with that caveat.
- **One premise contradicts the paper's own data.** Section 2 says "Dense interior-point methods
  run out of time and memory near a few thousand unknowns". The paper's own dense HKM IPM reached
  25,600 pixels on one 141 GB GPU in 2.2 h. Say so. The finding is interesting, and it weakens the
  "wall" framing.
- **The "wall" column attributes limits the authors did not claim.** It assigns Princeton "Tightness
  is traded for size" and Morrison "no value is reported as a bound". Rename it, for example to
  "limit stated by the authors", and fill it only with their own words.

### 3.11 The figure of merit at Im χ = 1e-4 needs context

Single-frequency LDOS at Im χ = 1e-4 is dominated by the attainable Q. The designs sit at Q of
50,000 to 70,000. The bound mainly measures how much loss-limited Q a region can hold. An expert
will expect the paper to say this, and to cite the bandwidth-averaged formulations: Liang and
Johnson, Opt. Express 21, 30812 (2013); Shim, Chung and Miller, PRX 9, 011043 (2019); and the
finite-bandwidth Purcell bounds of the Rodriguez group. Section 6 says "the resonances are about
0.05% wide in frequency". That corresponds to Q of about 2,000, which is inconsistent with the Q
of 16,600 to 72,000 in `docs/low-loss-designs`. Report Q, and fix the width.

λ/40 in vacuum is about 16 cells per wavelength in the material (n ≈ 2.45). For resonators with
Q near 10⁴ to 10⁵ that is coarse, and the 0.55% shift at λ/120 shows it. This strengthens 3.1.

### 3.12 Moderate-loss ladder: designs from a weaker search, and a widening gap

Table 2's designs come from "a density search of a few starts per size". Per `reference.json` this
is the 2026-11-10 search, not the Section 6 pipeline. Figure 4 plots a 10 λ design (31.1) that is
missing from Table 2. The bound grows about linearly (about 5 per λ) while the designs flatten:
29.2 at 7 λ and 31.1 at 10 λ, which is 56% of the 10 λ blend. Either the relaxation loosens with L
or the search weakens. This bears directly on what the scaling buys, and the paper does not
discuss it.

**Fix.** Add the 10 λ row. State the search used. Add one paragraph on the widening gap. Running
the Section 6 pipeline at Im χ = 1e-2 needs compute (CPU, about \$15).

### 3.13 The headline 7 λ cost and the headline 7 λ value come from different runs

The abstract and Table 6 quote "67 minutes for \$4.47". Section 8.4 quotes "58 iterations, 4,032
seconds and 72.3 GB". Both describe the ε = 2e-8 run, which certifies 43.623. Table 2 and the
ladder report 43.083, which comes from the ε = 1e-10 run: 4,267 s and \$4.73
(`docs/cost-to-frontier.md` 1(a)).

**Fix.** Either quote 43.623 as the headline, since it has two checkers, or quote the 71-minute,
\$4.73 run. Say which.

## 4. Smaller issues

**Notation and terms**

- L is the side length and also the constraint operator in "Lz = 0" (Section 8.2). ε is the IPM
  shift, which clashes with permittivity in an optics paper. m is the number of multipliers and also
  the number of Schur rows (mirror-reduced). Rename to avoid the clashes.
- "Point emitter" in 2D is a line source (an out-of-plane line current). Say so once.
- Define these at first use:
  - "per-pixel bound": the optimum of the Shor relaxation with all pixel constraints. Distinguish
    the optimum from the certified value.
  - "few-constraint method": GCD [9]. Use the name.
  - "normalization row": homogenization of the source amplitude s.
  - "HKM", "Schur complement", "chordal extension", "maximum-determinant completion".
  - "the bound's dual solution" and "dual polarization": the multipliers' stationary field
    (Princeton's "bounds as blueprints"). Say which.
- Replace in-house coinages with plain descriptions: "wall", "cost dial", "axis family"/"offset
  family", "regraded layer", "blend". For example: "odd-sided, mirror-symmetric instances" and
  "PML graded to ln R = −30".
- "Directions whose gain exceeds the material's loss" (Sections 4.5 and 8.1): state the actual
  test. As I read the repo, it counts eigenvalues of the anti-Hermitian part of G₀ (or of F_ν's P
  block) below −Im χ/|χ|².
- "Safety margin" means the IPM shift ε in Section 4.1 and the y_m margin in Section 8.5. Use two
  names.
- "Strongest bound this relaxation gives" (Section 3.1): stronger valid constraints exist, such as
  the binary or tensor constraints, and the Lasserre or Sherali–Adams lifts. Say "strongest bound
  of this form".
- "The field's 2026 tutorial": say "a 2026 tutorial". "Thousands to billions of free parameters"
  needs a citation.

**Figures**

- **Fig. 1 (sizes).**
  - The x-axis label "Pixels or unknowns" admits that the units differ.
  - The bars are not ordered by size: "This work, per-pixel" sits above Princeton.
  - The year labels (Stanford 2022, Princeton 2025) do not match the references (2023, 2026).
  - Grouping by relaxation class would make the like-for-like comparison visible.
- **Fig. 2 (geometry).** The label "0.19 λ" matches neither the text (0.1875 λ) nor the benchmark
  (0.2 λ). The "design region" label sits in the vacuum margin.
- **Fig. 3 (pipeline).**
  - The arrow from the certifier to the second checker suggests the second checker consumes the
    certifier's output, which contradicts its independence.
  - The builder and the physics check are missing. They are the link a referee most wants to see.
- **Fig. 4 (ladder).** The dashed segment from 7 λ to the blended 10 λ point implies continuity.
  The 10 λ design point is missing from Table 2.
- **Fig. 5 (low loss).** "Published work stops here" (see 3.5). The 1.5 λ and 2.5 λ readings have
  no counterpart and add little.
- **Fig. 6 (time).**
  - Replace the wedge (see 3.2).
  - Mark the 4 λ and 7 λ points as older code versions.
  - The caption should give n and the uncertainty of the fit.
- **Fig. 7 (cost).**
  - The 4 λ and 6 λ ticks are unlabeled.
  - The few-constraint line mixes Im χ = 1e-2 and 1e-4 runs and time-limited runs.
  - The "published work stops here" line implies published costs that do not exist.
- **Fig. 8 (share).** The legend entry "Earlier search" overlaps the 76% label at 5 λ.
- **Fig. 9 (designs).**
  - There is no scale bar.
  - The 7 λ and 10 λ masks are mostly isolated pixels and are unreadable at this size. Add a zoom
    of the rim.

**Tables**

- **Table 2.** Add the ε of each solve, or a footnote saying the 2 λ value uses ε = 1e-8 and the
  others use 1e-9 or 1e-10.
- **Table 3.**
  - "Checkers" is ambiguous in the 3 λ row, which holds two bounds.
  - The design column uses default-PML scores against regraded-PML bounds. Say which.
- **Table 4.** See 3.4.
- **Table 6.**
  - "About \$24" and "about \$2.50" should be exact or footnoted.
  - The 10 λ low-loss entry sums two solves on different operators.
  - Add a proof-time column.

**Text and references**

- **Section 4.1.** "A second 7 λ solve with a larger safety margin … passes both checkers." Add
  that the 43.083 dual fails the second checker: its residual bound is 5.6e-11 against a shift of
  3.4e-12.
- **Section 7.** "At Im χ = 10⁻⁴ the per-pixel bound is certified to 3 λ only." The bundle
  `ldos-L4-axis-imchi4-completion` certifies 1,172.69 at 4 λ on the axis family. Mention it, or
  say why it is excluded.
- **Section 4.5.** "In each case a solver had converged and reported a number." In two of the four
  cases the solver had solved a different operator than the file: the mirror average, and the
  dolphindes PML. Say so. It is the real lesson, and it supports 3.1.
- **Section 8.2.** Cite Shor, or Luo et al. (IEEE Signal Process. Mag. 2010), for the relaxation.
- **Section 8.6.**
  - Cite the classical result that the inertia of the KKT matrix decides definiteness on null(L):
    Chabrillac and Crouzeix (1984), Gould (1985), or Benzi, Golub and Liesen (Acta Numerica 2005).
  - Cite Rump (BIT 2006) for verified PSD tests.
  - Cite Joldes, Muller and Popescu (ACM TOMS 2017) and Ogita, Rump and Oishi (2005) for
    double-word and error-free arithmetic.
  - Say that the double-double LDLᴴ is an untrusted witness and that only the residual bound is
    trusted. As written, a reader may think the double-double factorization itself is part of the
    proof.
  - Explain why the LDLᴴ is unpivoted. Symmetric indefinite pivoting would cut the 1.5e8 growth.
- **Section 2.** "We also found no bound of this kind computed on a GPU." GPU SDP solvers exist,
  and the paper used one (cuLoRADS). Cite them.
- **Ref. [8].** The journal version is still unconfirmed.
- **Refs. [7] and [9].** Cite the public codes the paper reproduces: PhysicalBounds.jl and
  dolphindes, with commits.
- **[HOLD] markers and missing sections.** Four [HOLD] markers, the empty author field, the
  unwritten provenance section and the non-public code section must all be resolved before
  submission. A journal will not review a manuscript with [HOLD] statements about named groups.

## 5. What a skeptical reader would want added that needs no new compute

1. **A "What is proven" box.** List the three links (physics to model, model to file, file to
   bound), the trusted base from `certifier/README.md`, and which bundles have the spec check.
2. **A per-headline-value table** built from the bundle manifests and run folders. Columns: family,
   PML grading, ε, solver primal and dual objective, certified value, correction t, σ, proof-error
   bound, checkers, and certifier build. This one table answers 3.1, 3.4, 3.8 and 3.13.
3. **Measured dense-IPM times** (`docs/cost-to-frontier.md` 1(b)) in Figure 6 in place of the
   N^3.5–N^4 wedge. Add the local slopes, fits with standard errors, and DTU's measured n³ as the
   literature point.
4. **Total spend** including failed and diagnostic runs, from the ledger: \$300.78 by 2026-11-08 and
   about \$505 by 2026-11-11. Add the full cost of the 10 λ per-pixel attempt (\$34 + \$23.74), and
   the 14 λ probe history (blocked by host RAM). These numbers make the "cheap" claim more
   credible.
5. **The Princeton instance-sensitivity table.** This is the emitter-distance, Re χ, Im χ, grid and
   L-knob table in `docs/correctness-audit.md` (follow-up 2). Add the Fig. 5 values from
   `docs/g5b-princeton-reference.md`. Together they show the reader how far an instance mismatch
   moves the comparison.
6. **The full design record**: Q, fill, the radiation/absorption split (2 λ: 75% radiation; 3 λ:
   75% absorption), the procedure per size, the time limits, and the λ/120 result at f = 1 and at
   the peak. All of it is in `docs/low-loss-designs-2026-11-11.md`.
7. **The mode-converter chain table** from `docs/g1-formulation-questions.md`, if the Stanford item
   stays. It needs the authors' reply first.
8. **The cuLoRADS tuned result** (0.978666 with `--phase2Tol 1e-10`), next to the 83.85.
9. **∂bound/∂ε** at 7 λ (2.7e7) and at 4 λ low loss (7.6e10), with the resulting cost of each
   reported ε. This turns "a known small amount" into a number.
10. **The 4 λ low-loss per-pixel value** (1,172.69, axis family, bundled), with a note that it is
    not comparable with the offset-family 1,167.9.
11. **One sentence per Table 1 exclusion**: Angeris 2019/2021, Kuang–Miller 2020, Molesky/Chao
    2020–2022, and the antenna QCQP work.
