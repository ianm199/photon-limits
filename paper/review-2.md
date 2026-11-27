# Referee report: "Scaling 2D photonic limits" (working draft of 2026-11-22)

Cold read. I read paper.md, the nine figure PNGs, claims.md, paper/data/*.json, and project
notes under docs/ where a claim needed checking. I did not open review-1, its response, audit-1
or STATUS. No solver was run.

## 1. Summary

The paper computes per-pixel SDP-relaxation bounds on an LDOS benchmark (a line source beside a
square of binary pixels on a λ/40 grid). It reports these bounds up to 78,961 pixels with a
sparse interior-point solver on one GPU, and few-constraint (GCD-style) bounds up to 160,000
pixels. It also checks every reported value with an independent verified-arithmetic certifier,
and it reports measured and projected dollar costs and seeded binary designs at 52% to 88% of
the bound.

## 2. Recommendation: major revision

The computational work looks careful, and the project's own ledger supports most numbers. The
paper also states its limits more honestly than most papers in this area. Four problems drive
the recommendation. None of them needs a GPU run to fix.

- **The abstract's headline per-pixel result is on a different instance from the benchmark.**
  The 78,961-pixel bound is at Im χ = 10⁻² on a mirror-symmetric variant. The benchmark has
  Im χ = 10⁻⁴ and no mirror symmetry. At the benchmark's own loss and geometry, the per-pixel
  bound stops at 3 λ (14,400 pixels). The abstract does not say this.
- **Mirror symmetry is a large cost lever, and the comparisons ignore it.** The time, cost
  and memory figures use it, and so does the "11 times faster" claim. The project's own data
  has an asymmetric sparse run at 4 λ that took 4.2 times longer than the symmetric one. The
  paper does not report that run.
- **The related-work section is not yet fair.** Morrison et al. solve per-pixel relaxations
  with a chordal interior point at 10⁷ SDP variables on a workstation. The paper reduces this
  to "not stated as a pixel count". Ref. [3] is misdescribed.
- **Several claims say more than what was proven.** The abstract says the bounds are proven
  "on the discrete model". The text proves them only on the problem file. The
  "0.02% to 1.4%" tightness range counts a blended value that the paper says is not a per-pixel
  result. It also leans on per-pixel values whose shift δ is as large as the differences being
  measured.

## 3. Objections, most serious first

### O1. The headline per-pixel result is presented as being on the benchmark, and it is not

*Abstract:* "We report progress on that obstacle in two dimensions, on the published benchmark
of a line source beside a square of binary pixels on a λ/40 grid. A sparse interior-point solver
on one GPU computes the per-pixel bound for a 78,961-pixel square in 67 minutes for \$4.47 of
rental."

The 78,961-pixel bound departs from the benchmark in two ways.

- Its loss is Im χ = 10⁻² (Table 2). The benchmark's loss is 10⁻⁴.
- It is on the axis family: an odd pixel count, with the source on the mirror line (§3.1). The
  benchmark has an even count, with the source half a cell off the line.

§3.1 says values from the two families "are never compared with each other". So the headline
number cannot be read against the benchmark at all. At the benchmark's own loss and geometry,
the largest per-pixel bound is 687.16 at 3 λ (14,400 pixels). Table 3 and §7 show this. That
size is below the 57,600 pixels Chao et al. reached with the few-constraint method. It is also
close to the "near ten thousand unknowns" that the abstract gives as the field's stopping
point. §8.2 explains why: at low loss, the δ sensitivity is about 3,000 times larger. A reader
who stops after the abstract will think the per-pixel method reached 79k pixels on the
benchmark.

**Fix (text only).** Rewrite the second abstract sentence along these lines:

> "On a mirror-symmetric variant of the benchmark at the higher loss Im χ = 10⁻², a sparse
> interior-point solver on one GPU computes the per-pixel bound for a 78,961-pixel square in
> 67 minutes. At the benchmark's own loss of 10⁻⁴, the per-pixel bound is proven to 3 λ
> (14,400 pixels), and the few-constraint method carries it to 10 λ."

Put the same qualifier at the start of §4.1. Also add the low-loss per-pixel limit to the
abstract's list of what remains open.

### O2. Mirror symmetry is not accounted for in the cost, time and growth comparisons

*§3.1:* "The mirror symmetry then halves the solve."

*§5.2:* "At 4 λ the sparse solver is 11 times faster, and the dense solver's memory ends
there."

*Fig. 6 caption:* "The dense runs are on the offset family and the sparse runs on the axis
family, which differ by 1% in pixel count."

Symmetry halves the rows of the dense matrix. That cuts its factorization cost by about 8 and
its memory by about 4. It does more than "halve the solve". Every sparse per-pixel timing in
Table 6 and Fig. 6 uses symmetry. So do the 1.38 exponent and the memory figures in §5.4 (105
GB at 10 λ, 398 GB at 14 λ, 1.65 TB at 20 λ). So does the claim in §5.3 that 14 λ is "the
largest size that fits one GPU". The dense solver does not use symmetry.

The project already has a like-for-like data point. docs/cost-to-frontier.md §1(a) lists a
sparse run at 4 λ on the offset family: 2,908 s and \$3.22 on an H100. It produced 27.602,
which is the per-pixel value in Table 4, row 1. The symmetric 4 λ run took 699 s. Against the
dense 7,768 s on the offset family, the like-for-like speed-up is about 2.7 times, where the
paper says 11. The two sparse runs also differ in code version, so the factor of 4.2 between
them is not purely the symmetry. Still, the paper should not compare across families while
saying it never does.

A related point: the axis family is only approximately symmetric. The builder's absorbing
layer leaves an asymmetry of 1.9 × 10⁻⁶ at 7 λ and 6.5 × 10⁻⁶ at 10 λ
(docs/2d-10lambda-2026-11-07.md). The solver therefore solves a symmetrized operator at every
size. The certifier then absorbs the mismatch, which it failed to do at 10 λ. §3.1 should say
this.

**Fix (text plus existing data).**
1. Add the 4 λ offset sparse run to Table 6 and Fig. 6.
2. Replace "11 times faster" with the like-for-like ratio, or with both ratios and their
   causes.
3. Replace the Fig. 6 caption clause with: "The sparse runs use the mirror symmetry of the axis
   family, which halves the dense matrix; the dense runs do not."
4. In §5.3 and §5.4, say that the projections and memory figures assume a mirror-symmetric
   instance. Give the asymmetric figures too: roughly 4 times the memory and 8 times the
   factorization.

An offset-family timing at 7 λ would be valuable, but that **needs compute**.

### O3. Related work: Morrison et al. is understated, and Gertler et al. is paraphrased beyond the source

*Table 1, Morrison row:* "Not stated as a pixel count | Per-pixel relaxation, chordal interior
point | None stated; the solution seeds a design and no bound value is reported".

*Abstract:* "published bounds of the strongest common form, with one constraint per pixel,
stop near ten thousand unknowns."

*§2:* "Sparse methods reach far larger problems when the region is thin."

The project's own reading of Morrison et al. (docs/lit-review/2026-11-06-certificates-and-
convergence.md, item 6) records the following.

- They use one product constraint per pixel.
- They solve with MOSEK's interior point and a chordal decomposition.
- The SDPs have 8.7 × 10⁶ to 2.1 × 10⁷ free variables, for 2D effective-index slices of four
  silicon-photonic devices.
- Each solve took 0.65 to 3.3 CPU-hours on one workstation (their Table I).
- Non-design pixels are eliminated by an exact Schur complement, the same reduction as this
  paper's dense form.

That is the closest prior art to this paper's sparse solver. It is also evidence that the
per-pixel relaxation has been solved at sizes well past ten thousand unknowns, in regions that
are not thin. Their values are not reported as bounds, and they add a trace penalty
(γ = 0.01), so the abstract's wording "published bounds" survives on a technicality only. A
reviewer from that group would object to the current row. Leaving Morrison out of Fig. 1 makes
the figure look more favourable than the record supports.

For Gertler et al., the sentence "Their decomposition relies on the region's small width"
reads as their statement. It is the authors' inference. Ledger row A3 says Gertler et al. give
two different reasons for caution: unbounded solution rank, and N^3.5 solver scaling.

**Fix (text only).**
1. Fill the Morrison row with the reported sizes in their units (SDP variables, CPU-hours,
   hardware). Add one sentence in §2 saying that the per-pixel relaxation has been solved at
   that size with a chordal interior point, without the value being reported or checked as a
   bound.
2. Qualify the abstract: "published values reported as bounds … stop near ten thousand
   unknowns".
3. Add Morrison to Fig. 1, or say in the caption why it is left out.
4. For Gertler, write "In our reading, their clique sizes grow with the region's width" and
   quote the two reasons they give.

### O4. The abstract's proof claim is broader than §3.2

*Abstract:* "Each reported number is a proven bound on the discrete model: a separate program
proves it from the problem file, with rounding errors bounded."

*§3.2, link 2:* the step from discrete model to problem file "compares it with the file in
floating point … It passes on 36 of the 44 bundles. The other 8 are in the dense form … they
include the per-pixel values 687.16 and 1.6531 of Table 3."

§3.2 states correctly that only the step from problem file to bound is a proof. The abstract
states the stronger thing. The gap matters most for 687.16. That value anchors the abstract's
"within 13% of a binary design" and Table 4, row 3. It has one checker and no model check. The
dense-form re-scoring of the 3 λ design (§8.8) is a partial model check of that file along one
direction. The paper does not present it as one.

**Fix.**
- Abstract: "Each reported number is proven to be an upper bound for the problem file it was
  computed from, with rounding errors bounded. A separate floating-point check ties most
  problem files to the discrete model."
- In §3.2, name the reported values that have no model check.
- A CPU-only model check of the dense 3 λ file is possible: rebuild G₀ from the stencil and
  compare entries. It needs no GPU, and I recommend it.

### O5. The "0.02% to 1.4%" few-constraint comparison and its interpretation

*Abstract:* "its certified value lies 0.02% to 1.4% above the per-pixel one at the four points
where we have both."

*§4.2:* "That value is a valid bound, and we do not count it as a per-pixel result."

*§4.4:* "A certified per-pixel value sits above the per-pixel optimum by the solver's remaining
gap and shift, which the solver reports as small and which is not proven; the true loss of the
few-constraint method is therefore at least the difference shown."

Three problems.

(a) The fourth row of Table 4 compares against the 10 λ blend. §4.2 says the blend is not a
per-pixel result. So there are three per-pixel points, and the abstract should say "three".
The blend can be reported separately. Because the bound is affine in y, the per-pixel
multipliers alone give about 55.52, uncertified. That is a useful sentence to add.

(b) The per-pixel values carry the interior-point shift δ. §8.2 says δ = 2 × 10⁻⁸ costs 0.54 of
43.6 at 7 λ, which is 1.25%. That is the same size as the differences in Table 4. Calling it
"small" contradicts §8.2. Row 1 (+0.02%) uses a per-pixel value from a δ = 2 × 10⁻⁸ run
(docs/cost-to-frontier.md, 4 λ offset). Its per-pixel optimum may be noticeably lower, so
+0.02% does not measure the few-constraint method's loss.

(c) The inference "the true loss … is at least the difference shown" does not follow. The
few-constraint certified values also sit above their own optimum. Some runs stopped at time
limits, one ran out of memory (the 7 λ row is "the last saved iterate"), and margins of 10⁻⁶ to
10⁻⁴ were added. The difference shown is
(few-constraint certified) − (per-pixel certified). The supported statement is weaker: the
few-constraint value as computed exceeds the per-pixel optimum by at least the difference
shown.

**Fix (text only).**
1. List δ in Tables 2 and 4.
2. Drop the blend from the count, or label it separately in the abstract and Table 4.
3. Replace the §4.4 sentence with: "Each certified value sits above the optimum of its own
   relaxation by its solver's remaining gap, shift and margin, and none of these is proven. The
   differences in Table 4 therefore bound neither the relaxation gap between the two methods
   nor its sign at the level of the shift."

### O6. The size comparisons with Chao et al. suggest a capability gap that was not shown

*Abstract:* "reaches 160,000 pixels, 2.8 times the largest published case of the benchmark".

*Fig. 1* puts bars in different units on one axis.

*§8.5:* "The reported value is the true dual value."

Chao et al. state no limit (Table 1). They give no hardware or wall-clock time either (ledger
A7). The paper's 10 λ few-constraint run uses several hundred constraints on an H100. Their
largest run used at most 10 constraints on unstated hardware. The published code was not run at
10 λ. "2.8 times the largest published case" is true. A reader will take it as "the published
method could not go further", and nothing shown supports that reading.

The §8.5 sentence implies that the published code reports something other than the dual value.
That is a claim about another group's software, and the paper states it without saying what the
code does report.

The project also holds a fairer, same-instance measurement than figure readings.
docs/gcd-calibration.md runs the published code at k = 10 on the same instances, at
Im χ = 10⁻². The results sit 5% to 13% above the per-pixel bound at 1 to 4 λ. §2 says "How much
tightness that costs at a given size is unknown without the per-pixel bound". Those results
answer that question directly.

**Fix (text only).**
1. Abstract: "2.8 times the largest case Chao et al. report".
2. Add to §4.2: "We did not run the published code at this size, so the size alone does not show
   that it would fail."
3. In §8.5, say what the published code reports and why the difference matters, or delete the
   item.
4. Consider reporting the k = 10 same-instance calibration in §4.4 at Im χ = 10⁻². It is
   like-for-like, and it does not depend on reading values off their figure.
5. Fig. 1: convert to one unit (for example, the number of complex per-pixel constraints, or
   SDP variables), or drop the figure. Table 1 already carries the content.

### O7. §4.5 overstates what the certifier caught, and the cuLoRADS case is not described fairly

*§3.2:* "Section 4.5 shows that this failure is common."

*§4.5:* "Three times in this work it refused or cut down a number that a converged solver had
reported."

The case count and the wording do not match the evidence.

- **The 10 λ per-pixel case.** The solver did not converge. §8.4 says it "stopped when the dense
  matrix lost definiteness at a gap of 1.1 × 10⁻⁶", and its tolerance was 10⁻⁹.
- **The two 10 λ cases.** These were pipeline mismatches. The solver solved a different operator
  from the file. That is a real and useful catch, and §4.5's last paragraph says so. It is not
  "a solver that reports a number its multipliers do not support".
- **The cuLoRADS case.** It is on a mode-converter problem that is otherwise outside the paper.
  The project notes record two things the paper omits. The default run "stop[ped] at the rank cap
  41", and a note in g1-weighted-identity.md labels it unconverged. The returned dual also needed
  a fixed 1/1000 rescale (gpu-engineering-notes.md; audit-dossier.md). A fixed factor of 1000
  looks like an output-scaling convention more than a solver error. As written, a reader will
  conclude that cuLoRADS reports false successes.

Three cases, two of them self-inflicted, do not make the failure "common".

**Fix (text only).**
1. In §3.2, replace "is common" with "occurred three times in this work (Section 4.5)".
2. In §4.5, replace "a converged solver" with "a solver that reported success or stopped".
3. For cuLoRADS, state the default tolerance, the rank cap, and the 1/1000 rescale. Say that a
   low-rank primal solver at default tolerance is not designed to return a certificate-grade
   dual. Or move the case to the Methods, or to supplementary material with its bundle.
4. Fix "where the bound is below 1" (see §4 below).

### O8. Ref. [3] is misdescribed, and the citations in §1 and §2 contradict each other

*§1:* "the strongest bounds in common use come from a semidefinite relaxation of the design
problem [2–6, 27]."

*§2:* "Bounds from one or a few global conservation laws [3–5] cost far less and are looser."

The same references are cited as the strongest form and as the weaker one. Kuang and Miller,
PRL 125, 263607 (2020) [3], is titled "…via local conservation laws". As I recall it, it imposes
many local, domain-wise constraints. It adds the most violated ones iteratively. That makes it a
direct ancestor of both the per-pixel relaxation and the constraint-adding idea in GCD. Please
check this against the paper. The same group's earlier LDOS-bound work with local or cluster
constraints also seems missing. For example, Chao, Kuate Defo, Molesky and Rodriguez, "Maximum
electromagnetic local density of states via material structuring", Nanophotonics (2023), is
the natural predecessor of this benchmark. Please verify the reference.

**Fix (text only).** Describe [3] correctly. Separate the citations for global constraints
([4], parts of [5]) from those for local constraints ([3], [6]). Add the LDOS predecessor or
predecessors.

### O9. The design-share claims contain an arithmetic slip, and one causal claim is not supported

*§6:* "reach 27% to 47% of the bound from 2 to 7 λ, against 50% to 88% from the bound's
solution."

Table 7 gives 56% to 88% over 2 to 7 λ. "50%" is wrong.

*§6:* "the share falls with size, from 88% at 3 λ to 52% at 10 λ; part of that is the looser
few-constraint bound, part is the searches that ran out of time".

§4.4 measures the few-constraint looseness at ≤1.4%. That is far too small to explain a fall
from 88% to 52%, unless the looseness grows with size, which is unmeasured. The sentence also
leaves out the third explanation, which §4.1 gives for the higher loss: the per-pixel
relaxation itself may loosen with size.

*Abstract:* "binary designs on the grid at 52% to 88% of the bound from 2 to 10 wavelengths".

The abstract does not say these are at Im χ = 10⁻⁴. It also does not say that from 4 to 10 λ
"the bound" is the few-constraint bound.

*§6:* "Chao et al. … report grey designs within a factor of two of the bound". The per-pixel
identity holds only for ρ ∈ {0, 1}. For grey ρ, the imaginary part of the identity becomes an
inequality. So the bound does not formally constrain grey designs. One sentence should say so,
because otherwise the comparison of binary with grey designs looks like a like-for-like
improvement.

*§7:* "The gap between bound and design widens with size at both loss levels". This is not
monotone. At Im χ = 10⁻⁴ the share is 56% at 2 λ, 88% at 3 λ, then falls. At 10⁻² it goes
65, 77, 70, 74, 68, 56%.

**Fix (text only).**
1. Change "50%" to "56%".
2. Rewrite the share sentence: "Three effects could contribute: the relaxation may loosen with
   size, the few-constraint bound is looser by an amount measured only to 10 λ, and several
   searches stopped at a time limit. We cannot separate them."
3. Add "at Im χ = 10⁻⁴" and "against the best bound we have at each size" to the abstract.
4. In §7, replace "widens with size" with "is wider at 10 λ than at 3 to 4 λ".

### O10. Cost figure and cost text are inconsistent with each other and with §4.2

*Fig. 7 caption:* "Filled markers ran and have proofs."

The filled per-pixel marker at 10 λ (\$24) is the run whose multipliers did not certify (Table
6, §4.2).

*§5.1:* "Failed attempts are not in the table: the two 10 λ per-pixel solves and their probes
cost \$34 and \$24." Table 6 does contain a 10 λ per-pixel solve at \$24. The reader cannot tell
whether that \$24 is in the table, out of it, or both.

Fig. 7 also draws per-pixel costs (Im χ = 10⁻², symmetric family) beside few-constraint costs
that span both losses on the offset family. The low-loss few-constraint runs were all "stopped
at a time limit" (§5.1). Their cost is set by the limit chosen. The figure invites the reading
"the per-pixel method is cheaper than the few-constraint method up to 6 λ". The data cannot
support that reading.

*Abstract:* "in 67 minutes for \$4.47 of rental". The pod for that run cost \$5.84
(docs/cost-to-frontier.md). \$4.47 is the solve time at the hourly price.

**Fix (text only).**
1. Draw the 10 λ per-pixel marker open, or as a distinct "blend" marker. Change the caption.
2. In §5.1, write: "The table lists the first 10 λ per-pixel solve (\$24). Its probes (\$10)
   and a second solve (\$24) are not in the table." Use the correct split.
3. In Fig. 7, plot one loss level per panel, or mark time-limited runs.
4. Abstract: "for \$4.47 of GPU time at the rental price".

### O11. The cause of the 10 λ refusal is stated as fact, and a CPU-only test would settle it

*§4.2:* "The cause was in the instance: the discrete absorbing layer made it asymmetric by 6.5
parts per million, and the solver had assumed exact mirror symmetry."

The project notes support this diagnosis (docs/2d-10lambda-2026-11-07.md, "Resolved"). The paper
gives the reader no evidence for it, though. A direct test is cheap. Certify the same
per-pixel multipliers against a problem file whose absorbing layer is built exactly symmetric.
The notes say the asymmetry comes from a missing q₋₁ term at the low edge. If the multipliers
certify, the paper gains a per-pixel 10 λ value on a corrected instance without blending. That
would be a cleaner headline than the blend. It needs a file rebuild and a certifier run of 1 to
11 minutes on a CPU. **No GPU needed.** If the authors decline, they should give the evidence in
one sentence: the averaged operator sits 1.48 × 10⁻⁷ above the exact one along the bad
eigenvector, while the solver's own operator has no eigenvalue below ε.

### O12. Bundle coverage is stated inconsistently

*§3.2:* "Each reported bound is stored as a bundle that re-runs the checks with one command."

*Table 4 caption:* "the few-constraint values here are certificates kept in run folders,
without a bundle."

*§8.7:* "There are 44 bundles."

bounds.json shows that the 44 bundles include four mode-converter bundles for a comparison the
draft leaves out. They also include several few-constraint variants that the paper does not
report (for example ε 10⁻⁴ and 3 × 10⁻⁴ at 10 λ, and 6.5 λ). Separately, some reported values
have no bundle.

**Fix.** State how many bundles back numbers in this paper and which reported numbers have no
bundle. Change §3.2 to "Each bound in Tables 2, 3 and 5 is stored as a bundle".

### O13. §4.3, second point: the inference has a missing step

*§4.3:* "the published timing study at 4 λ (their Fig. 5) shows bounds of 864 to 1,052, where
their Fig. 2a reads about 1,300 and our binary design scores 995. The two published figures
therefore do not describe one instance".

The design at 995 shows that Fig. 5 does not describe *our* instance, or at least is not a
valid bound on it. It does not show that Fig. 5 and Fig. 2a describe different instances.
Fig. 2a could, for example, show a less-converged run on the same instance as Fig. 5. This text
is marked [HOLD]. I raise only the logic, because the sentence names an inconsistency in
another group's paper.

**Fix.** "Their Fig. 5 values lie below a binary design we found at 4 λ, so Fig. 5 does not
describe our instance. We therefore compare with Fig. 2a only."

### O14. Figures disagree with their captions or with the text

- **Fig. 2 (geometry).** The label "design region: each pixel is material or vacuum" sits at the
  top of the outer white box. That box is the vacuum margin and contains the source. Move the
  label to the inner square. The figure says "emitter" and the text says "line source"; use one
  term.
- **Fig. 3 (pipeline).** No arrow runs from the dense interior point to the second checker.
  Yet three dense-form bundles have two checkers: 0.5 λ at both loss levels, and 1 λ at
  Im χ = 10⁻⁴ (bounds.json). Add the arrow, or label it "small sizes only".
- **Fig. 5 (lowloss).** The caption does not explain the open green "Earlier design search"
  markers or the dotted "largest published case" line. It also does not say that the per-pixel
  and few-constraint lines use different absorbing layers (Table 3 caption).
- **Fig. 8 (share).** The two "Earlier search" open circles at 2 and 3 λ (about 12% and 11%) are
  drawn under the legend box and are partly hidden. The caption does not mention them. Move the
  legend.
- **Figs. 4, 5, 6 and 8.** The legend handles show dashed lines, while the series are drawn solid
  (dashed only for extrapolated segments). Make the legend match the plot.
- **Fig. 4 (ladder).** It does not plot the "7 λ, larger shift" value 43.623. That value is the
  one with two checkers and the one the abstract's 67-minute solve produced. Plot it, or say why
  not.
- **Table 3, 1 λ row.** The design 3.8333 (84%) comes from the earlier filtered-density search
  (designs.json). It does not come from §6's search, although the table introduction points to
  §6. Footnote it.
- **Fig. 1.** Units differ (pixels, design variables, operator rows), and Morrison is absent.
  See O3 and O6.

### O15. Terms that are nonstandard, inconsistent or undefined

- **"One multiplier per pixel"** (§3.2, Fig. 4 legend, Fig. 3). §8.2 has two real multipliers
  per pixel (2N + 1 in all). Say "one complex constraint (two real multipliers) per pixel" once,
  then use "per-pixel".
- **"Few-constraint"** describes a method run with up to 1,500 constraints. Readers in this area
  know it as GCD. Use "generalized constraint descent (GCD)" after first definition, or
  "combined-constraint".
- **"the size at which the growth law bends"** (abstract). §5.2 says the exponents "are not a
  general law". Use "the size at which the measured growth steepens".
- **"which is the local density of states at the source"** (§3.1). η is the LDOS normalized to
  vacuum. Write "the local density of states at the source, normalized to its vacuum value".
- **"the dual polarization … the dual field"** (§8.8). These are not defined. Say which object
  they come from, for example the leading eigenvector of the primal matrix or the Lagrangian
  minimizer at the dual optimum.
- **"adds a small shift δ to the objective matrix"** (§8.2). Say what is shifted, for example
  that the solver enforces F(y) ⪰ δI. The bound's sensitivity to δ is a central quantity in the
  paper.
- **"a duality gap of 1.1 × 10⁻⁶"** (§4.2, §8.4). Say whether it is relative.
- **"must be positive definite on the null space of B"** (§8.2). Semidefinite is the
  requirement. Definite is what the certifier proves, and it suffices.

### O16. A step is missing in the certifier description

*§8.6:* "What is trusted is an entrywise bound on its residual … if that bound is below the
shift σ, Weyl's inequality transfers the pivot count to K itself".

Weyl needs a spectral-norm bound, and an entrywise bound below σ does not imply one.
certifier/README.md shows that the code does convert: it takes min(Frobenius norm, max row sum)
of the entrywise bound. Write "a bound on the 2-norm of the residual, obtained from entrywise
error bounds". Also mention the β-augmented (1,1) block of K, or say that K is the
equilibrated, augmented saddle matrix. Without that, an expert will try to reproduce the
inertia count from the matrix as written in the text and will get it wrong.

### O17. A quote is used for more than it says

*§2:* "Dalklint et al. say so: 'we cannot guarantee the tightness of the computational bounds
presented herein due to the numerics involved'".

The quote is about tightness. The paragraph uses it as evidence about validity: whether the
printed number is an upper bound at all. Add "Their concern is tightness. The same numerics also
affect validity, which no paper we found checks." Alternatively, quote their sentence
"Numerical inconsistencies can occur due to e.g. the scaling of the problem" (ledger A5), which
fits better.

### O18. The grid study mixes two effects and omits checker counts

*§4.6:* "Refining the grid from λ/40 to λ/120 … lowers the bound by 0.4% to 1.8%".

Refinement changes both the discretization of the physics and the design space. Pixels three
times finer admit designs the coarse grid cannot represent. The change is therefore not a pure
discretization error, and its sign has no a priori meaning. Say so in one sentence. Table 5
also omits the checker count. The λ/120 values are proven-1 (ledger B12). Add the column.

### O19. Statements with no evidence in the paper

- **"have been computed at 63,001 variables"** (§2). The project notes trace this to
  arXiv 1811.12936 [2] and 2011.08002. The second paper is not cited. Cite it, and give the
  figure in the claims ledger.
- **"our own three-dimensional bounds so far cover a few hundred voxels"** (§7). This is not
  presented anywhere in the paper. Cite it or drop it.
- **"The 10 λ design ran on a 16-vCPU machine in 3.6 hours for \$3"** (§6). §8.9 gives no price
  for that machine.
- **"close to … the cubic growth Dalklint et al. measure [8]"** (§5.2). The ledger and the
  lit-review note say the DTU authors *estimate* roughly cubic growth. Use "estimate".

## 4. Sentence-level problems

Each item gives the original text, then a suggested rewrite.

1. **Abstract.** "A 2026 tutorial of the field names the cost of these bounds as the first
   obstacle to routine use, and published bounds of the strongest common form, with one
   constraint per pixel, stop near ten thousand unknowns."
   → "A 2026 tutorial names cost as the first of three obstacles to routine use. Published
   values reported as per-pixel bounds stop near ten thousand unknowns."
2. **Abstract.** "A design search started from the bound's own solution gives binary designs on
   the grid at 52% to 88% of the bound from 2 to 10 wavelengths; at 3 wavelengths the bound is
   within 13% of a binary design."
   → "At Im χ = 10⁻⁴, a design search seeded from the bound's solution finds binary designs at
   52% to 88% of the best bound we have, from 2 to 10 wavelengths. At 3 wavelengths a binary
   design reaches 88% of the per-pixel bound."
3. **§1.** "The cost has a known shape."
   → "Solver cost grows steeply with problem size."
4. **§2.** "Their bound solve passes the cost of the design optimization at 1,849 design
   variables, and their plate problem is kept to a 30 × 30 mesh 'due to …'"
   → "At 1,849 design variables, solving for the bound takes longer than the design
   optimization itself. Their plate problem is kept to a 30 × 30 mesh 'due to …'."
5. **§2.** "The closest is Lee [12], who applies a largest-eigenvalue correction to a nine-voxel
   problem and calls the results certified upper bounds, without stating the arithmetic."
   → "The closest is Lee [12]. Lee applies a largest-eigenvalue correction to a nine-voxel
   problem and calls the results certified upper bounds. The paper does not state the
   arithmetic used."
6. **§3.1.** "The source sits 0.2 λ from the centre of the nearest pixel, which is 0.1875 λ from
   the region's edge."
   It is unclear whether "which" refers to the pixel or the source.
   → "The source is 0.2 λ from the centre of the nearest pixel and 0.1875 λ from the edge of the
   region."
7. **§3.1.** "This is how the benchmark's public code builds the problem; the paper states a
   separation of 0.2 λ from the design region".
   It is unclear which paper "the paper" means.
   → "The benchmark's public code builds it this way. Chao et al. state a separation of 0.2 λ
   from the design region."
8. **§3.1.** "The mirror symmetry then halves the solve, and the size ladder of Section 4.1 uses
   this family."
   → "Mirror symmetry halves the number of rows in the dense matrix, which cuts its
   factorization cost about eightfold. The size ladder of Section 4.1 uses this family."
9. **§4.1.** "Either the relaxation loosens with size at this loss or the search weakens, and
   these designs come from the weaker search, so we cannot say which."
   → "Either the relaxation loosens with size at this loss, or the search weakens. These designs
   come from the weaker search. We cannot tell the two apart."
10. **§4.2.** "Two full solves ran, the first to a duality gap of 1.1 × 10⁻⁶ in 4.4 hours, and
    the certifier refused the multipliers of both."
    → "Two full solves ran. The first stopped at a relative duality gap of 1.1 × 10⁻⁶ after 4.4
    hours. The certifier refused the multipliers of both."
11. **§4.2.** "This is the benchmark's geometry, as its public code builds it, at 2.8 times the
    pixels of its largest published case, with the same grid and loss."
    "Same loss" is true only of the second value.
    → "Both use the benchmark's geometry and grid, at 2.8 times the pixels of its largest
    published case. The second value is also at the benchmark's loss."
12. **§4.3.** "First, at 1 λ the published point reads 4.37, below our per-pixel 4.5733, which
    cannot happen on one instance; half a cell of source distance is worth about 7% at that
    size, so the two may differ by the convention of Section 3.1."
    → "First, at 1 λ the published point reads 4.37. Our per-pixel bound is 4.5733. A
    few-constraint bound cannot lie below the per-pixel bound on the same instance. Half a cell
    of source distance changes the bound by about 7% at this size. So the two instances may
    differ by the source convention of Section 3.1."
13. **§4.4.** "A certified per-pixel value sits above the per-pixel optimum by the solver's
    remaining gap and shift, which the solver reports as small and which is not proven; …"
    See O5 for the replacement.
14. **§4.5.** "reported success with multipliers that certify only 83.85, where the bound is
    below 1."
    → "reported success. Its multipliers certify only 83.85. The best certified bound on that
    problem is 0.979."
15. **§4.6.** "And the geometry matters more than the grid: at 1 λ and Im χ = 10⁻⁴, moving the
    source by one cell changes the bound from 4.57 to 5.38 or 3.97."
    → "The geometry matters more than the grid. At 1 λ and Im χ = 10⁻⁴, moving the source one
    cell closer raises the bound from 4.57 to 5.38. Moving it one cell farther lowers it to
    3.97." Check the direction against the data.
16. **§5.1.** "Failed attempts are not in the table: the two 10 λ per-pixel solves and their
    probes cost \$34 and \$24."
    See O10.
17. **§5.3.** "The memory of one GPU limits the constraint count to between 100 and 235 at that
    size, against 410 at 10 λ, and the tightness of a 20 λ bound at that count is unmeasured."
    → "At that size, one GPU's memory holds 100 to 235 constraints. The 10 λ run used 410. The
    tightness of a 20 λ bound with so few constraints is unmeasured."
18. **§5.4.** "This is the same cubic term that limits dense methods; the sparse form makes
    everything else cheap enough that the term is small at our sizes."
    → "Dense methods are limited by the same cubic term. The sparse form makes everything else
    cheap, so at our sizes this term is small."
19. **§5.4.** "Scaled as the cube, with the rest of the iteration scaled at the measured rates,
    it is about half of an iteration at 20 λ."
    It is unclear what "it" refers to.
    → "If the factorization grows as the cube and the rest of the iteration grows at the measured
    rate, the factorization takes about half of each iteration at 20 λ."
20. **§6.** "The bound at this loss mostly measures how much loss-limited Q the region can hold."
    → "At this loss, the bound mostly measures the highest quality factor the region can
    support, given the material's absorption."
21. **§6.** "The bound exceeds the best design by 13% at 3 λ and by 17% at 4 λ, so at those
    sizes the relaxation is within that distance of the best binary structure on this grid."
    → "The bound exceeds the best design by 13% at 3 λ and by 17% at 4 λ. So at those sizes, the
    best binary structure on this grid lies within 13% and 17% of the bound."
22. **§6.** "With every pixel split 3 × 3 on a λ/120 grid, the 3 λ design's resonance moves up
    by 0.55% in frequency, which is hundreds of linewidths, so η at the original frequency falls
    to about 1; at the shifted frequency the design keeps 80% of its η."
    → "We split every pixel of the 3 λ design 3 × 3 onto a λ/120 grid. Its resonance moves up by
    0.55% in frequency, about 300 linewidths. At the original frequency, η falls to about 1. At
    the shifted frequency, the design keeps 80% of its η."
23. **§6.** "The fixing schedule cannot be cut short: stopping it with 6% of the pixels still
    free cost up to 8% of η…"
    → "Cutting the fixing schedule short costs performance. Stopping with 6% of pixels still
    free cost up to 8% of η at 3 λ and 17% at 10 λ."
24. **§8.1.** "We did not record this passivity count for the other instances; a certificate on
    an instance is itself evidence that the instance admits one."
    This is circular as written.
    → "We did not record this count for other instances. Every certified instance satisfies the
    condition, because no certificate can exist without it."
25. **§8.5.** "Constraints are added 17 at a time: the largest violation, the lowest
    eigenvector, and 15 low-order cosine modulations of the violation."
    → "Each step adds 17 constraints: the largest violation, the lowest eigenvector, and 15
    low-order cosine modulations of the violation."
26. **Title.** "Scaling 2D photonic limits" reads as a claim of achieved scaling. It also uses
    "limits", where the paper says "bounds". Consider "Toward scalable computed bounds for 2D
    photonic design" or "Proven per-pixel photonic bounds at 10⁵ pixels on one GPU". Either fits
    the stated frame better.

## 5. Structure

**Content in the wrong section.**
- §2 reports the authors' own dense-solver result ("Our own dense solver reaches 25,600 pixels …
  faster than the cube"). Move it to §5.2. §2 should be about the published record only.
- The cuLoRADS case in §4.5 is about a mode-converter problem that appears nowhere else. It also
  carries the most fairness risk. Move it to Methods or to supplementary material, with its
  bundle.
- §4.6, on grid sensitivity, is a limitation of the model, not a result about scale. It belongs
  next to the "What is proven" list in §3.2, or in §7.

**Repetition.**
- The 10 λ per-pixel blend story is told in §3.2, §4.2, §4.4, §4.5, §5.1, §5.4, §7, Table 2 and
  Table 6. Tell it once, in §4.2, and refer back to it elsewhere.
- §7 "Trust" restates §3.2 almost line for line. Keep the list of open items in §7 and the
  explanation in §3.2.

**Missing for an expert reader who does not know this project.**
- One table, early on, maps each headline number to its instance. It should give the family,
  loss, absorbing-layer grading, δ, number of checkers, model-check status and bundle. The
  reader currently assembles this from five captions. bounds.json already holds most of it.
- A statement of what the GPU buys, separate from what the sparse form buys. "One GPU" is listed
  as one of four changes, but its effect is never isolated. The project has CPU per-iteration
  times for the sparse solver at 1 to 3 λ (docs/cost-to-frontier.md §1(a): 198 s per iteration
  at 3 λ on 16 threads, against 4.8 minutes in total on the GPU). Reporting them costs nothing
  and answers an obvious referee question.
- A short statement of how the axis family differs from the benchmark, and why the paper uses it,
  placed before the first result (see O1 and O2).
- The low-loss per-pixel limit (3 λ on the offset family) belongs in the abstract and in §4,
  where scale is discussed. Today it appears only in §7.

**Balance.** §6, on designs, is long compared with the paper's stated frame of scale. Its key
content can stay: the seeded search, the shares, the fragility test, and "these are not devices".
The Woodbury details and the run-stopping notes could move to Methods.

**What works.** The "What is proven, and what is not" list in §3.2 is the right device. The
abstract should be rewritten to match it. Leave the rest of §3.2 as it is.
