# Verification of the response to review-1

2026-11-22. Checks `paper.md` (second pass) against `review-1.md`, `review-1-response.md`, the
nine figures in `fig/`, `claims.md`, and the repo documents named in each row. No solver was run.
Nothing outside this file was edited.

Verdicts: **RESOLVED** (the text now says the right thing), **PARTLY** (something is still
missing or overstated), **NOT DONE** (with whether the response admits it), **NEW PROBLEM** (the
revision added an error, an inconsistency or an unsupported claim).

Sources used most: `docs/cost-to-frontier.md` (cost), `docs/gpu-engineering-notes.md` and
`docs/l1-ldos-route.md` "Round 4" (dense solver versions), `docs/constraint-selection-survey.md`
(the 4 λ few-constraint run), `docs/2d-10lambda-2026-11-07.md` (the 10 λ few-constraint run),
`docs/low-loss-designs-2026-11-11.md` (designs), `docs/g5b-princeton-reference.md` and
`docs/correctness-audit.md` (Princeton), `docs/bundle-table.md`, `certifier/README.md`,
`verify2/README.md`.

## 1. Verdict table

### Major objections

| Objection | Verdict | Evidence quote (paper.md) | What remains |
|---|---|---|---|
| 3.1 Proof language holds for a file | PARTLY | Abstract: "Each reported number is a proven bound on the discrete model: a separate program proves it from the problem file, with rounding errors bounded." §3.2: "Three links lead from the physics to a reported number, and only the last is a proof." | The three-link paragraph is the right fix. Still open: (a) the passivity count per instance is not done (admitted). (b) Link 2 says "The other 8 are in the dense form"; per `docs/bundle-table.md` four of the eight are mode-converter bundles outside this paper, and 1.6531 is an SDPA file. (c) "with its own code" for the spec check cannot be confirmed from the permitted docs; the review read it as a check against the authors' own builder. (d) "Section 4.5 shows that this failure is common" overstates three cases. (e) New circular sentence in §8.1: "a certificate on an instance is itself evidence that the instance admits one." (f) Table 5's 2 λ pair mixes shifts (λ/40 at δ 1e-8, λ/120 at δ 1e-9, `docs/bundle-table.md`), so part of the −0.56% may be the shift. |
| 3.2 Exponent comparison not like for like | PARTLY, with a NEW PROBLEM | §5.2: "From 2 to 6 λ the per-pixel solve time grows as the pixel count to the power 1.38 ± 0.06 … A fit through all seven runs gives 1.52 ± 0.07." Same section: "its time then grows as the pixel count to the power 3.3 to 3.4 … At 4 λ the sparse solver is 11 times faster" | The wedge is gone and the fit, standard errors and neighbouring slopes are right (I re-derived 1.09, 1.55, 1.53, 1.45, 1.77, 1.94). **New problem:** the dense curve is the first GPU port of the dense solver. The round-4 version of the same solver runs 3.60 s per iteration at 3 λ (against 11.9 s in the plotted run) and 18.5 s at 4 λ (against 81.8 s) (`docs/l1-ldos-route.md` "Round 4"; `docs/cost-to-frontier.md` 1(b) last row). At 95 iterations that is about 1,760 s at 4 λ, so the sparse solver is about 2.5 times faster, and the current dense exponent from 3 to 4 λ is about 2.85. The same old-version run also backs §2 ("grows faster than the cube … at that size"). Fig. 6 caption has no uncertainty and does not mark old-version points. |
| 3.3 "Routine", renting, projections | PARTLY, with NEW PROBLEMS | §5.4: "Figure 7 summarizes what was shown. Per-pixel bounds are proven to 7 λ for a few dollars each." §5.1: "Failed attempts are not in the table: the two 10 λ per-pixel solves and their probes cost \$34 and \$24." | Both phrases are gone; 30/40 λ diamonds gone; 26 TB and 25–60 constraints stated; total spend given. Still missing: cost per certified headline value including failures (not admitted); proof cost in Fig. 7 (caption: "Proof time is not included"; not admitted). **New problems:** (a) §5.1 says failed attempts are not in Table 6, but Table 6's 10 λ per-pixel cell ("4.4 h, \$24 (not certified by itself)") is the first failed solve, and its \$34 already includes that \$24. (b) Fig. 7 draws the 10 λ per-pixel point as a filled "Ran" marker inside the "ran, with proofs" band, and the caption says "Filled markers ran and have proofs." (c) §5.4: "The matrix also outgrows any single machine … 1.65 TB at 20 λ". `docs/cost-to-frontier.md` 2(a) records a B200 host with 2.27 TB; the 20 λ blocker it names is 220–300 GB of GPU state outside the matrix. (d) §5.4: "Sizes from 10 to 20 λ are priced on existing code" contradicts "Past 14 λ the per-pixel method therefore needs new code". (e) §5.3 keeps \$110–175 and 14–22 h; the same doc's later re-projection from the measured 255 s per iteration gives \$116–215 and 14.5–27 h. |
| 3.4 "Within 1.4%"; Table 4 mixes unlike pairs | PARTLY, with NEW PROBLEMS | Abstract: "its certified value lies 0.02% to 1.4% above the per-pixel one at the four points where we have both." §4.4: "A certified per-pixel value sits above the per-pixel optimum by the solver's remaining gap and shift, which the solver reports as small and which is not proven" | "Gap grows with size" is gone and the lower-bound caveat is in §4.4. Still wrong: (a) the abstract, §4.4 ("the four instances on which both methods produced a certified value") and §7 count the 10 λ blend as a per-pixel point, which §4.2 says not to do; Table 4 still puts the blend in the "Per-pixel" column. (b) **New:** "which the solver reports as small" is contradicted for the 4 λ row. That per-pixel value was solved at δ = 2e-8 and the solver's primal is 27.288633, 1.15% below the certified 27.602 (`docs/constraint-selection-survey.md`, lines 20–22). (c) **New:** Table 4 says the 4 λ constraint count is "not recorded"; the same doc records the run (cap 1,500, 1,005 constraints held, 60 min). The 10 λ "about 600" is a cap (`k ≤ 600`, `docs/2d-10lambda-2026-11-07.md`), and 3 λ "1,500" is also a cap. (d) The 10 λ row's +1.34% is mostly the certifier's 1.01% correction: the uncorrected few-constraint value is 55.736, 0.34% above the blend (same doc). (e) No ε column (not admitted); primal values not collected (admitted). |
| 3.5 Benchmark comparison on an unconfirmed instance | PARTLY (HOLD admitted) | §4.3: "First, at 1 λ the published point reads 4.37, below our per-pixel 4.5733, which cannot happen on one instance" and "The two published figures therefore do not describe one instance, and we compare with Fig. 2a only." | Fig. 5 values, "largest published case", "as its public code builds it" and the Table 1 timing fix are done. Remaining: (a) "cannot happen on one instance" treats the certified value as the optimum, which §4.4 says is not proven. The repo has a proven bracket [4.5729808, 4.5733051] (`docs/correctness-audit.md` follow-up 2 correction; `docs/matched-1l-bracket.md`); cite it. (b) "do not describe one instance" is stronger than `docs/g5b-princeton-reference.md`, which says the timing study "may use another normalization, resolution or iteration stopping rule". (c) The half-cell explanation omits the audit's finding that a curve-wide distance change fits the 0.5 λ point poorly. (d) [HOLD] remains (admitted). (e) The instance-sensitivity table (§5 item 5) is not added (not admitted). |
| 3.5 Table 1 Princeton timing | RESOLVED | Table 1 has no timing statement; Princeton's row reads "None stated". | `claims.md` A7 now agrees with `docs/g5b-princeton-reference.md`. |
| 3.6 Stanford item and "wall" column | PARTLY | Table 1 header: "Limit the authors state". Morrison row: "None stated; the solution seeds a design and no bound value is reported" | Stanford item withheld; cuLoRADS named with 0.9787. The Morrison cell still holds words the authors did not state. New sentence in §4.5, "The solver was not wrong about the primal problem", has no support in the docs; `docs/g1-weighted-identity.md` calls the 83.85 run "unconverged". `claims.md` B11 still lists the Stanford item without the hold reflected in the paper. |
| 3.7 Design claims too strong | PARTLY | Abstract: "at 3 wavelengths the bound is within 13% of a binary design." §6: "These designs are not devices." Table 7 added. | Main fixes done and Table 7's Q, fill and endings match `docs/low-loss-designs-2026-11-11.md`. Remaining: (a) "the share falls … part is the searches that ran out of time": the 7 and 10 λ searches did not run out of time; they stopped at a local optimum of a 14,000-pixel subset (Table 7's own last column). (b) "which is hundreds of linewidths": the doc gives about 290 at 3 λ. (c) "Our designs have Q of 17,000 to 72,000" against Table 7's 16,600 and 71,600; the 2 λ Q is from "a closely related 112.05 mask" (doc), which Table 7 does not say. (d) "The fixing schedule cannot be cut short" rests on one run per size, and at 3 λ the shortened run was still climbing. (e) Table 7 lacks the loss split and the λ/120 columns the review asked for; the text gives them for 2 and 3 λ only. |
| 3.8 Checker statements contradict | PARTLY, with a NEW PROBLEM | §7: "Past 7 λ one bound has a second checker, the 10 λ value 56.403". §8.6: "It assembles entries as exact fractions, eliminates in a nested-dissection order with delayed pivots, and never corrects the multipliers. Where both programs prove a bound without a correction they print the same number to the last digit; where the certifier corrects, the two differ by their correction margins, by 6 × 10⁻⁷ in one bundle." | §7 fixed; "22 of 44" gone; common-mode limit stated; provenance drafted. Table 2's new "2" for 2, 3, 5, 6 λ matches `docs/bundle-table.md`. **New contradiction:** "never corrects" is true only of the sparse mode (`verify2/README.md`, "This mode never corrects y"). The 6 × 10⁻⁷ bundle is `modeconv-60x96-published-code`, where both checkers correct in SDPA mode. If it never corrected, it would refuse, not differ. Also: "at a size it does not handle" is wrong; verify2 has no dense-LDOS mode at all ("Dense LDOS mode … no"). Per-headline table and certifier build per bundle not done (build admitted, table not). |
| 3.9 Thin statistics | RESOLVED | §5.2 gives "1.38 ± 0.06"; §6: "It rests on one to three runs per case, and several blank-start runs were stopped by the same time limit while still improving"; "cost up to 8% of η at 3 λ". | Timing pass at one version needs compute (admitted). See 3.7(d) on "cannot be cut short". |
| 3.10 Table 1 selective; premise contradicts data | PARTLY, with a NEW PROBLEM | §2: "Bounds from weaker relaxations, such as the diagonal dual of Angeris et al. [2], have been computed at 63,001 variables. Bounds from one or a few global conservation laws [3–5] cost far less and are looser. Neither keeps the per-pixel constraints that make the relaxation strong." | Dense-solver premise fixed, "nine times" gone, units flagged. **New:** (a) the diagonal dual keeps one multiplier per pixel (review 3.10; `docs/audit-dossier.md` line 2834 calls it "a diagonal Fenchel dual (an SOCP)"), so "Neither keeps the per-pixel constraints" is wrong for it. (b) Ref. [3] is "via local conservation laws", so "one or a few global conservation laws [3–5]" mis-describes it. The 2021 Angeris follow-up is not cited. Antenna QCQP work not cited (admitted). |
| 3.11 Figure of merit at low loss | RESOLVED | §6: "At Im χ = 10⁻⁴ and a single frequency, a large η means a resonance with a high quality factor Q … Formulations averaged over a bandwidth remove that sensitivity [25, 26]". "0.05% wide" is gone; §4.6 states 16 cells per wavelength. | Q range wording, see 3.7(c). The Rodriguez-group finite-bandwidth bounds are not cited (minor). |
| 3.12 Moderate-loss ladder | RESOLVED | Table 2 caption: "a filtered density search of a few starts per size, which is a weaker search than that of Section 6"; §4.1: "Either the relaxation loosens with size at this loss or the search weakens". | Compute run admitted as not budgeted. Fig. 4 still joins 7 λ to the 10 λ blend with a dashed line (not admitted). |
| 3.13 7 λ cost and value from different runs | RESOLVED | §4.1: "With a shift of 2 × 10⁻⁸ both checkers prove 43.623 … That solve took 67 minutes and \$4.47; the sharper one took 71 minutes and \$4.73." | Table 6's 7 λ per-pixel cell does not say it is the 43.623 run (minor). |

### Smaller issues (review section 4)

| Item | Verdict | Evidence quote | What remains |
|---|---|---|---|
| Notation: L, ε, m clashes | RESOLVED | §8.2: "tied by a sparse linear equality Bz = 0"; "a small shift δ". | None in the text. |
| "Point emitter" is a line source | RESOLVED | §3.1: "A line source, which is a point in the two-dimensional plane". | |
| Define terms at first use | PARTLY | §8.8: "as the ratio of the dual polarization to the dual field times χ" | Per-pixel bound, GCD and the amplitude row are defined. "Dual solution", "dual polarization" and "dual field" are still undefined (not admitted). HKM and chordal terms are only cited. |
| Replace in-house coinages | NOT DONE (not admitted) | "*offset* family", "*axis* family", "blend", "The regrade changes …" | Defined, but still coined terms. |
| State the actual passivity test | PARTLY | §8.1: "The relaxation needs the vacuum response to absorb power in every direction of the design space, up to the material's loss Im χ/|χ|² = 4 × 10⁻⁶." | The eigenvalue test itself (anti-Hermitian part below −Im χ/|χ|²) is not stated. |
| "Safety margin" two meanings | RESOLVED | §4.1 "shift"; §8.5 "relative margin on the amplitude multiplier". | |
| "Strongest bound this relaxation gives" | RESOLVED | §8.2: "Stronger relaxations of the binary problem exist". | |
| "Field's tutorial"; "thousands to billions" | RESOLVED | Abstract: "A 2026 tutorial of the field". | |
| Fig. 1 | RESOLVED | Caption: "The first four bars keep one constraint per pixel; the last two use a few combined constraints. Units differ by work". | Year labels removed; bars grouped by class. |
| Fig. 2 | PARTLY | Label now reads "0.1875 λ". | "design region: …" label still sits in the vacuum margin (not admitted). |
| Fig. 3 | PARTLY | "Physics check: separate build of the operator" box added; the second checker branches off the solver output. | The builder is still not drawn; the physics-check arrow points into the problem file as if it produced it; only the sparse-solver line feeds the second checker. |
| Fig. 4 | NOT DONE (not admitted) | Dashed segment from 7 λ to the blended 10 λ point remains. | Caption does not say the segment is not a trend. |
| Fig. 5 | PARTLY | "largest published case" | 1.5 and 2.5 λ readings remain (minor; not admitted). |
| Fig. 6 | PARTLY | Wedge replaced by measured dense runs. | No fit uncertainty in the caption; old-version points not marked (the response defers marker encoding to Ian). The dense points' code version is unstated (see 3.2). |
| Fig. 7 | PARTLY, with a NEW PROBLEM | Ticks labelled; "largest published case". | Proof cost not added. 10 λ per-pixel point drawn as "ran, with proofs" (see 3.3). |
| Fig. 8 | NEW PROBLEM | Response says the share legend was fixed. | The two hollow "Earlier search" points at 2 and 3 λ (about 11–12%) now sit inside the legend box. |
| Fig. 9 | PARTLY (zoom admitted) | Caption: "each panel is the full design region". | No scale bar; no rim zoom. |
| Table 2: ε per solve | PARTLY (not admitted) | §8.2: "The values of Table 2 use δ of 10⁻¹⁰ to 2 × 10⁻⁸." | No per-row δ. The 4 λ value is at 2e-8, which §8.2's own slope prices at about 1%. |
| Table 3: checkers; PML of designs | RESOLVED | Caption: "Per-pixel values use the default absorbing layer and few-constraint values a more strongly graded one … Designs are scored on the default layer." | |
| Table 6 | PARTLY, with a NEW PROBLEM | "4.4 h, \$24 (not certified by itself)"; notes on the 10 λ low-loss two solves. | No proof-time column (not admitted). The 4 λ few-constraint cell ("4.0 min, \$0.60") is the run that certified 27.614 (`docs/cost-to-frontier.md` 1(c)); Table 4's 27.608 came from a 60-minute run (`docs/constraint-selection-survey.md`). The 3 λ Im χ 1e-2 few-constraint cell has no value anywhere in the paper. |
| §4.1: 43.083 fails the second checker | RESOLVED | "the second checker cannot: its own error bound exceeds the margin." | |
| §7: 4 λ low-loss axis value | RESOLVED | §4.3: "On the axis family the per-pixel bound at this loss is also certified at 4 λ, at 1,172.7." | |
| §4.5: solver solved a different operator | RESOLVED | "In the last two cases the solver had solved a slightly different operator from the one in the problem file." | |
| §8.2: cite Shor or Luo | RESOLVED | "[27]" (Luo et al. 2010). | |
| §8.6: inertia citation | RESOLVED | "By a classical inertia argument [28]". | |
| §8.6: Rump | RESOLVED | "[29]". | |
| §8.6: Joldes/Muller/Popescu, Ogita/Rump/Oishi | NOT DONE (admitted) | | |
| §8.6: witness untrusted | RESOLVED, with imprecision | "The factorization is a witness and is not trusted. What is trusted is an entrywise bound on its residual, computed with directed error terms" | "directed error terms" suggests directed rounding; `certifier/README.md` uses round-to-nearest with TwoProduct/TwoSum. Weyl needs assembly error + shift rounding + residual below σ, not the residual alone. The trusted-base sentence omits the decimal parser and `num-bigint`/`num-rational` listed in the README. |
| §8.6: why unpivoted | NOT DONE (admitted) | | |
| §2: GPU SDP solvers exist; cite them | PARTLY (not admitted) | "although GPU solvers for semidefinite programs exist and we tested one (Section 4.5)" | No citation; cuLoRADS (Han et al., arXiv 2407.15049) is in `docs/audit-dossier.md`. |
| Ref. [8] journal version | NOT DONE (marked in the reference list) | "[A journal version appears to be … confirm it is the same paper.]" | |
| Refs [7], [9] public codes with commits | NOT DONE (admitted) | | |
| [HOLD] markers, author, provenance, code | PARTLY (admitted) | Two [HOLD] markers remain; "[authors to fill]"; provenance "[Draft for the author to rewrite.]"; code "[Not yet public.]" | |

### No-compute additions (review section 5)

| Item | Verdict | Evidence quote | What remains |
|---|---|---|---|
| 1. "What is proven" box | PARTLY | §3.2 paragraph with three links; trusted base in §8.6. | See 3.1 (b)–(e). |
| 2. Per-headline-value table | NOT DONE (not admitted) | | Tables 2 and 3 carry a checker count only. No family/PML/δ/primal/correction t/σ/proof error/build per value. |
| 3. Measured dense times in Fig. 6 | PARTLY, NEW PROBLEM | §5.2 dense paragraph. | Old dense code version; see 3.2. Slopes and fit SE are in the text, not the figure. |
| 4. Total spend | PARTLY | §5.1: "spent about \$505 of rental". | Not dated (the ledger figure is from 2026-11-11). Cost per certified headline value not given. §5.1 failed-attempt sentence contradicts Table 6 (3.3). 14 λ probe history is given in §5.3. |
| 5. Princeton instance-sensitivity table | NOT DONE (not admitted) | §4.3 gives only "half a cell of source distance is worth about 7%". | The emitter-distance, Re χ, Im χ, L and grid table in `docs/correctness-audit.md` follow-up 2. |
| 6. Full design record | PARTLY | Table 7 (Q, fill, ending); §6 gives the 2 and 3 λ loss split and λ/120 results. | Loss split and λ/120 for other sizes not recorded in the repo either; say so. |
| 7. Mode-converter chain table | RESOLVED (item withheld until the authors reply) | Draft-status box. | |
| 8. cuLoRADS tuned result | RESOLVED | "certify 0.9787". | See 3.6 on "not wrong about the primal problem". |
| 9. ∂bound/∂ε | PARTLY | §8.2: "at 7 λ the certified bound moves by 2.7 × 10⁷ per unit of δ, so δ = 2 × 10⁻⁸ costs 0.54 of 43.6 and δ = 10⁻¹⁰ costs 0.003." | The 2.7e7 is the secant between the two 7 λ solves; 0.003 is a linear extrapolation to δ = 0 and should say so. The cost of each reported δ (4 λ at 2e-8, 2 λ at 1e-8) is not given. At low loss the response is far from linear (3 λ: δ 1.5e-8 gave 36,107, δ 3e-12 gave 687.16; `docs/cost-to-frontier.md` §3). |
| 10. 4 λ low-loss per-pixel value | RESOLVED | §4.3: "It is not comparable with the offset-family values of Table 3." | |
| 11. One sentence per Table 1 exclusion | PARTLY, NEW PROBLEM | §2 exclusion paragraph. | Molesky/Chao and Kuang–Miller lumped as "global conservation laws"; [3] is local. Angeris 2021 and antenna QCQP work not cited (antenna admitted). |

### Ledger (claims.md) consistency

- B9 still reads "the gap grows with size", which the paper deleted.
- B11 still lists the Stanford 0.981 → 0.979 item, which the paper withholds.

## 2. Prioritized text-only fixes

Ordered by how much a referee would care. Each gives the exact current text and the proposed
replacement.

### P1. §5.2 and §2: the dense curve is an old code version (NEW PROBLEM)

Evidence: `docs/l1-ldos-route.md` "Round 4" and `docs/gpu-engineering-notes.md`. The plotted
dense runs are the original port: 11.9 s per iteration at 3 λ and about 82 s at 4 λ. Round 4 of
the same solver measured 3.60 s at 3 λ (H100) and 18.5 s at 4 λ (H200, `--lowmem`), timing runs
only.

Replace in §5.2:

> Figure 6 also shows our dense interior-point solver on the same GPUs. It is faster at 2 λ,
> and its time then grows as the pixel count to the power 3.3 to 3.4, close to the rate the
> tutorial quotes for standard solvers [1] and to the cubic growth Dalklint et al. measure
> [8]. At 4 λ the sparse solver is 11 times faster, and the dense solver's memory ends there.

with:

> Figure 6 also shows our dense interior-point solver. Its full runs come from the first GPU
> version of that solver. It is faster than the sparse solver at 2 λ, and from 2 to 4 λ its
> measured time grows as the pixel count to the power 3.3 to 3.4. A later version of the same
> solver was timed but not run to completion: 3.6 s per iteration at 3 λ and 18.5 s at 4 λ,
> against 11.9 s and 82 s in the plotted runs. On those timings the growth from 3 to 4 λ is
> about the power 2.9, close to the cubic growth Dalklint et al. measure [8]. At 4 λ the sparse
> solver is 11 times faster than the measured dense run and about 2.5 times faster than the
> later version would be at the same 95 iterations. The dense solver's memory ends at 4 λ.

Replace in §2:

> Our own dense solver reaches 25,600 pixels on a 141 GB GPU in 2.2 hours, and its time grows
> faster than the cube of the pixel count at that size (Section 5.2).

with:

> Our own dense solver reaches 25,600 pixels on a 141 GB GPU in 2.2 hours, and its memory ends
> there (Section 5.2).

Add to the Fig. 6 caption: "The dense points are from the first GPU version of that solver, and
the sparse 4, 7 and 10 λ points from earlier versions than the others. The fitted exponent is
1.38 ± 0.06 (one standard error)."

### P2. §4.4: the per-pixel reference is not always close to the optimum (NEW PROBLEM)

Evidence: `docs/constraint-selection-survey.md` lines 20–22 and 206, 302; `docs/2d-10lambda-2026-11-07.md` line 241.

Replace:

> Three cautions apply. A certified per-pixel value sits above the per-pixel optimum by the
> solver's remaining gap and shift, which the solver reports as small and which is not proven;
> the true loss of the few-constraint method is therefore at least the difference shown.

with:

> Three cautions apply. A certified per-pixel value sits above the per-pixel optimum by the
> solver's remaining gap and its shift δ, and neither is proven. The amount is not always small.
> The 4 λ per-pixel value was solved at δ = 2 × 10⁻⁸, and the solver's primal value there is
> 27.289, 1.15% below the certified 27.602. The true loss of the few-constraint method is
> therefore at least the difference shown, and at 4 λ it may be up to about 1.2%.

Replace the second caution:

> The last row compares against the blend, which itself contains few-constraint multipliers.

with:

> The last row compares against the blend, which itself contains few-constraint multipliers.
> Its few-constraint value went through the certifier's correction, which raised it by 1.01%;
> before the correction it was 55.736, 0.34% above the blend.

In Table 4, change the Constraints column to "1,005 (cap 1,500)" at 4 λ, "up to 1,500" at 3 λ
(if the held count is not in the run folder), and "up to 600" at 10 λ.

### P3. Abstract, §4.4, §7: the blend counted as a per-pixel point (PARTLY)

The range is the same without the blend (3 λ gives the 1.39% maximum).

Abstract, replace:

> its certified value lies 0.02% to 1.4% above the per-pixel one at the four points where we
> have both.

with:

> its certified value lies 0.02% to 1.4% above the certified per-pixel value at the three sizes
> where both exist.

§4.4, replace:

> Table 4 lists the four instances on which both methods produced a certified value. The
> few-constraint value lies 0.02% to 1.4% above the per-pixel one.

with:

> Table 4 lists the three instances on which both methods produced a certified value, and a
> fourth row against the 10 λ blend of Section 4.2. On the three, the few-constraint value lies
> 0.02% to 1.4% above the per-pixel one.

§7, replace:

> The few-constraint value is 0.02% to
> 1.4% above the per-pixel one at the four points where both exist

with:

> The few-constraint value is 0.02% to 1.4% above the per-pixel one at the three sizes where
> both exist

In Table 4, move the 10 λ row below a rule labelled "Against the blend (not a per-pixel value)".

### P4. §8.6: "never corrects" contradicts the next sentence (NEW PROBLEM)

Evidence: `verify2/README.md` ("Dense LDOS mode … no"; sparse mode "never corrects y"; SDPA mode
has a "Correction" step); `docs/bundle-table.md` row `modeconv-60x96-published-code`.

Replace:

> It shares the input files and the
> inertia argument and no code. It assembles entries as exact fractions, eliminates in a
> nested-dissection order with delayed pivots, and never corrects the multipliers. Where both
> programs prove a bound without a correction they print the same number to the last digit;
> where the certifier corrects, the two differ by their correction margins, by 6 × 10⁻⁷ in one
> bundle.

with:

> It shares the input files and no code. On the field form it uses the same inertia argument,
> assembles entries as exact fractions, eliminates in a nested-dissection order with delayed
> pivots, and never corrects the multipliers, so it refuses any dual the certifier proves only
> after a correction. Where both programs prove a bound without a correction they print the same
> number to the last digit.

Replace:

> It was not run on the 3 λ per-pixel value of Table 3, which is in the dense form at a size it
> does not handle.

with:

> It has no mode for the dense form, so it was not run on the 3 λ per-pixel value of Table 3.

Also replace "What is trusted is an entrywise bound on its residual, computed with directed
error terms: if that bound is below the shift σ" with "What is trusted is a bound on its
residual, computed with error-free products and sums and an explicit bound on every rounding:
if that bound, plus the bounds on assembly and shift rounding, is below the shift σ". Replace
"What must be trusted is the certifier's source, the compiler, and IEEE arithmetic on the
machine." with "What must be trusted is the certifier's source, its decimal parser and
exact-rational library, IEEE binary64 arithmetic without fused multiply-add, and the hardware."

### P5. §5.1 and Fig. 7: the failed 10 λ solve is in the table and drawn as proven (NEW PROBLEM)

Replace:

> Failed attempts are not in the table: the two 10 λ
> per-pixel solves and their probes cost \$34 and \$24. And the whole project, with every
> failed run, diagnostic and design search, and with work outside this paper, spent about \$505
> of rental.

with:

> Most failed attempts are not in the table. The 10 λ per-pixel cell is the first of two solves
> whose multipliers were refused; with its probes it cost \$34, and the second solve, stopped at
> iteration 47, cost \$24 more. By 2026-11-11 the whole project, with every failed run,
> diagnostic and design search, and with work outside this paper, had spent about \$505 of
> rental.

Fig. 7 caption, replace "Filled markers ran and have proofs." with "Filled markers ran. All have
proofs except the 10 λ per-pixel solve, whose multipliers certified only after blending
(Section 4.2)."

### P6. §5.4: "outgrows any single machine" and "10 to 20 λ … on existing code" (NEW PROBLEM)

Evidence: `docs/cost-to-frontier.md` 2(a) (2.27 TB host; 220–300 GB device state at 20 λ) and 3
("Only the Schur matrix is out of core").

Replace:

> The matrix also outgrows any single machine: its lower
> triangle is 105 GB at 10 λ, 398 GB at 14 λ and 1.65 TB at 20 λ.
>
> Past 14 λ the per-pixel method therefore needs new code that spreads the dense matrix over
> several GPUs.

with:

> The matrix is held in host memory, and its lower triangle is 105 GB at 10 λ, 398 GB at 14 λ
> and 1.65 TB at 20 λ. The rest of the solver's state stays on the GPU, and at 20 λ it is 220
> to 300 GB, more than one GPU holds.
>
> Past 14 λ the per-pixel method therefore needs new code that spreads its GPU state over
> several GPUs.

Replace:

> Sizes from 10 to 20 λ are priced on existing code
> and have not been attempted.

with:

> The per-pixel bound at 14 λ and the few-constraint bound at 20 λ are priced on existing code
> and have not been attempted.

### P7. §4.3: the 1 λ inference and the "one instance" claim (PARTLY)

Evidence: `docs/correctness-audit.md` follow-up 2 correction; `docs/matched-1l-bracket.md`;
`docs/g5b-princeton-reference.md`.

Replace:

> First, at 1 λ
> the published point reads 4.37, below our per-pixel 4.5733, which cannot happen on one
> instance; half a cell of source distance is worth about 7% at that size, so the two may
> differ by the convention of Section 3.1.

with:

> First, at 1 λ the published point reads 4.37. On our instance a proven lower bound puts the
> per-pixel optimum between 4.5730 and 4.5733, and a few-constraint value cannot lie below it,
> so the published point is not for our instance. Half a cell of source distance is worth about
> 7% at that size, so the two may differ by the convention of Section 3.1, although a
> distance change applied to the whole curve fits the 0.5 λ point poorly.

Replace:

> The two published figures therefore do not describe one instance, and we
> compare with Fig. 2a only.

with:

> The two published figures therefore differ in instance, normalization or stopping rule, and
> the paper does not say which. We compare with Fig. 2a only.

### P8. §8.2: the shift cost is a two-point secant (PARTLY)

Replace:

> The cost is measurable:
> at 7 λ the certified bound moves by 2.7 × 10⁷ per unit of δ, so δ = 2 × 10⁻⁸ costs 0.54 of
> 43.6 and δ = 10⁻¹⁰ costs 0.003. The values of Table 2 use δ of 10⁻¹⁰ to 2 × 10⁻⁸. At
> Im χ = 10⁻⁴ the sensitivity is thousands of times larger (7.6 × 10¹⁰ per unit of δ at 4 λ),
> which is why the low-loss per-pixel values need δ near 10⁻¹² and stop at small sizes.

with:

> The cost can be large. At 7 λ the two solves of Table 2, at δ = 2 × 10⁻⁸ and 10⁻¹⁰, certify
> 43.623 and 43.083, a slope of 2.7 × 10⁷ per unit of δ. Extrapolated linearly to δ = 0, the
> δ = 10⁻¹⁰ value carries about 0.003 of shift. The other values of Table 2 use δ of 10⁻¹⁰ to
> 2 × 10⁻⁸; the slope was not measured at those sizes, and the 4 λ value at δ = 2 × 10⁻⁸ may
> carry about 1%. At Im χ = 10⁻⁴ the slope is thousands of times larger (7.6 × 10¹⁰ per unit of
> δ at 4 λ) and not linear: at 3 λ, δ = 1.5 × 10⁻⁸ certified 36,107 where δ = 3 × 10⁻¹²
> certified 687.16. This is why the low-loss per-pixel values need δ near 10⁻¹² and stop at
> small sizes.

Add a Table 5 note: "The 2 λ pair was solved at δ = 10⁻⁸ on λ/40 and 10⁻⁹ on λ/120, so part of
its change may be the shift."

### P9. §2: the exclusion paragraph mis-describes [2] and [3] (NEW PROBLEM)

Replace:

> Table 1 leaves out two kinds of earlier bound. Bounds from weaker relaxations, such as the
> diagonal dual of Angeris et al. [2], have been computed at 63,001 variables. Bounds from one
> or a few global conservation laws [3–5] cost far less and are looser. Neither keeps the
> per-pixel constraints that make the relaxation strong.

with:

> Table 1 leaves out two kinds of earlier bound. Angeris et al. [2] and a 2021 follow-up keep one
> multiplier per pixel but solve a weaker, diagonal dual, which reaches 63,001 variables.
> Bounds from conservation laws over the whole region or a few subregions [4, 5] cost far less
> and are looser. Kuang and Miller [3] impose local conservation laws, which approach the
> per-pixel relaxation and which Kuang's thesis [11] places below about a thousand unknowns with
> standard interior-point methods. Neither of the first two kinds solves the per-pixel
> semidefinite relaxation.

Add the 2021 reference (Angeris, Vučković, Boyd, Opt. Express, arXiv 2011.08002) after checking
it against Crossref.

### P10. §3.2 "What is proven": bundle accounting and "common" (PARTLY)

Replace:

> It passes on 36 of the
> 44 bundles. The other 8 are in the dense form, which has no sparse problem file to
> rebuild; they include the per-pixel values 687.16 and 1.6531 of Table 3.

with:

> It passes on all 36 bundles that store a sparse problem file. The other 8 store none: four
> are emitter bundles in the dense or SDPA form, including the per-pixel values 687.16 and
> 1.6531 of Table 3, and four are mode-converter bundles outside this paper.

Replace "and Section 4.5 shows that this failure is common." with "and Section 4.5 gives three
cases of it from this work."

Confirm "rebuilds the operator with its own code" against `audit/spec_check.py` before keeping
it. If the script imports the builder, write "rebuilds the operator from the grid description".

### P11. §8.1: circular passivity sentence (NEW PROBLEM)

Replace:

> We
> did not record this passivity count for the other instances; a certificate on an instance is
> itself evidence that the instance admits one.

with:

> We did not record this passivity count for the other instances. A certificate proves the
> bound for the file as given; it does not show that the file's absorbing layer is passive.

### P12. §4.2: "Two full solves" (minor inaccuracy)

Evidence: `docs/cost-to-frontier.md` 2(a), "stopped at iteration 47 (\$23.74)".

Replace "Two full solves ran, the first to a duality gap of 1.1 × 10⁻⁶ in 4.4 hours, and the
certifier refused the multipliers of both." with "Two solves ran. The first reached a duality gap
of 1.1 × 10⁻⁶ in 4.4 hours, and the second was stopped at iteration 47 on the same path. The
certifier refused the multipliers of both."

### P13. §6: design wording (PARTLY)

- Replace "Our designs have Q of 17,000 to 72,000." with "Our designs have Q of 16,600 to
  71,600; the 2 λ figure is from a closely related mask."
- Replace "which is hundreds of linewidths" with "which is about 290 linewidths".
- Replace "The fixing schedule cannot be cut short: stopping it with 6% of the pixels still free
  cost up to 8% of η at 3 λ and 17% at 10 λ." with "In single runs, stopping the fixing schedule
  with 6% of the pixels still free cost up to 8% of η at 3 λ, where the shortened run was still
  climbing at its time limit, and 17% at 10 λ."
- Replace "part is the searches that ran out of time" with "part is the searches, which stopped
  on time limits at 4 to 6 λ and searched only a 14,000-pixel subset at 7 and 10 λ".
- In §8.9 add "and a 16-vCPU machine for the 10 λ design".

### P14. §5.3: projections (PARTLY)

- After "for 14 to 22 hours" add: "Re-projected from the measured 10 λ iteration time of 255 s,
  the range is \$116 to \$215 and 14.5 to 27 hours."
- Replace "The memory of one GPU limits the constraint count to between 100 and 235 at that
  size" with "The memory of the 141 GB GPU these prices assume limits the constraint count to
  about 185 at that size (100 on an 80 GB card, 235 on a 180 GB card)".

### P15. §4.5 cuLoRADS sentence (unsupported)

Replace:

> The solver was not wrong about the
> primal problem; its dual at default settings was far from feasible.

with:

> At default settings it stopped at its rank cap and reported the problem solved, with a dual
> far from feasible.

And replace the section's opening "a number that a converged solver had reported" with "a
number that a solver had reported as solved".

### P16. Table 6 cells that do not match the paper's values (NEW PROBLEM, minor)

Add a note: "The 4 λ few-constraint cell at Im χ = 10⁻² is a 4-minute run that certified 27.614;
the 27.608 of Table 4 came from a 60-minute run on a smaller GPU. The 3 λ few-constraint cell at
Im χ = 10⁻² is a timing run with no reported value." Or replace the 4 λ cell with the 60-minute
run's cost.

### P17. Table 1 Morrison cell (PARTLY)

Replace "None stated; the solution seeds a design and no bound value is reported" with "None
stated", and move "the solution seeds a design and no bound value is reported" into the Method
cell.

### P18. Smaller caption and citation fixes

- Fig. 4 caption: add "The dashed segment joins a per-pixel value to a blended one and is not a
  measured trend."
- Fig. 9 caption: add the side length in wavelengths for each panel ("3 λ, 7 λ and 10 λ across")
  in place of a scale bar.
- §2: cite cuLoRADS (Han, Lin, Liu, Chen, Deng, Ge, Ye, arXiv 2407.15049) after "we tested one".
- Abstract: replace "Each reported number is a proven bound on the discrete model" with "Each
  reported bound is proven for the discrete model", and "the size at which the growth law
  bends" with "a model of where the growth law bends".
- `claims.md`: delete "the gap grows with size" from B9 and mark B11's first item as withheld.

## 3. Items that need more than text

Admitted in the response: passivity count per instance, solver primal values per Table 4 row
(one exists in `docs/constraint-selection-survey.md`), a timing pass at one code version, the
Section 6 search at Im χ = 10⁻², the antenna QCQP references, commit hashes, certifier build per
bundle, the rim zoom, and the [HOLD] items.

Not admitted: the per-headline-value table (§5 item 2), the Princeton sensitivity table (§5
item 5), proof cost in Fig. 7, cost per certified value including failures, and the figure fixes
for Fig. 2 (label in the margin), Fig. 4 (dashed segment) and Fig. 8 (legend over data).
