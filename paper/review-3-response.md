# Response to round three (review-3-claude.md, review-3-codex.md, audit-3.md)

2026-11-22. Round three was three independent readers of the third draft: a cold Claude
referee (Opus), a cold Codex referee (gpt-6.2-astra) working from the same brief
(`review-3-brief.md`), and a number audit (Sonnet). Both referees recommended major
revision. The audit found no wrong number (about 450 agree), two statements without a
source and nine loose wordings. The fourth draft of `paper.md` is the result.

## Changes that came from the Codex review

| Point | What was done |
|---|---|
| Table 4 was a selected set of pairs (C1) | It is now titled "Selected comparisons", states the selection rule, and adds the 3 λ higher-loss pair, where the few-constraint value (20.690) is 0.03% below the per-pixel one (20.695). The abstract and Section 7 say "−0.03% to +1.4% in four comparisons". The "up to 1.2%" ceiling is replaced by the solver's primal estimate with its residual and "the gap is unknown". Not added: the 2 λ low-loss stock-code value (224.98), because docs/gcd-calibration.md lists that run as not certified. |
| Rounding broke the printed inequalities (C2) | Every certified bound in the tables and text is now rounded up at the displayed precision (43.084, 43.624, 687.17, 4.5734, 56.404 and so on), and Section 3.1 says so. The 1 λ bracket is printed as 4.5729 to 4.5734. The ladder figure's label is rounded up too. |
| Designs and bounds on different absorbing layers (C3) | Tables 3 and 7 and three figures now score each design on the layer of the bound it is divided by. The 10 λ share becomes 53% (1,775.4 against 3,376.7). The headline is "53% to 88%". The 0.18% sentence now describes what it measures. |
| Chao comparison diagnosed more than the evidence allows (C4) | Section 4.3 says "our reconstruction", states the bracket and stops at "we cannot reconcile". "Up to 10 constraints" is limited to their size study. |
| Certificate stated loosely (C5) | Section 8.2 has the displayed dual condition and the weak-duality step. Section 8.6 gives the inertia count (r + p), the n − r dimension, the sufficiency of the test, and "if the test fails". Section 3.2 no longer compares a matrix residual with a percentage. |
| Shift sign (C6) | Section 8.2: the solvers require F(y) − δI ⪰ 0; the slope is called a secant; the low-loss shifts are 3 × 10⁻¹² to 3 × 10⁻¹¹; δ is distinguished from σ and from the correction. |
| Costs not tied to runs (C7) | The 3 λ few-constraint cell is now a recorded run (297 s, \$0.33). Table 6 is "selected runs", with notes on the 7 λ cell and the low-loss 3 λ per-pixel solve. The cost caption says the circles at two-run sizes are geometric means, that the 7 λ higher-loss run is on the axis family, and that the triangle prices the per-pixel solve alone. |
| Fit and extrapolations (C8) | Section 5.2 words the fit as a fit and says what its error is. The CPU-against-GPU comparison is removed. The 10 λ point has its own marker in the time figure. Section 5.3 states the iteration counts and makes the 14 λ fit conditional. The 20 λ figure is "single-GPU time". |
| Prior-art ceiling without a unit (C9) | The abstract states Gertler's 8,400-row lens in its own unit. The heading is "We found no proof, with rounding errors bounded, of a reported bound". The Angeris row is "semidefinite relaxation of an efficiency metric". |
| Symmetry and passivity (C10) | Section 3.1 says the parts per million are of the reduced operator and that few-constraint multipliers are feasible for the per-pixel dual. Section 4.2 calls 55.550 a valid bound on the per-pixel relaxation found by blending two searches. Section 8.1 describes the six directions as a property of the direction the solver and the correction use. "Will need" is "may need". |
| Seed needs a hypothesis (C11) | Section 8.8 gives the real least-squares formula with the total field and says when the seed is an optimal design. |
| Seeding comparison budgets (C12) | Section 6 says the budgets were not matched and gives the matched-schedule factor at 2 λ (1.4). The share figure plots the four-step 2 λ design on the line and the extra-cycle design as a separate marker. The Q sentence no longer says what the bound measures. |

## Changes that came from the Claude review

- **Growth exponent framing.** The abstract adds "the method's cost is cubic in the limit". Section 5.2 reports the per-iteration exponent 1.60 ± 0.02.
- **No external baseline.** Sections 5.2 and 7 say we have not run an established chordal solver on these instances. Running one is CPU work that is not done.
- **The withheld comparison leaked.** The cuLoRADS case used the withheld mode-converter problem. It is out of Section 4.5, and the draft box says so.
- **"The benchmark itself"** is now "our reconstruction of the benchmark".
- **The 56.404 value's 1.0% correction** is disclosed in Section 4.2, and the 7 λ correction in Section 4.1.
- **The "3.6 s" it called a transcription error is right.** 3.60 s is the double-precision figure; 2.35 s is the mixed-precision phase (docs/l1-ldos-route.md, "Round 4"). The text now says "in double precision".

## Audit 3

Fixed: "about ten million" is "8.7 to 21 million"; the thin-lens inference is deleted; the
parts per million are attributed to the reduced operator; "a similar few parts per million"
is "an amount we did not measure"; the pipeline-mistake sentence separates the confirmed
case from the diagnosed one; "comparable speed" is "slower by a factor of about 1.7"; "up
to 8%" is "at least 8%"; "isolated pixels" is "about a tenth of the material".

## Not done

- A run of an established chordal solver (MOSEK or Morrison et al.'s code) on one of our
  instances, for a baseline. CPU only; needs a licence or their code.
- Restructuring: definitions ahead of the prior-work table, one provenance table for every
  headline number, the grid section moved to limits (both referees suggest versions of
  this).
- A displayed primal QCQP. Section 8.2 has the pixel identity and the dual condition only.
- Figure items: the offset-family source position in Figure 1, a zoom of the rim, plotting
  both few-constraint prices as separate points.
- Needs compute: the 10 λ solve on the symmetric file, a controlled timing pass, the 14 λ
  fit test.

## Three rounds in a row at "major revision"

Each round found problems of a new kind: round one overclaiming, round two scope and
symmetry, round three selection, rounding direction and like-for-like ratios. The audits
went from 11 wrong numbers to 2 to 0. The remaining referee objections are increasingly
about what the evidence can support in principle, which is the kind of question an outside
physicist should now weigh in on.
