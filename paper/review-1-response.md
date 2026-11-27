# Response to the internal referee review (review-1.md) and the number audit (audit-1.md)

2026-11-22. Each line says what changed in `paper.md`, or why nothing did. "Needs compute"
means the fix needs a paid run, and none is budgeted.

## Referee, major objections

| # | Objection | What was done |
|---|---|---|
| 3.1 | "Proof" is stated for the physics and holds for a file | Abstract now says "a proven bound on the discrete model". Section 3.2 has a "What is proven, and what is not" paragraph with the three links and the 36-of-44 count for the physics check, naming the two Table 3 values that lack it. Section 4.6 states the low-loss grid dependence is nearly untested. Section 7 "Trust" repeats it. Passivity was not recorded for every instance; Section 8.1 says so. A passivity count per instance is CPU work nobody has done. |
| 3.2 | Figure 6 compares a pre-asymptotic exponent with a quoted asymptotic rate | The wedge is gone. Figure 6 now plots our own dense solver's measured times beside the sparse solver. Section 5.2 gives the fit with a standard error (1.38 ± 0.06), the slopes between neighbouring sizes, and says the growth steepens. The "three against eleven to sixteen" sentence is deleted. |
| 3.3 | "Routine" and "a matter of renting a larger machine"; projections | Both phrases are deleted. Section 5.4 now ends with what was shown. Section 5.3 says the 14 λ host could not be rented and that a finished solve need not certify. Figure 7 stops at 20 λ; the 30 and 40 λ per-pixel figures are reduced to one sentence with the 26 TB matrix. Section 5.1 reports proof time, the failed 10 λ solves (\$34 and \$24) and the project total (about \$505). The few-constraint memory limit at 40 λ is stated. |
| 3.4 | "Within 1.4%" is a lower bound on the gap; Table 4 mixes unlike pairs | Abstract and Section 4.4 now say the certified few-constraint value lies 0.02% to 1.4% above the certified per-pixel value, and that the true loss is at least that. Table 4 has the constraint count, puts the blend row last and labels it, and states that both values of a row share one absorbing layer. "The gap grows with size" is deleted. Section 8.2 gives the cost of the solver's shift as a number. Not done: solver primal values per row (they are in run folders and were not collected). |
| 3.5 | The Princeton comparison rests on an unconfirmed instance | Section 4.3 now says the offset is not a clean measurement and gives both reasons, including their Fig. 5 values (864 to 1,052 at 4 λ against our design at 995). "Published work stops here" is now "largest published case". Section 4.2 says "as its public code builds it". **Still [HOLD].** |
| 3.5 | Table 1 says Princeton reports no run time | The referee was right and yesterday's correction was wrong. The paper's text gives no time, and its Fig. 5 decodes to 3,751 s for 4 λ. Table 1 no longer makes a timing statement. The explainer's row is restored ("About an hour at 4 λ, read off the paper's Fig. 5"). Ledger row A7 is corrected. |
| 3.6 | The Stanford item and the "wall" column | The Stanford item is removed from the paper until its authors have seen it; the draft-status box says a comparison is withheld. The column is now "Limit the authors state" and holds only their words. cuLoRADS is named with its tuned result (0.9787). |
| 3.7 | Design claims too strong | Abstract: "binary designs on the grid at 52% to 88% … at 3 wavelengths the bound is within 13% of a binary design". Section 6 has a design table (Q, fill, how the last step ended), the 2 λ provenance, a "These designs are not devices" paragraph with the λ/120 result at the original frequency, and a caveat on the Chao and Shaker comparisons. |
| 3.8 | Checker statements contradict each other | Section 7 fixed (56.403 has two checkers). "22 of 44" removed. Section 8.6 now states the 6 × 10⁻⁷ difference, the trusted base and the common-mode limit. "How this work was produced" has a draft. **New evidence:** the second checker was run on the 2, 3, 5 and 6 λ ladder values on the desktop; results are in Table 2. |
| 3.9 | Thin statistics | Standard errors and neighbouring slopes are given; the seeded-versus-blank factor now says "one to three runs per case" and that blank starts were stopped while improving; the 8% is "up to 8%". One clean timing pass needs compute. |
| 3.10 | Table 1 is selective; one premise contradicts our own data | A paragraph names the two excluded kinds of bound, with the 63,001-variable case. The dense-method paragraph now reports our own dense solver at 25,600 pixels. "About nine times" is deleted. Units are flagged in the table text and the figure. Not done: the antenna QCQP literature (the reference could not be verified through Crossref in this pass). |
| 3.11 | The figure of merit at low loss needs context | Section 6 has a paragraph on Q with two bandwidth references [25, 26]. The wrong "0.05% wide" is deleted. Section 4.6 notes 16 cells per wavelength in the material. |
| 3.12 | Moderate-loss ladder: weaker search, widening gap | Table 2 has the 10 λ row and says which search made the designs. Section 4.1 has a paragraph on the widening gap. Running the stronger search at this loss needs compute (CPU, about \$15). |
| 3.13 | The 7 λ cost and the 7 λ value come from different runs | Table 2 has both 7 λ rows, and Section 4.1 gives both times and costs. The abstract quotes the 67-minute run. |

## Referee, smaller issues

Done: the constraint operator is B and the solver's shift is δ; "line source"; generalized
constraint descent is named; "the field's tutorial" is "a 2026 tutorial of the field";
"thousands to billions" is gone; the two meanings of "safety margin" are separated; the
relaxation is cited [27] and "stronger relaxations exist" is stated; the inertia argument
[28] and verified positive definiteness [29] are cited, and the factorization is described
as an untrusted witness; GPU solvers are acknowledged; figure fixes (pipeline arrows and
the physics check, geometry label 0.1875 λ, share legend, cost ticks, size labels).

Not done: a zoom of the rim in the designs figure; why the factorization is unpivoted;
double-word arithmetic references; commit hashes for the two public codes; certifier build
per bundle. The hollow-marker encoding is left for Ian (see STATUS.md).

## Audit (audit-1.md)

All eleven mismatches are fixed in the text: the Table 4 bundle statement, both Section 7
contradictions, the one-checker explanation in 8.6, the layer statement in 8.1, "seven
designs" now points at Table 7, the 2 λ provenance and vCPU wording, the margins in 8.5, the
two 7 λ runs, and the three few-constraint projections (now \$35 to \$53, about \$100 to
\$190, about \$200 to \$450, with the derivation in `paper/data/costs.json`). The loose
wordings it listed are fixed where the review also raised them; the supernode counts, the
"two rows per orbit" wording and the 2-to-23 range are corrected.

## What a second review round should check

The text changed a great deal in this pass. It has been rebuilt and read once by the author
agent. It has not had a second independent review or a second number audit.
