# Response to round two (review-2.md, audit-2.md, review-1-verification.md)

2026-11-22. Round two was three independent agents on the second draft: a cold referee read
(Opus, did not see round one), a full number audit (Sonnet), and a check that the round-one
fixes landed (Opus). The third draft of `paper.md` is the result. "Needs compute" means a
paid run; none is budgeted.

## What changed in the paper's claims

| Point | Source | What was done |
|---|---|---|
| The headline 78,961-pixel bound is not on the benchmark | review-2 O1 | The abstract, Section 3.1 and the top of Section 4.1 now say it is the mirror-symmetric variant at the higher loss, and that at the benchmark's loss the per-pixel bound is proven to 3 λ, 14,400 pixels. The low-loss limit is in the abstract's open list and at the top of Section 4.3. |
| Mirror symmetry is a cost lever the comparisons ignored | review-2 O2 | Section 3.1 states what symmetry buys (rows halved, factorization about 8 times cheaper, memory about 4 times) and that the file is only approximately symmetric. The 4 λ run without symmetry (2,908 s, \$3.22) is in Table 6's notes and in the time figure. "11 times faster" is gone; Section 5.2 gives three comparisons and says none is a clean ratio. Sections 5.3 and 5.4 say the projections assume symmetry. |
| The dense curve is the first GPU version of that solver | verification P1 | Section 5.2 and the figure caption say so and give the later version's per-iteration times. |
| Morrison et al. were undersold | review-2 O3 | Table 1 gives their sizes (8.7 to 21 million variables, 0.65 to 3.3 CPU-hours) and their own stated limit. Section 2 calls it the closest prior work to our sparse solver. The abstract says "published values reported as per-pixel bounds". The sizes bar chart is dropped from the paper, because its units could not be made common. |
| Gertler paraphrase | review-2 O3, audit-2 | "In our reading" plus their two stated reasons. "Interior point" removed from their Method cell. |
| Proof claim broader than Section 3.2 | review-2 O4 | Abstract: "proven for the problem file it was computed from … a floating-point check ties most problem files to the discrete model". Section 3.2 link 2 now accounts for all 8 bundles without the check. |
| "0.02% to 1.4%" | review-2 O5, verification P2, P3 | Three sizes, with the blend as a separate labelled row. Table 4 has the per-pixel shift and the constraint cap or count. The "at least" inference is replaced: the differences are between certified values and do not measure the gap between relaxations; the 4 λ solver primal (27.289) is given. The public code's k = 10 calibration on the same instances (4.6% to 12.6%) is added. |
| Size comparison with Chao et al. | review-2 O6 | "2.8 times the largest case the benchmark's authors report", and "we did not run the published code at this size". The Section 8.5 item about the reported dual value is deleted. |
| Section 4.5 overstated | review-2 O7, verification P15 | "Three cases", "reported as solved or had stopped on". cuLoRADS: rank cap, tolerance, rescale, and a sentence that this is not a fault in it. The two pipeline cases are called our own mistakes. |
| References [2] to [5] mis-described | review-2 O8, verification P9 | Section 1 cites [2, 3, 6, 27] for local constraints; Section 2 describes [2, 30], [4, 5] and [3] separately. Added [30] Angeris 2021, [31] cuLoRADS, [32] the LDOS predecessor, each checked against arXiv or Crossref. |
| Design claims | review-2 O9, verification P13 | "50% to 88%" is kept and explained (it is the four steps alone; 2 λ gives 101.7). The fall of the share with size now lists three possible causes. The abstract says "at Im χ = 10⁻⁴" and "the best bound we have". A grey design is not a binary filling, and the text says so. "Widens with size" is replaced. |
| Cost figure and text inconsistent | review-2 O10, verification P5 | The 10 λ per-pixel point is a triangle, "certified only as a blend". Section 5.1 states which failed solve is in Table 6. The abstract says "\$4.47 of GPU time at the rental price", and Section 8.9 gives the \$5.84 rental. The caption says the two lines are not like for like. |
| Cause of the 10 λ refusal stated as fact | review-2 O11 | Section 4.2 calls it our diagnosis, gives the evidence in one sentence, and says it is not confirmed on an exactly symmetric file. |
| Bundle coverage | review-2 O12 | "Each bound in Tables 2, 3 and 5 is stored as a bundle." Section 8.7 says about 26 of the 44 back numbers in this paper and that Table 4's few-constraint values have none. |
| Section 4.3 inference | review-2 O13, verification P7 | The 1 λ argument now uses the proven bracket [4.5730, 4.5733]. The Fig. 5 sentence concludes only that it does not describe our instance. |
| Certifier description | review-2 O16, verification P4 | 2-norm bound from entrywise bounds; equilibrated, augmented saddle matrix; assembly and shift rounding; trusted base. "Never corrects" is limited to the field form, and the 6 × 10⁻⁷ sentence is gone. |
| Shift cost | verification P8 | Section 8.2 says the slope is a secant of two solves, that it was not measured elsewhere, and that the 4 λ values may carry about 1%. Tables 2, 4 and 5 show δ. |
| Other audit-2 items | audit-2 | 971 constraints at 7 λ; "two solves", the second stopped at iteration 47; Table 6 notes on the 3 and 4 λ few-constraint cells; "same loss" fixed; Q wording; 16-vCPU price. |

## Done after Ian's reply (2026-11-22)

- **Title.** Now "Toward scalable computed bounds for 2D photonic design".
- **The CPU test of the 10 λ refusal** (review-2 O11). An exactly symmetric 10 λ problem file
  was built and the stored per-pixel multipliers were run through the certifier on it. It
  refused them, with two failing directions where the original file has one. No unblended
  10 λ bound came of it. Section 4.2 reports the test. Details are in `STATUS.md`.

## Not done

- A CPU model check of the dense 3 λ low-loss file (review-2 O4).
- One table mapping every headline number to its instance, shift, checkers and bundle
  (review-2 structure; review-1 section 5 item 2). Tables 2 to 4 now carry most of it.
- Moving Section 4.6 and the cuLoRADS case, and trimming Section 6 (review-2 structure).
- Figure items: a zoom of the rim in the designs figure, a scale bar, the 1.5 and 2.5 λ
  published readings, the 43.623 point on the ladder.
- Needs compute: a timing pass at one code version, an offset-family timing at 7 λ, the 10 λ
  per-pixel rerun, grid refinement above 2 λ.

## What has not been checked

The third draft has had no independent review or audit. Each round so far found real
problems in the text the previous round produced.
