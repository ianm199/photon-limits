# docs

| Topic | Docs |
|---|---|
| Computing a larger bound: commands, cost per size, limits, open problems | scaling-guide.md |
| Tight interior point (ipm/): method, certified results to 4λ, options, cost table | l1-ldos-route.md |
| Completion interior point and mirror symmetry (completion/, ipm `--mirror`) | ml-systems-tricks.md, overnight-2026-11-03.md |
| Field form of the LDOS SDP, and the archived dense-X field IPM | sparse-ldos-ipm.md |
| Fast GCD (gcd/) and its calibration against the tight bound | gcd-fast.md, gcd-calibration.md, gcd-certified-ldos.md |
| Certificates: sparse mode, the R cost, the correctness audit | sparse-certificate.md, r-reduction.md, correctness-audit.md |
| Why the low-rank solvers stall | inner-solve-prior-art.md |
| Choosing and aggregating constraints: literature survey, the restricted interior point on GCD's subspace, falsifier runs at 1λ–4λ | constraint-selection-survey.md |
| Gates G1–G7 | g1-formulation-questions.md, g1-weighted-identity.md, g3-gpu-type.md, g4-ldos-anchor.md, g5a-stanford-scaling.md, g5b-princeton-reference.md, g6a-dense-certifier.md, g6a-frontier-plan.md, g7-open-release.md |
| Mode converter past 400 px: no trace bound for purity, the phase-plus-floor formulation | modeconv-frontier.md |
| Binary designs under the bounds | design-floors.md |
| Draft for Ian to send | friend-note-draft.md |

archive/ holds docs for archived code (solver-rs, its GPU work) and two superseded
notes; each starts with a line saying why and where the current material is.
