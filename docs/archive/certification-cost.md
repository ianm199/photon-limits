# Certification cost: why GPU duals must be feasible to about 1e-8

> Archived 2026-11-03: the R × δ cost is summarized in HANDOFF.md, "Instance contract notes", and strictly feasible duals removed R from certification (docs/r-reduction.md).

The certifier repairs an infeasible dual y by raising the identity-direction
multiplier. That raises the bound by R * delta, where -delta is the most
negative eigenvalue of F(y) and R is the identity direction's cost.

For `g1-modeconv-60x96` (CSDP certified 0.978645), R = 2300.

| delta | added to the bound | certified bound |
|---|---|---|
| 5e-5 (cuLoRADS default tolerance on tiny instances) | 0.115 | about 1.09, above the trivial bound 1 |
| 1e-6 | 0.0023 | about 0.981 |
| 1e-7 | 0.00023 | about 0.9789 |
| 4e-8 | 0.0001 | about 0.97875 (G2 pass line) |

Ways to shrink the cost:
1. Tighter solver tolerance. G2 tests cuLoRADS with --phase2Tol 1e-8.
2. A smaller valid trace bound R. builder/trace_bound.py gives 2300. A tighter
   physical argument cuts the cost in proportion.
3. A final fp64 dual-feasibility polish on y before certification.
4. A solver whose stopping rule is the certified bound c^T y + R * max(0, delta),
   instead of standard DIMACS residuals.

For the Rust solver spike: design the stopping rule and a polish step around
this, and say whether a standalone "polish and certify" tool that takes any
solver's y would capture most of the value without a full custom solver.
