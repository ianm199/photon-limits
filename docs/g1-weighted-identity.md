# G1: a weighted identity direction would cut the certificate cost

Ian approved this request on 2026-11-02. It asks the builder for a G1 variant.
The certifier stays as it is.

## What the CSDP optimum shows

In CSDP's G1 solution (`runs/20261102T000121Z-cpu-g1-modeconv-60x96-csdp/csdp.sol`),
the redundant constraint tr X + Σᵢ sᵢ ≤ R = 2300 is tight, but almost all of it is
slack:

| Part | Value |
|---|---:|
| tr X (801×801 block) | 3.04 |
| α² (X₈₀₁,₈₀₁) | 0.19 |
| Σ sᵢ (LP slack block) | 2296.96 |
| total | 2300 |

The identity direction is F₈₀₂ = I on both blocks. So the certifier charges
R = 2300 per unit of the most negative eigenvalue δ. In every G1 certificate so
far, that eigenvalue sits in the 801×801 block, and the LP block of F(y) is
already feasible:

- the cuLoRADS run-A certificate: LP λ_min = +1.8e-4;
- the solver-rs certificates: the shift t came entirely from block 1.

So 99.9% of R pays for a block that needs no repair.

## The request

Build a G1 variant whose identity direction is I on the SDP block and ε on the
LP block. Its redundant constraint is tr X + ε·Σᵢ sᵢ ≤ R_ε, and `trace_bound.py`
computes R_ε for the same QCQP with the weighted objective.

- The certifier computes t per block, as max_b (−λ_min,b / d_b). A feasible LP
  block contributes nothing, so the cost becomes about R_ε·δ_sdp.
- R_ε ≈ R_X + 2300·ε, where R_X is the largest tr X over the relaxation. With
  ε = 1e-3 and R_X near 10, the cost on solver-rs's existing dual
  (δ = 4.5e-7) falls from 1.04e-3 to about 6e-6. That passes the G2 line
  (0.97875) with no polish.
- The certifier needs d_LP = ε > 0, so the direction stays positive definite.
  A slightly negative physics multiplier yᵢ (LP block entry −1e-9) then costs
  1e-9/ε × R_ε. That is negligible at ε = 1e-3.

## Falsifier

R_X is unknown. tr X* = 3.04 at the optimum, but the maximum over all feasible
X can be larger. If `trace_bound.py` gives R_X in the hundreds, the gain shrinks
to a few-fold. Then the solver-side polish matters again. My confidence that
R_X < 50 is 0.6.

The R_X solve is an SDP the size of G1 (CSDP took 19 min on the original), so
it belongs on a Sandbox CPU pod.
