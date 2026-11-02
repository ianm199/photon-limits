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

## Builder result (2026-11-02): the falsifier fired

R_ε did not shrink. The auxiliary SDP gives the same trace bound for every weight we tried:

| LP weight ε | certified λ_Q | λ_min(S) | R_ε (rounded up) |
|---|---:|---:|---:|
| 1 (g1-modeconv-60x96) | 2277.9073 | −8.6e-12 | 2300 |
| 1e-2 (g1-modeconv-60x96-wid1e-2) | 2277.9073 | −2.4e-11 | 2300 |
| 1e-3 (g1-modeconv-60x96-wid) | 2277.9073 | −2.9e-9 | 2300 |

The auxiliary optimum explains it. Its X has tr X = 2277.9, and the LP slacks sum to 3e-7. So
the largest tr X over the relaxation, R_X, is 2278 by itself. The slacks contribute nothing.
The relaxation contains points where the output field is very weak per unit of excitation:
α² = 1769.6 and the field part of the trace is 508.3. The physical L-BFGS design has
α² = 0.57 at the same b_scale. The CSDP optimum of the bound problem has tr X = 3.04, but
the trace bound must hold over the whole feasible set.

Validity argument. The weighted redundant constraint is tr X + ε Σᵢ sᵢ ≤ R_ε with
sᵢ = −tr(Aᵢ X). `builder/trace_bound.py` certifies a dual point of
max tr(M X) s.t. tr(Q X) = 1, tr(Aᵢ X) ≤ 0, X ⪰ 0, with M = I − ε Σᵢ Aᵢ. For every feasible X,
tr(S X) ≥ −eps·tr X. That gives tr(M X) ≤ λ_Q + eps·tr X ≤ λ_Q + eps·tr(M X), because
tr(M X) = tr X + ε Σᵢ sᵢ ≥ tr X. So tr(M X) ≤ λ_Q/(1 − eps) ≤ R_ε for every feasible X.
The constraint is redundant for the SDP, and it holds for every physical design. The same
text is in each instance's JSON provenance.

The weighting makes certificates worse whenever the LP block of F(y) is slightly
negative. The certifier then needs t = |l_LP|/ε. Existing duals, all certified on the new
files (`runs/20261102T014500Z-cpu-g1-wid-recertify/summary.tsv`):

| Dual | g1-modeconv-60x96 | -wid1e-2 | -wid (ε = 1e-3) |
|---|---:|---:|---:|
| CSDP (cpu) | 0.978645 | 0.978684 | 0.979041 |
| cuLoRADS 004341Z | 0.978709 | 0.978709 | 0.979072 |
| cuLoRADS 011047Z | 0.978666 | 0.978684 | 0.979041 |
| cuLoRADS 003035Z (unconverged) | 83.85 | 83.93 | 84.75 |
| solver-rs f64 best | 0.979700 | 0.979700 | 0.979700 |
| solver-rs f64 final | 0.980017 | 0.980017 | 0.980017 |
| solver-rs f32 final | 0.982561 | 0.982561 | 0.982561 |

No dual improves. Solver-rs duals are unchanged because their LP block is feasible and
R_ε = R. CSDP and cuLoRADS get worse because their LP blocks hold entries near −5e-8.

What could still help. Weighting α² down in the SDP block, say diag(1, ..., 1, w_α), cannot
push R below the largest field-part trace over the relaxation. At the auxiliary optimum
alone that part is 508. So that route gains at most about 4.5x. A larger gain needs a
tighter relaxation that bounds α. One example is a valid lower bound on output power per
unit of excitation. Another is the per-pixel equality Im(conj(yᵢ) zᵢ) = 0 from
docs/g1-formulation-questions.md, question 3. Both change the bound problem, so a bounds
expert should check them first.
