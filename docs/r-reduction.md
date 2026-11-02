# Shrinking the certification cost R

Owner: rmath thread (prototypes in `rmath/`, results in `rmath/results/`).
Started 2026-11-02. Pod slot `rmath` (c8a.4xlarge).

## Summary

- **Strictly feasible duals take R out of certification.** A dual with
  F(y) ⪰ εI certifies with no identity correction. Moving an optimum into
  the interior costs exactly (δ + ε)·tr X*, where X* is the primal optimum,
  instead of R·δ. With a null-space polish of existing duals, every G4 and
  G1 dual we hold certifies with `correction.applied = false`, within 2e-6
  of its raw value (G4 imchi4 cuLoRADS 1.6530928, was 1.6540203; G1
  0.97864405, the tightest certificate of the g1-modeconv-60x96 relaxation). solver-rs now does this
  natively (`--strict-eps`).
- **The hard case passes at 1 λ.** At Im χ = 1e-4 on a λ/20 grid
  (R = 2.1e9), the identity repair turns η = 5.98 into 15.83. The strict
  certificate is 5.984816 (+5.7e-5).
- **tr X* decides 7 λ.** At Im χ = 1e-2 it grows slowly (5.6e3, 1.8e5,
  6.6e5 at 0.5, 1, 2 λ), so strict certificates should hold at 7 λ with plain
  fp64. At Im χ = 1e-4 it reaches about 2e9 at 2 λ, driven by loss-limited
  resonances that real binary designs also have (‖P‖² = 3.3e8). There the
  binding limit is solver accuracy, δ/c·y ≲ 5e-13, not the proof.
- **The identity direction itself can be 73x better at 0.5 λ.** The aux-SDP
  dual gives R = 15,798 against 1.15e6 for the θ rotation, within 1.25x of
  the best binary design. A 12-parameter smooth profile gets R = 20,897. But
  physical designs set a floor on any R: 3.3e8 at 2 λ and Im χ = 1e-4.
- **Princeton never repairs.** It reports the closed-form dual function
  zᴴZ⁻¹z at a multiplier with Z ≻ 0, so validity is automatic. It reports
  no tolerance, Cholesky check or rounding analysis.
- **One new constraint tightens a bound.** The per-pixel phase equality
  Im(conj(yᵢ)zᵢ) = 0 cuts the certified G1 purity bound from 0.97864405 to
  0.9770677. It is proven valid and the best design satisfies it to 1e-17.
  Non-conjugate pixel products (LDOS) are valid but change neither the
  bound nor R. Global power conservation, passivity, sub-region reactive
  power and source power coupling are already in the span and change
  nothing.

## What to change

1. **Solver (done in solver-rs 7a05eac):** solve with C − εI and certify the
   result directly. Pick ε about 3x the certifier's proof slack at that n.
   Measured slack at n = 801: 1.1e-12 to 1.4e-11.
2. **Certifier:** nothing is required. A strictly feasible y already
   certifies with t = 0. At 7 λ and low loss the proof needs the exact
   residual from docs/ml-systems-tricks.md once tr X* passes about 5e9.
3. **Builder:** no instance change is needed for the strict route. If the
   identity route stays as a fallback, replace the θ-rotated normalization
   with the aux-SDP dual (R 73x smaller at 0.5 λ), or with a low-order
   smooth multiplier profile above 0.5 λ.
4. **G6a:** run at Im χ = 1e-2 with strict duals. Treat Im χ = 1e-4 at 7 λ as
   out of reach until a solver converges at 2 λ, Im χ = 1e-4 (CSDP does not).
5. **Builder, G1:** add the per-pixel equality Im(conj(yᵢ)zᵢ) = 0 to the
   G1 family (prototype `rmath/build_g1_im.py`). It is the only change here
   that tightens a published-comparison bound: 0.97864405 to 0.9770677.
   Check the factor-2 question in docs/g1-formulation-questions.md first;
   this result uses the corrected coefficient.

## How Princeton handles validity

Source: Chao, Amaolo, Molesky, Rodriguez, arXiv 2504.10469 v1, read from the
arXiv TeX source (`main.tex`, `the_appendix.tex`). Section and equation labels
below are the source's. The TeX source carries no page numbers, so I cite
sections and equation labels. The companion paper arXiv 2510.01128 reports no
LDOS bound values (see docs/g5b-princeton-reference.md), so it adds nothing on
this point beyond one remark quoted at the end.

**The reported bound is the dual function itself, evaluated in closed form.**
Main text, Sec. II (Methods), eq. `dualopt`: the bound is
D(φ) = max_P f(P) + Σ φ_j C_j(P). For a quadratic objective, App. A.1 writes
the Lagrangian as Re(z(φ)ᴴ p) − pᴴ Z(φ) p, with
Z(φ) = O + U Σ_j (φ_R,j + i φ_I,j) I_j and U = χ⁻¹ᴴ − G₀ᴴ. The dual function is
then zᴴ Z⁻¹ z, the optimal polarization is p_D = Z⁻¹ z, and "this maximum is
finite if and only if Z ⪰ 0" (App. A.1, the equation after the Lagrangian).
App. B.1 defines D(φ) = ∞ whenever Z(φ) is not PSD. So every multiplier φ with
Z(φ) ≻ 0 gives a valid bound. Validity needs no repair step. It needs only two
facts at the reported φ: Z(φ) is positive definite, and zᴴ Z⁻¹ z was computed
accurately.

**How they keep Z positive definite.** The papers do not say how they test
Z ⪰ 0. They name no Cholesky test, eigenvalue check, margin or line-search
rule. The only boundary-avoidance device is a heuristic for choosing new
constraint directions. App. B.2.2 ("Avoiding semi-definite boundary") picks
each new generalized constraint v_{m+1} so that the smallest eigenvalue of Z
increases along it, by the Feynman–Hellmann derivative xᴴ U Diag(v) x
(eqs. `mineiggrad_sumform`, `opteig_angle`). App. B.2.3 combines that with the
steepest-violation phase (eq. `compromise_angle`).

**Tolerances and validity checks.** None are reported. The Fig. 2 caption and
App. B.4 say only that GCD ran "with up to 10 changing generalized constraints
until the dual bound converged". There is no stopping tolerance, no rounding
analysis, and no independent check of any reported bound.

**Low loss and the non-radiating null space.** App. B (opening paragraph) says
"for low loss χ the dual problem may be ill-conditioned", so first-order
methods converge very slowly. Their remedy is GCD: the inner problem keeps at
most about ten multiplier directions and uses second-order (Newton-type)
steps. Nothing in the text treats the null space of Asym(G₀) explicitly. Their
multipliers are general complex per-pixel weights, φ = Σ_k γ_k v_k with complex
v_k (App. B.1, eq. `dualB_V`). That is the same per-pixel complex multiplier
family as `rmath/direction.py`, so they can use reactive-power (Re U) terms per
pixel, which the θ-rotated direction cannot. The 2510.01128 remark (main.tex
line 909) is only that "for media with extremely low loss" a substitution "will
improve numerical stability".

**What transfers.**

1. Their bound never needs an identity-direction repair, because they report
   D(φ) at a strictly feasible φ. In SDP terms this is a strictly feasible
   dual y. That is exactly the route tested in "Strictly feasible
   certificates" below, and it works.
2. In our SDP, eliminating the normalization multiplier in closed form is the
   Schur complement of F(y) on the s coordinate:
   κ ≥ bᵀ Z⁻¹ b. A rigorous version needs a proven lower bound on λ_min(Z) and
   one linear solve with a residual bound:
   bᵀZ⁻¹b ≤ 2bᵀw − wᵀZw + ‖Zw − b‖²/λ_min(Z) for any w.
   I tested this first (`rmath/schur_repair.py`). It fails at the CSDP
   optimum, because the (P, P) block Z is itself singular there: the relaxed
   optimum X* has rank 5, not 1. The null-space polish below handles any rank.
3. Their validity rests on floating-point Cholesky and linear solves with no
   error analysis. Our certifier must prove the same facts with a rounding
   bound. At n = 801 a margin of 1e-11 was enough in plain fp64; the
   scaling to 78k is in the 7 λ section below.

## Strictly feasible certificates

### The idea

The certifier repairs an infeasible dual by adding t·F_ν, which costs R·δ.
R bounds tr X over the whole feasible set. A dual that is strictly feasible,
F(y) ⪰ εI with ε above the certifier's rounding bound, needs no repair. The
certifier proves F(y) PSD directly and reports cᵀy. R never enters.

Moving an approximate optimum into the interior costs about (δ + ε)·tr X*,
where X* is the primal optimum. The polish below makes that exact.

Two ways to get there. solver-rs now solves the shifted problem directly
(`solver-ldos --strict-eps E`, commit 7a05eac): it replaces C with C − εI, so
its dual satisfies F(y) ⪰ εI on the original file. That is the production
route. The polish below is the prototype that measured the cost identity on
existing CSDP and cuLoRADS duals. It is parked: it stays useful only for
repairing a dual that some other solver already produced.

### The null-space polish (`rmath/null_polish.py`)

1. At the solver's y, each block of F(y) has k near-zero eigenvalues (at most
   −δ), then a gap. Call their eigenvectors V. For an LP block, take the
   near-zero diagonal entries.
2. Solve the k(k+1)/2 linear equations Vᵀ A(ŷ) V = (δ + ε) I_k for the
   least-norm ŷ, where A(ŷ) = Σᵢ ŷᵢ Fᵢ. LP entries get their own deficit
   plus a margin of 1e-14.
3. Set y' = y + t ŷ with t found by bisection so that every block of F(y')
   has smallest eigenvalue at least ε. In every run t came out between 1.00
   and 1.12.

The cost has a closed form. The primal optimum lives on the near-null
subspace, X* = V W Vᵀ, and it satisfies tr(Fᵢ X*) = cᵢ. So for any solution ŷ,

    cᵀŷ = Σᵢ ŷᵢ tr(Fᵢ X*) = tr(Vᵀ A(ŷ) V W) = (δ + ε) tr W = (δ + ε) tr X*.

On G4 imchi4 the measured cᵀŷ was 5794.953 against tr X* = 5794.952 from
CSDP's primal (ε = 1e-10, before the δ term). The identity holds whether or
not ŷ is optimal, so the least-norm choice costs nothing extra.

At scale the polish needs no eigensolver. The low-rank solvers return the
primal factor V (n × r), whose range is the near-null space of F(y). The
equations need r(r+1)/2 adjoint applications A*(v_a v_bᵀ), which the solver
already implements, and one least-squares solve of size r(r+1)/2.

Precondition: a spectral gap. The polish moves only the near-null subspace,
so the rest of F(y) must sit well above t·‖A(ŷ)‖ times the off-diagonal
coupling. The bisection on t checks this directly. Measured gaps: 2.35e-6 on
G4 imchi4 (δ ≤ 2e-10), 6.8e-5 on G1 (δ ≤ 5e-8).

### Results at L = 0.5 λ (G4) and on G1

Every row below was certified by `certifier/bin/certify` with
`correction.applied = false`. The margin is ε = 1e-10. "Old" is the
certified value with the identity-direction repair (the run folder's
certificate.json). Costs are in physical units (η for G4, purity for G1).

| Instance | Dual | δ | tr X* | R | Polish cost | R·δ | Certified, polished | Certified, old |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| g4 imchi1 | CSDP | 5.8e-12 | 4,418 | 5.2e4 | 4.3e-7 | 2.7e-7 | 1.5951233 | 1.5951523 |
| g4 imchi2 | CSDP | 1.7e-13 | 5,623 | 4.0e5 | 5.2e-7 | 6.4e-8 | 1.6465722 | 1.6468170 |
| g4 imchi3 | CSDP | 1.2e-12 | 5,779 | 1.0e6 | 5.3e-7 | 1.1e-6 | 1.6524907 | 1.6531062 |
| g4 imchi4 | CSDP | 1.6e-12 | 5,795 | 1.15e6 | 5.4e-7 | 1.6e-6 | 1.6530918 | 1.6538060 |
| g4 imchi1 | cuLoRADS | 1.9e-11 | 4,418 | 5.2e4 | 4.8e-7 | 9.0e-7 | 1.5951234 | 1.5951530 |
| g4 imchi2 | cuLoRADS | 4.0e-11 | 5,623 | 4.0e5 | 7.2e-7 | 1.5e-5 | 1.6465724 | 1.6468317 |
| g4 imchi3 | cuLoRADS | 3.6e-11 | 5,779 | 1.0e6 | 7.2e-7 | 3.3e-5 | 1.6524909 | 1.6531382 |
| g4 imchi4 | cuLoRADS | 2.0e-10 | 5,795 | 1.15e6 | 1.6e-6 | 2.2e-4 | 1.6530928 | 1.6540203 |
| g1 60x96 | CSDP | 5.0e-8 | 3.04 + 2,297 (LP) | 2,300 | 1.2e-4 | 1.2e-4 | 0.97864405 | 0.97864497 |
| g1 60x96 | cuLoRADS 1e-10 | 9.0e-9 | 3.04 | 2,300 | 2.8e-8 | 2.1e-5 | 0.97864408 | 0.97866560 |
| g1 60x96 | cuLoRADS 1e-8 | 2.8e-8 | 3.04 | 2,300 | 8.7e-8 | 6.4e-5 | 0.97864415 | 0.97870915 |

- **The polished bounds sit within 2e-6 of the raw solver values.** The old
  repair added up to 1.0e-3 (cuLoRADS imchi4). Note that the certifier's
  actual old correction was larger than R·δ, because its Weyl step adds its
  own margin.
- **G1's relaxation gets its tightest certificate, 0.97864405**, from both CSDP and
  the cuLoRADS phase2Tol 1e-10 dual. The previous best was 0.9786458
  (solver-rs polish).
- **CSDP's G1 dual is the exception.** Its trace multiplier μ is −5e-8, so
  the LP entry that carries the 2,297 units of primal slack is negative.
  Fixing it costs 5e-8 × 2,297 = 1.2e-4, exactly the old cost. That cost is
  real: CSDP's raw objective 0.978529 was optimistic by that amount.
- **The certifier's rounding bound at n = 801**: proof slack 1.06e-12 to
  1.16e-12 on G4 and 1.41e-11 on G1. A margin of 1e-10 clears both with room.
- Files: `rmath/results/sf/` (polished y, polish JSON, certificate JSON per
  row; `g4_table.tsv`).

### The hard case: 1 λ at Im χ = 1e-4

The dense 1 λ instance at λ/40 (n = 3,201) is too large for CSDP: one CSDP
iteration did not finish in 25 minutes on the pod. I used the same geometry
on coarser grids, so that every instance has n = 801: 1 λ at λ/20 and 2 λ at
λ/10 (`rmath/build_coarse.py`, the builder's G4 formulation with the source
distance, margin and PML scaled). These grids change the physics, so the
bound values are not comparable with the λ/40 ones. They show how R and
tr X* behave.

| Instance | R (θ direction) | δ (CSDP) | tr X* | k | Identity repair | Polished, ε = 1e-10 | Raw η |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 λ at λ/20, Im χ = 1e-4 | 2.1e9 | 1.3e-13 | 6.27e5 | 9 | 15.83 | 5.984816 | 5.984759 |
| 1 λ at λ/20, Im χ = 1e-2 | 1.2e6 | 1.2e-13 | 1.77e5 | 9 | 4.494947 | 4.490958 | 4.490942 |
| 2 λ at λ/10, Im χ = 1e-2 | 1.1e6 | 3.2e-12 | 6.56e5 | 9 | 18.430191 | 18.412023 | 18.411962 |
| 2 λ at λ/10, Im χ = 1e-4 | 4.3e9 | 1.3e-8 | about 2.2e9 | — | 2,852 | fails | CSDP stalled |

- **Pass at 1 λ and low loss.** The identity repair at R = 2.1e9 turns
  η = 5.98 into 15.83. The polished dual certifies 5.984816 with zero
  correction, 5.7e-5 above the raw value. With ε = 1e-11 it certifies
  5.984765 (+5.8e-6), still with zero correction. The certifier's proof
  slack there is 8.9e-12.
- **Fail at 2 λ and low loss, for a different reason.** CSDP stopped at
  "reduced accuracy" with a 4% gap and δ = 1.3e-8. Its primal iterate has
  tr X = 2.2e9. The polish cannot help a dual that far from optimal. This is
  the solver failing at low loss, and it shows how large tr X* gets.
- At each converged point the near-null space had k = 9 vectors and a gap of
  5e-7 to 1.4e-6 above them.

### tr X* against L, and what that means at 7 λ

The strict route costs (δ + ε)·tr X* in c·y units. Two things must hold:

1. ε must exceed the certifier's proof slack. docs/g6a-dense-certifier.md
   (E2, E3) puts that at about 2e-13·c·y for plain fp64 on the real dual
   structure at 78k, and about 5e-15·c·y with an exact (Ozaki-class)
   residual. At n = 801 I measured 1.1e-12 to 1.4e-11 absolute.
2. The solver must reach δ < ε on the shifted problem.

For a 1e-3 relative bound, (δ + ε)·tr X* ≲ 1e-3·c·y. With ε at the proof
floor that is tr X* ≲ 5e9 for plain fp64 and ≲ 2e11 with an exact residual.
The solver then needs δ/c·y ≲ 1e-3/tr X*.

| L | Im χ = 1e-4 | Im χ = 1e-2 | Grid |
|---|---:|---:|---|
| 0.5 λ | 5,795 | 5,623 | λ/40 (G4, CSDP) |
| 1 λ | 6.27e5 | 1.77e5 | λ/20 (coarse, CSDP) |
| 2 λ | about 2.2e9 (CSDP stalled) | 6.56e5 | λ/10 (coarse, CSDP) |

The binary designs say the same thing at λ/40. The design with the largest
‖P‖² has 1.26e4 at 0.5 λ, 3.5e5 at 1 λ and 3.3e8 at 2 λ (Im χ = 1e-4). At 2 λ
that design is a loss-limited resonance: the same mask gives ‖P‖² = 3.3e8,
3.9e7, 7.4e5 and 2.7e4 at Im χ = 1e-4, 1e-3, 1e-2 and 1e-1. At 1 λ the
floor barely depends on loss (3.5e5 against 2.7e5 at 1e-2).

- **Im χ = 1e-2 at 7 λ: the strict route holds with room.** tr X* grows
  32-fold from 0.5 λ to 1 λ and 3.7-fold from 1 λ to 2 λ. A power law through
  the last two points (L^1.9) gives about 7e6 at 7 λ. Then even ε = 1e-8
  absolute costs 0.07 in c·y, and plain fp64 proof precision suffices.
- **Im χ = 1e-4 at 7 λ: the strict route likely fails, on solver accuracy.**
  tr X* is already about 2e9 at 2 λ, and loss-limited resonances set it.
  Plain fp64 proof precision is marginal at that size (2e-13·2e9 = 4e-4
  relative). An exact residual would cover the proof up to 2e11. But the
  solver would need δ/c·y below about 5e-13, which is at the edge of fp64
  arithmetic in the solver itself. CSDP already stalls at 2 λ.
- **Confidence.** 0.7 that Im χ = 1e-2 certifies at 7 λ by the strict route
  within 1e-3, if the solver converges. Falsifier: solver-rs's strict runs
  at λ/40, 1 λ and 2 λ, Im χ = 1e-2, showing tr X* above 1e6 at 2 λ. 0.75
  that Im χ = 1e-4 does not certify at 7 λ within 1e-3 by any route tested
  here. Falsifier: a converged 2 λ, Im χ = 1e-4 dual with tr X* below 1e8.
- **How to read tr X* off solver-rs's runs.** By the cost identity, two
  strict solves at ε₁ and ε₂ give tr X* = Δ(c·y)/Δε. The trace of the
  solver's own factor, ‖V‖_F², is the same number at convergence.

## Task 1: what sets R

R is the identity direction's cost, c_ν / λ_min(F_ν). Any valid direction
has R ≥ T*, where T* = max tr X over the relaxation's feasible set. The aux
SDP max{tr X : X_ss = 1, constraints, X ⪰ 0} computes T*. Its dual,
min κ s.t. κ E_ss + Σ_k y_k C_k − I ⪰ 0, is itself a direction:
F_ν = κ E_ss + Σ_k y_k C_k has λ_min ≥ 1 and c_ν = κ, so R = T*.
Every physical design x gives T* ≥ ‖x‖², so the largest ‖x‖² over binary
designs is a floor that no valid constraint can push R below.

### G4, L = 0.5 λ, Im χ = 1e-4

| Quantity | Value |
|---|---:|
| R, θ-rotated direction (builder, θ = −0.049) | 1.15e6 |
| R, θ = 0 | 1.1e9 |
| T* (aux SDP, base pixel constraints) | 15,798 |
| Floor: binary design with the largest ‖P‖² (greedy flips) | 12,632 |
| tr X* at the bound's optimum | 5,795 |

- **The aux-SDP dual cuts R 73-fold, to 15,798, with no change to the
  relaxation.** Its multipliers are general complex numbers per pixel, with
  |μ_j| between 50 and 85. The θ direction is one fixed phase for every pixel.
  Evaluated in the complex Hermitian form of `rmath/direction.py`, the aux
  multipliers scaled by 1 + 1e-6 give R = 15,798.003, so the direction is
  valid as a complex form as well. (CSDP stopped at "reduced accuracy" with
  λ_min(S) ≈ −1.9e-7 · scale; the 1e-6 scaling absorbs that.)
- **The relaxation is nearly tight on tr X.** T* is only 1.25 times the
  best binary design's ‖x‖². So no valid constraint can cut R at 0.5 λ by
  more than about 1.25x. At L = 0.25 λ the two agree to 1e-4
  (T* 3,085.97, design 3,085.63).
- **What the maximizer is.** The aux optimum X has rank 5 at 99% of its
  trace. Its top eigenvector carries s² = 0.986 and ‖P‖² = 11,051. It is not a
  design: at the median pixel, min(|P_j|, |χ ℓ_j|) / max(…) is 0.24, where a
  binary design has 0 at every pixel. 21% of its polarization energy lies in
  the darkest 10% of Asym(G) modes, and its radiated power is only 2.6% of its
  trace. So the relaxed worst case is a mix of a near-resonant physical-looking
  field and non-radiating content, and the pixel constraints already hold it
  to the physical scale.
- **The builder's claim needs a correction.** "Every bound on tr X built from
  the pixel conservation laws runs through Im χ/|χ|²" holds for the
  θ-rotated family, whose (P, P) block has λ_min = Im χ/|χ|² at θ = 0. It
  fails for general per-pixel complex multipliers. Those combine reactive
  (Re) and real-power (Im) pixel laws with different weights per pixel, and
  they penalize non-radiating patterns that are not resonances of an actual
  structure. The binary floor at 0.5 λ barely moves with loss
  (12,632 at Im χ = 1e-4, 12,361 at 1e-2, 10,156 at 1e-1).
- `rmath/direction.py` optimizes the per-pixel multipliers by first-order
  L-BFGS. It recovers T* at L ≤ 0.25 λ (3,085.98 vs 3,085.97) but stalls at
  6.5e5 at 0.5 λ from a θ start. The interior-point aux SDP is the reliable
  route.

### G1

The builder's aux SDP (docs/g1-weighted-identity.md) found α² ≈ 1,770 of the
2,278 trace: the excitation scale grows while the output stays weak. In
physical terms the relaxation admits a near-total cancellation of the output
field. At full size the best known design has ‖x‖² = 0.57 (b_scale 256). On a
coarse 8 × 8-pixel G1 (h = 1/24), the binary-free floor is 2.4e5 (the design
that minimizes output power), T* is 6.2e6, so the relaxation sits 26x above
anything physical. The per-pixel Im equality below removes part of that gap.

## Task 2: valid constraints

Adding a linear combination of constraints already present leaves the Shor
relaxation unchanged. So a candidate helps only if it lies outside the span
of the existing constraint matrices. That rules out most candidates at once.

### Candidates that are already in the span (no effect)

- **Global power conservation and the optical theorem (G4).** The sum over
  pixels of Im C_j is the optical theorem: (Im χ/|χ|²)‖P‖² + Pᴴ Asym(G) P equals
  the extinction. It is a combination of the pixel constraints.
- **Passivity of the design region.** Im χ ≥ 0 and Asym(G) ⪰ 0 are facts
  about the data. They make the optical theorem's quadratic form PSD, which
  gives the builder's trace bound (‖E_i‖|χ|²/Im χ)². No new constraint.
- **Reactive power or Sym(U) laws on sub-regions.** Each is a sum of the
  pixel Re C_j over the sub-region, so it is in the span.
- **Coupling the source's radiated power to the polarization.** By
  reciprocity the objective's vector is g_src = −0.00429 i · E_i exactly
  (checked to 5e-16). The dipole's power balance is then a per-pixel-phase
  combination of the pixel laws. In the span.

### Candidates outside the span

**C1. Non-conjugate pixel products (LDOS).** For every pixel j,
Re(P_j ℓ_j) = 0 and Im(P_j ℓ_j) = 0, where
ℓ_j = P_j/χ − (G P)_j − E_i,j s.

*Proof.* In a binary design each pixel is empty or filled. If it is empty,
P_j = 0. If it is filled, P_j = χ E_j with E_j = E_i,j + (G P)_j, which is
ℓ_j = 0 at s = 1. Either way every product of a real component of P_j with a
real component of ℓ_j vanishes. There are four such products. The G4 files
use two combinations, Re and Im of conj(P_j) ℓ_j. The other two are Re and
Im of P_j ℓ_j. In real coordinates x = (Re P, Im P, s) each is xᵀ C x = 0
for a real symmetric C, so ⟨C, X⟩ = 0 holds at X = x xᵀ. ∎

*Validity check.* Binary designs that maximize ‖P‖² and η, at every size
tested: relative violation at most 5e-18 (`ldos_study.py` "valid").

*Effect.* T* at L = 0.2 λ: 1,019 to 973 (floor 971). At 0.25 λ: no change.
The bound did not move at any size: 1.17447 at 0.2 λ, 1.26143 at 0.25 λ, and
1.6530912 at 0.5 λ, Im χ = 1e-4 (base and base + C1 agree to 2e-8). Parked:
C1 is valid but neither tightens the bound nor moves R by more than 5%.

**C2. Per-pixel phase equality (G1).** Im(conj(y_i) z_i) = 0 for every
pixel i.

*Proof.* A G1 design has one real θ_i ∈ [0, 1] per pixel, and
y_i = θ_i z_i, z = α b − G y. So conj(y_i) z_i = θ_i |z_i|² is real. The G1
files relax θ separately for the real and imaginary coordinate, so they do
not contain this equality. Summed over pixels it is the optical theorem for
the lossless contrast, α Im(yᴴ b) = yᴴ Asym(G) y. ∎

*Validity check.* The best known design (Julia L-BFGS, purity 0.965906):
max |Im(conj(y_i) z_i)| = 1.3e-17 in the instance scaling, with all 800 G1
inequalities satisfied to 8.5e-18 (`rmath/g1_design_check.py`). Optimized
coarse designs (max purity, max trace): at most 1.1e-16.

*Effect at full size: it tightens the G1 bound.* Instance
`g1-modeconv-60x96-im` (`rmath/build_g1_im.py`) is g1-modeconv-60x96 plus the
400 equalities, with the same trace direction (R = 2,300 stays valid,
because the equalities only shrink the feasible set). CSDP took 7 min on 12
threads and stopped at "reduced accuracy" (primal 0.9770677, dual 0.9769048,
δ = 7.1e-8). Both certificates agree:

| Certificate | Certified purity bound |
|---|---:|
| g1-modeconv-60x96 (no equality), best so far | 0.97864405 |
| g1-modeconv-60x96-im, identity repair | 0.9770686 |
| g1-modeconv-60x96-im, strict polish (correction 0) | 0.9770677 |
| Best known design (Julia L-BFGS) | 0.965906 |

The certified bound drops by 1.58e-3. The gap to the best design shrinks
from 0.01274 to 0.01116, by 12%. The aux trace value also falls, from 2,278
to about 744 (a CSDP iterate, not certified), so R for this instance could
be set near 750 after a certified aux solve.

On a coarse G1 (h = 1/24, 64 pixels) the same equality cut T* from 6.17e6 to
2.64e6 and the purity bound from 0.98312 to at most 0.9805 (not certified).
Best coarse design 0.97872.

### Candidates that do not apply

- **‖G‖ with |y_i| ≤ |z_i| (G1).** The inequality is already implied by the
  G1 constraints. It bounds ‖y‖ by α‖b‖/(1 − ‖G‖) only when ‖G‖ < 1, and G1
  has ‖G_design‖₂ = 11.0.
- **Cauchy–Schwarz on the source normalization.** It bounds the objective
  by ‖g‖‖P‖, which is the wrong direction for capping ‖P‖.

## Task 3: R against L

Each column is a cost per unit of negative eigenvalue for the identity
route. The floor column is the largest ‖x‖² = 1 + ‖P‖² found over binary
designs at λ/40 (greedy single-pixel flips, `rmath/phys_max.py`). Every valid
identity direction, under any set of valid constraints, has R at or above
the floor.

| L | θ direction, Im χ 1e-4 | θ direction, Im χ 1e-2 | Aux-SDP direction, Im χ 1e-4 | Floor, Im χ 1e-4 | Floor, Im χ 1e-2 |
|---|---:|---:|---:|---:|---:|
| 0.5 λ | 1.15e6 | 4.0e5 | 15,798 | 12,632 | 12,361 |
| 1 λ | 6.6e9 | 4.2e6 | not solved (n = 3,201) | 3.5e5 | 2.7e5 |
| 2 λ | 3.7e10 | 1.1e7 | not solved | 3.3e8 | at least 7.4e5 |

θ-direction values at 1 λ and 2 λ are the builder's (docs/g6a-frontier-plan.md).
The 2 λ floor at Im χ = 1e-2 re-evaluates the Im χ = 1e-4 mask, so it is a
lower bound only.

- **At 0.5 λ the best direction is 73x better than θ and within 1.25x of the
  floor.** The base pixel constraints already do almost all a valid
  constraint can do there.
- **At 2 λ and low loss, physical designs store ‖P‖² ≈ 3.3e8.** No
  constraint and no direction can bring the identity route's R below that.
  At 7 λ the floor will be higher. The identity route is finished at
  Im χ = 1e-4. At Im χ = 1e-2 the floor leaves at most about 15x of headroom
  under the θ direction at 2 λ.
- **Per constraint set:** C1 (non-conjugate products) moved T* by at most 5%
  where it was measured (0.2 λ and 0.25 λ; the 0.5 λ aux run for C1 was
  stopped to free the pod for bound solves). C2 (G1 phase equality) cut the
  full-size G1 aux value from 2,278 to about 744 (a CSDP iterate with primal
  and dual agreeing to 5 digits; the run was cut off, so not certified).

## Task 4: the identity direction above 0.5 λ

- **The optimal direction is smooth and low-dimensional.** At 0.5 λ the aux
  multipliers have phases between −1.48 and −0.75 rad (mean −1.25, an
  equivalent θ of about −0.27) and magnitudes 50 to 85, varying smoothly
  over the square. A uniform θ = −0.27 is not positive definite. Fitting
  log|μ| and the phase with 2D polynomials and re-optimizing only the
  coefficients (`rmath/smooth_direction.py`):

  | Polynomial degree | Parameters | R |
  |---:|---:|---:|
  | 0, 1 | 2, 6 | not positive definite |
  | 2 | 12 | 20,897 |
  | 4 | 30 | 19,992 |
  | 6 | 56 | 18,197 |
  | aux SDP (400 complex) | 800 | 15,798 |

  A 12-parameter profile gets within 1.3x of the optimum. Each evaluation is
  one Cholesky of an N × N complex matrix, so a profile search scales to the
  dense G6a sizes where the aux SDP cannot.
- **It cannot beat the floor.** With the floors above, the identity route
  stays at R ≥ 3.3e8 at 2 λ and Im χ = 1e-4. Use the strict route instead.

## Files and spend

- Code: `rmath/` (`qc.py` real-embedding helpers and CSDP driver;
  `ldos_qc.py` constraint sets; `null_polish.py` strict polish;
  `designs.py`, `phys_max.py` design floors; `direction.py`,
  `smooth_direction.py`, `aux_check.py` identity directions;
  `build_coarse.py`, `build_g1_im.py` instances; `g1_small.py`,
  `bound_sets.py`, `ldos_study.py`, `aux_coarse.py` studies; `pod/run_*.sh`).
- Results: `rmath/results/` (JSON, logs, polished duals, certificates).
  Instance and CSDP solution files are gitignored; each is rebuilt by the
  script that made it, and its .json carries the sha256.
- Pod: slot `rmath`, c8a.4xlarge i-08133cf4c9cbfe6ba, 64 min, $0.94 of the
  $15 budget. Terminated, key pair and security group deleted. The first
  25 minutes ran CSDP against Ubuntu's reference BLAS; installing
  libopenblas0-pthread fixed that. Three parallel builds with unset
  OPENBLAS_NUM_THREADS thrashed for 10 minutes until capped at 2 threads.
