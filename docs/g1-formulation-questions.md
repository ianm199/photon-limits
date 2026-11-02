# G1: the Stanford mode-converter bound, and what a bounds expert should check

Target: Angeris, Diamandis, Vučković, Boyd, "Bounds on efficiency metrics in
photonics" (arXiv 2204.05243), Sec. 4.2. The paper reports a purity bound of
0.981 and a best design of 0.966 on a 60x96 grid, solved with SCS.

## What we found

The original Julia code still runs. PhysicalBounds.jl at d211344 and
WaveOperators.jl at 2a5c2f4 install under Julia 1.12 with current JuMP, SCS.jl
and COSMO. The paper script's bound step, run with SCS 3.3.1 at its default
eps of 1e-4, gives 0.981499 primal and 0.981513 dual. Its L-BFGS design step
gives purity 0.965906. Both match the paper. The run is in
`runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs/`.

The Python port reproduces the Julia problem data. `builder/modeconv.py`
matches the Julia G_design, G_target, b_design and b_target to 6e-14
relative, and the output-mode vector to an overlap of 1 - 1e-16. The grid is
61 x 97 points, which the paper calls 60 x 96. The design square has 400
pixels, so the real SDP block is 801 x 801.

The 0.981 is an inaccurate solve of its own SDP. CSDP solves the same SDP,
as coded in PhysicalBounds.jl, to a 1e-6 relative gap and gets 0.979035. SCS
at eps 1e-4 stops about 0.0025 higher. The paper's number therefore sits
outside a ±0.001 window around the converged value of its own SDP.

The PhysicalBounds.jl constraint matrices carry a factor of 2 on the
excitation term. `construct_matrices` writes `-b_i` at both `(i, end)` and
`(end, i)` of A_i. That makes x^T A_i x = y_i^2 + y_i (G y)_i - 2 b_i y_i α.
The physical constraint has coefficient 1 on the b term. With the
polarization y = θ z, the physics z = α b - G y, and θ in [0, 1], the
constraint is y_i (z_i - y_i) >= 0, which expands to
y_i^2 + y_i (G y)_i - b_i y_i α <= 0. The paper's own A_i (for the
differential form with θ in [-1, 1]) also has the correct factor once mapped
to this form. A real design separates the two. The Julia L-BFGS design with
purity 0.9659 satisfies all 800 constraints with coefficient 1, with the
largest value 4e-18. The same design violates 196 of the 800 constraints with
coefficient 2, with the largest value 3.5e-3. So the coded SDP is not a
relaxation of the physics. Its value happens to land above the design.
`builder/design_check.py` reproduces this check.

The corrected relaxation gives a certified bound of 0.978645. CSDP solved
the instance `g1-modeconv-60x96` from its `.dat-s` file, and the certifier
raised the identity-direction multiplier to restore exact feasibility. The
same SDP without the trace constraint gives 0.978642 to 0.978644, so the trace
constraint is inactive, as it must be. The corrected bound is 0.0004 below the
coded one and still sits above the best design, 0.9659.

## Numbers

| Formulation | Solver | Value |
|---|---|---|
| Paper text | SCS (paper) | 0.981 |
| PhysicalBounds.jl as coded, original Julia | SCS 3.3.1, eps 1e-4 | 0.981499 / 0.981513 (primal / dual) |
| PhysicalBounds.jl as coded, `g1-modeconv-60x96-pbjl` | SCS 3.3.1, eps 1e-4 | 0.980679, certifies only to 1.52, above the trivial bound 1 |
| PhysicalBounds.jl as coded, `g1-modeconv-60x96-pbjl` | CSDP 6.1.1 | 0.979037 primal, certified 0.979039 |
| Corrected constraint, `g1-modeconv-60x96` | SCS 3.3.1, eps 1e-4 | 0.978696, certifies only to 1.054, above the trivial bound 1 |
| Corrected constraint, `g1-modeconv-60x96` | CSDP 6.1.1 | 0.978643 primal, certified 0.978645 |
| Best design (L-BFGS, original Julia) | forward solve | 0.965906 |

## Questions for a bounds expert

1. Is the factor of 2 on `b_i` in `construct_matrices` a bug, or does it
   come from a convention we missed? We read the variable as x = (y, α) with
   y = θ ⊙ z the design polarization, because the objective uses
   z_target = α b_target + G_target y. Under that reading the coefficient
   must be 1, and a real design violates the coded constraint.
2. Which solver and tolerance produced the paper's 0.981? The paper text says
   SCS. The `paper/mode-converter.jl` script calls COSMO. SCS at its default
   1e-4 gives 0.9815; the converged value of the same SDP is 0.9790.
3. Should the real and imaginary parts keep separate θ? The paper relaxes
   θ' in [0, 1]^(2n), one value per real coordinate. The real design has one
   θ per pixel, which also forces Im(conj(y_i) z_i) = 0. Adding that
   equality, or the complex form |2 y_i - z_i|^2 <= |z_i|^2, would tighten
   the bound. Is that standard, and is it worth the extra constraints?
4. Is the sqrt(1 + contrast) weighting of the output line intended? The code
   multiplies both the target field and the mode vector by
   sqrt(1 + contrast) on the output column. The paper's Sec. 4.2 writes the
   objective with a plain selector R. Purity changes with the weighting.
5. Is the full output column the right target? The target is all 61 points
   of the last grid column, so radiation outside the waveguide counts
   against purity. A bound restricted to the waveguide core would answer a
   different question.
6. Is there a physical bound on the excitation scale α that would shrink the
   trace bound R? The identity direction needs a valid bound R on
   ||x||^2 + sum of constraint slacks per unit output power. We derive R from
   an auxiliary SDP of the same form (R = 2300 for the corrected instance).
   The certifier pays R times the most negative eigenvalue, so a smaller
   valid R makes certified bounds tighter.
7. Does the grid converge? The discretization is a Riemann sum with a
   disc-averaged self term at h = λ/60. Neither the paper nor the code
   reports a refinement study. Later gates scale this instance up, so the
   answer matters for comparing bounds across sizes.
