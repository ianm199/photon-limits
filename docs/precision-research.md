# Precision, margin and the Schur solve: what limits the bounds, and the plan

2026-11-05. This doc draws on three literature reviews (`docs/lit-review/2026-11-05-*.md`, about
110 sources, each claim tagged proven or observed with a confidence) and on tonight's
measurements. Its job is to say which limits money cannot buy past and which engineering can.

## The model

A certified upper bound costs margin, and margin costs objective.

- **Every unit of margin is paid at tr X\*.** If the certifier needs F(y) ⪰ μW, the bound is
  looser by at least μ · tr(W X\*) (rigorous-certification review, "The main result",
  confidence 0.95). ε·I in the solver, the y_ν correction and any other strictly feasible
  direction pay this price. No choice of direction escapes it. Only two levers remain:
  - need less margin, which means a smaller error floor in the solver and the certifier;
  - make tr(W X\*) smaller, which means a different metric or a better-conditioned problem.
- **tr X\* is what explodes.** It barely depends on loss at 0.5λ (5,797 at every Im χ). It is
  1.2e6 at 1λ and about 1e10 at 2λ for Im χ 1e-4. The photonics review infers
  tr X\* ∝ L / Im χ² past a crossover size, and predicts about 4e10 at 6λ for Im χ 1e-4
  (inferred, not proven). Falsifier: a certified 4λ Im χ 1e-4 run with tr X\* outside
  2.5e10 to 4.5e10.
- **So the bound's looseness is about (error floor) × tr X\*.** Neither factor needs more GPUs.
  The floor is numerics. tr X\* is set by the physics question.

## What tonight measured

1. **The cheap method beat the expensive one at 7λ.** Fast GCD certifies 43.4254 on the same
   281-cell instance where the completion IPM certifies 43.6230 (`docs/week-results.md`). The
   completion IPM's ε 2e-8 costs at least 0.45% there.
2. **At 1λ, the certifier's floor is a fixed constant, not rounding.**
   (`runs/20261105T0050Z-cpu-epssweep-L1-imchi4`, dense IPM at Im χ 1e-4, six values of ε.)
   - In binary64 the solver delivers λ_min(F(y)) = ε for every ε from 1e-13 to 1e-9. That is
     at least 200× above u ‖|F|‖ = 4.3e-16.
   - The dense certifier proves λ_min ≥ estimate − 3.55e-12. Almost all of that is a fixed
     gap of 2⁻⁴⁰ times the matrix scale (`certifier/src/dense_bound.rs`, the shift search).
     The rounding terms total about 5e-15.
   - So ε ≤ 1e-12 needs a correction that makes the bound useless (26.66), while ε = 1e-11
     certifies 4.5732945 with no correction. That is tighter than the bundled 4.5733051. The
     ε → 0 limit is 4.5732839.
3. **Field form at 1λ has margin to spare.** The completion IPM at ε 1e-11 certifies the same
   4.5732945 with shift σ 2.3e-10, 23× ε, against a proof error of 6.8e-14
   (`runs/20261105T0110Z-desktop-cipm-L1-imchi4-eps1e-11`).
4. **The 4λ low-loss refusal was the solver's dual.** The certifier could prove only σ 6e-15,
   against ε 1e-12. At 1λ the same route gives 23 ε. The run had stopped on `schur_not_pd`
   after the primal drifted. A dual with λ_min ≈ ε would have cleared the 5.4e-12 assembly
   error.
5. **At 1λ the Schur matrix is well behaved.** cond(M) grows as μ^−1.06 along the path. That is
   Alizadeh, Haeberly and Overton's proven 1/μ rate for nondegenerate problems. S keeps a clean
   split: five eigenvalues go to zero and the sixth stays at 2.4e-7. At the final gap of 5e-9,
   cond(M) · u = 0.04, so the factor keeps about one digit. The degenerate regime starts at 2λ,
   where S's eigenvalue gaps are 1e-10 to 1e-9 of λ_max and refinement stops contracting
   (`docs/l1-ldos-route.md`, "Low-loss primal crawl").

## What the literature adds

- **Our failure is a known failure.** Every explicit-Schur Cholesky code (csdp, sdpa, sdpt3,
  sedumi) stops early on dual-degenerate SDPLIB control6. Andersen, Dahl and Vandenberghe's
  QR-based route, which never forms M, solves it. That route costs too much at our sizes
  (Schur review, Q1 and Q3).
- **1/μ is proven; 1/μ² is plausible without nondegeneracy.** Our 1λ data shows 1/μ. The 2λ
  rate is unmeasured.
- **The cheapest digit-buying fix is Krylov refinement.** Preconditioned CG on the true operator
  uses the fp64 Cholesky factor as preconditioner, and shifts by c · u · diag(M) when the
  factorization fails, instead of stopping. SeDuMi does this (Sturm 2002). Carson and Higham's
  GMRES-IR converges to κ ≈ 1e18 on small tests. Each CG iteration costs about one refinement
  step: 7.7 s of a 55.7 s 2λ iteration (Schur review, Q2, confidence 0.55).
- **No published IPM switches to extended precision for only its last iterations**
  (confidence 0.7). SDPA-DD/QD/GMP run in extended precision throughout, at 10–100× the cost.
  A last-iterations switch is untested ground, and cheap to try at 1–2λ.
- **Certification.** VSDP's answer to a near-singular dual is our ε·I scheme. Our y_ν
  correction is Jansson, Chaykin and Keil's Theorem 3.2 with an exact trace, so it needs no a
  priori R (rigorous-certification review, Q1–Q2). Verified sparse indefinite factorization
  at our size is unpublished; Rump calls it open (confidence 0.55–0.6). The certifier is
  already past the literature. Its remaining floors are the dense mode's fixed 2⁻⁴⁰ gap and,
  in sparse mode, the binary64 assembly of K, about 5e-12 at 4λ.
- **Complex frequency is the principled "lower loss".** A Lorentzian-averaged LDOS equals the
  LDOS at ω₀(1 + i/2Q) (Shim et al., PRX 2019). Chao et al. 2209.08668 write our exact
  per-pixel constraints at complex frequency, and dolphindes accepts a complex ω. The problem
  stays the same QCQP. Asym G(ω̃) becomes strictly positive, so it is better conditioned. The
  effective loss is about Im χ + 3/Q for χ = 5, so Princeton's 1e-4 is Q ≈ 3e4. The review
  predicts Q = 1,000 certifiable at 10λ in fp64 (confidence 0.6). The objective differs from
  Fig. 2a's, so it is not a Princeton comparison. It is a more useful number for an engineer.
- **3D.** No per-voxel vector bound has been published. The exact per-voxel constraint is a
  3 × 3 outer-product block, 18 real rows per voxel. Per-component sets are strictly looser
  (photonics review, Q3).

## Plan

Levers, ranked by what they unblock per dollar. Each starts on the desktop at $0 and spends GPU
money only to confirm.

| # | Lever | Unblocks | First step and falsifier | Cost |
|---|---|---|---|---|
| 1 | **Certifier floors.** An adaptive shift gap in dense mode, then K assembled in double-double for the sparse residual | ε 100–1000× smaller wherever the solver delivers λ_min ≈ ε: tighter tight bounds, cheaper margin at every size | Dense gap: the 1λ ε 1e-13 dual should certify near 4.5732840. Falsifier: it still needs a correction. Sparse: compare sample rows of the double-double K against exact rationals. Needs its own reviewer, like `certifier-underflow` | $0 |
| 2 | **Schur accuracy at the end of the path.** Diagnose, then PCG on the true operator, then shift on failure | Low loss at 4λ and beyond: a dual with λ_min ≈ ε instead of a `schur_not_pd` crash | Log cond(M), cond(D^-½ M D^-½) and a long-double re-formed M at the 1λ Im χ 1e-6/1e-7 instances and the 81-cell mirror case, until fp64 refinement stalls. Falsifier for "the factor is the limit": scaled cond · u stays below 1e-3 while refinement stalls. PCG falsifier: more than 25 iterations, or the defect stays above 1e-9 | $0; one 4λ confirmation ≈ $3 |
| 3 | **GCD as the default at large size** | Tighter and cheaper bounds at 7λ and 10λ now | Rerun 7λ with `--max-c 900` so it fits 80 GB, at ε 1e-7 and 1e-8. Falsifier: no gain over 43.4254 | $4 to $8 |
| 4 | **Complex frequency** | A bandwidth-limited LDOS bound that stays conditioned at small effective loss; publishable at 10λ | Builder change (ω̃ in M, E_inc and the objective) and a 0.5λ/1λ check against Shim's identity. Falsifier: tr X\* at Q = 1,000 does not fall below the Im χ 1e-4 value | $0, then a 4λ/7λ run |
| 5 | **3D per-voxel formulation** | The first certified 3D per-voxel bound, on a 1λ cube with about 24k complex unknowns | Write the 18-row constraint set and measure chordal fill and the largest clique on the desktop. Falsifier: the largest clique is too big for one 80 GB GPU | $0 |

Order: start 1 and 2 together, since both are pure engineering and they compound. 3 needs no
research. 4 and 5 are the research directions with publishable payoffs. The photonics review
ranks those targets:
- certified values on Princeton's own benchmark (we have 1λ);
- bandwidth-averaged pixel bounds at 10λ or more;
- a certified loss-scaling map;
- a first certified 3D per-voxel bound.

Budget: $238.92 of $300 spent after the ε confirmation runs. The $61 left covers the
confirmation runs for 3–5. A 6λ offset run on an H200 would need the cap raised.

## Lever results, 2026-11-05 early morning

- **Lever 1, dense mode: done.** The eigenvalue path's shift gap now starts at about one ulp of
  the scale (2⁻⁵²) instead of 2⁻⁴⁰. On the 1λ low-loss sweep, proof slack falls from 3.55e-12
  to 5e-15. ε 1e-13 certifies **4.5732840470** with no correction, against 26.66 before; the
  ε → 0 limit is 4.5732839. The real 1λ instance needs the same 2 factorizations as before.
  An independent review found no soundness issue. A new test fails on the old start, with gap
  3.6e-12 against rounding 4.4e-14. Branch `certifier-underflow`, commits 97e650e and d5b9240.
- **Lever 1, sparse mode: deprioritized.** `examples/eq_probe.rs` shows that the u, P and λ row
  scalings do not change with loss. Only the s row does, because its largest entry is the bound
  value: s² = 0.25 at 1λ (bound 3.9), 0.0625 at the 4λ Im χ 1e-2 gate (29), and 9.8e-4 at 4λ
  low loss (1,277). The certifier sees about ε s² of the solver's margin. More decisive: the
  raw 4λ low-loss dual has wrong inertia at the smallest positive shift, so it is infeasible
  on null(L). Double-double assembly cannot fix a dual that is genuinely negative.
- **Why the 4λ low-loss dual is infeasible.** From iteration 66 on, the completion IPM's
  relative dual residual sits at 2.8–3.1e-13 and stops falling. That is the binary64 floor of
  evaluating At(y), whose entries carry the field operator's 1/h² scale. At the same time the
  Newton defect is 3e3–7e4 relative, so the Schur solve is useless. ε 1e-12 sat at or below
  that floor. The 81-cell (2λ) case certified at ε 1e-12 with margin only 3.8 and a floor of
  1.2e-13, so the floor grows with size. Prediction: ε about 1e-10 certifies at 4λ for about
  0.3% (ε tr X\* ≈ 1e-10 × 3e10).
- **Confirmed on an H100.** (`docs/week-results.md`, "Smaller ε".)
  - 4λ at Im χ 1e-4 certifies for the first time: 1178.04 at ε 1e-10 and **1172.69** at
    ε 3e-11, both with no correction. A line through the two reaches 1170.40 at ε = 0, next
    to the uncertified ε 1e-12 dual of 1170.47. ε 1e-10 costs 0.65%, twice the prediction.
    ε 3e-11 costs 0.19%.
  - The bound rises 7.6e10 per unit ε. If the solver's ε·I sits on the same matrix and scale
    the certificate scores, that slope is tr X\*, and it falls outside the model's 2.5e10 to
    4.5e10 window, so the falsifier fires. The units have not been checked against each other,
    so the model stands unrefuted for now (confidence 0.5 that it survives the check).
  - The proof error stays at 5.4e-12 at both ε. ε 3e-11 clears it by 2.2×, so about 1.5e-11
    is the smallest ε the sparse certifier can use at 4λ.
  - 7λ at Im χ 1e-2 and ε 1e-10 certifies **43.0834**, against 43.623 at ε 2e-8 and fast
    GCD's 43.4254. The ε 2e-8 run lost 1.24% to margin. The gain came from a 200× smaller ε
    alone. The solver and the sparse certifier path are unchanged.
- **Lever 2 refocused.** A Krylov Schur solve would let the primal and the late iterations go
  further. It would not move the dual floor, which is the evaluation of At(y). Going below that
  floor needs double-double y, a double-double At(y) for the last dual steps, and a certifier
  that reads a double-double y. That chain is worth building only once ε tr X\* is a few
  percent: at 6–7λ low loss, by the tr X\* model.

## Open questions the reviews could not settle

- Whether 2λ's Schur degeneracy grows as 1/μ² (lever 2's diagnosis measures it).
- Whether double-double for only the last iterations is enough. No source has tried it.
- How Gertler (Sci. Adv. 2025) and the 2025–2026 Capek/Gustafsson work report accuracy. The
  reviews could not open them.
- One source the photonics review cites, 2610.42003, is recent and was not checked by a second
  reader.
