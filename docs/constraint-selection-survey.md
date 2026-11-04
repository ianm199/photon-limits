# Constraint selection for SDP bounds: survey and design (2026-11-04)

Question: can the robust interior-point method run on a small, adaptively grown set of
combined constraints, end in a full-problem dual our checker proves, and get past the
tight method's N² Schur wall?

## Answer

**Not as a tightness engine.** On GCD's own constraints the interior point lands only
0.1–0.3% below GCD. The subspace sets the gap, not GCD's solver. Adding constraints by
interior-point rounds moved the bound by at most 0.27% at 1λ, at a higher cost per
second than more GCD.

**It does not fix the certificate either, in double precision.** In principle a barrier
iterate sits at a chosen distance from the PSD wall. That distance is what stops GCD
duals from certifying at 7λ and 10λ (docs/gcd-fast.md, "10λ"). In practice, at 2λ the
dense double-precision barrier stalls against the wall, and its duals certify worse
than GCD's.

**What works is a larger GCD cap.** At 4λ, one hour of fast GCD with the cap at 1,500
certified 27.607937, 0.022% above the tight value. The tight certificate itself sits up to 1.15% above the relaxation value (IPM primal 27.288633), so against the relaxation it is up to +1.17%. With the cap at 600 it certified
27.677904 (+0.28%). See "Cap test at 4λ".

1. **Every restricted dual is a full-problem dual.** Restricting the pixel multipliers to
   y = B z is the dual of aggregating the primal constraints to Bᵀ(A(X) − c) = 0.
   - Any z with A(Bz) ≻ 0 is a valid bound.
   - The bound falls monotonically as columns are added, and B = I gives the tight value.
   - GCD, Kuang–Miller and every cluster hierarchy in the photonics papers are instances
     of this one restriction.
   - gcd/make_spec_and_y.py already converts such duals for `certify sparse-ldos`.
2. **The inner solver was a dual log-barrier method on span(B), in GCD's pixel basis**
   (research/cgen/rip.py). It is DSDP-style dual scaling with exact Newton steps from a
   dense A⁻¹. Its iterates are strictly dual feasible by construction.
   - One step costs one factorization, N right-hand-side solves and an N²k
     Hadamard–GEMM.
   - Measured on a c8a.16xlarge: 0.4–0.6 s at 1λ, 10 s at 2λ (12 threads), and 184 s at
     4λ (24 threads: 174 s for the inverse, 10 s for the Hessian). The cost grows as N².
3. **GCD stands close to its own subspace optimum.**

   | Case | GCD | Subspace optimum (restricted interior point) |
   |---|---|---|
   | 1λ, desktop basis (k = 172) | 3.8730872 (+1.65%) | 3.8609564 (+1.34%), 56 steps |
   | 1λ, pod basis (k = 240) | 3.8486833 (+1.01%) | 3.8403621 (+0.79%), 49 steps |
   | 2λ (k = 359) | 12.895006 (+1.59%) | between 12.870 and 12.884 (+1.4% to +1.5%), stalled at μN/\|D\| = 1e-3 |

   Gaps are against the tight 3.8100940 and 12.693391.
4. **Column generation at the end of the central path fails.**
   - The tried columns: per round, the full-space gradient field, its cosine-mode
     multiples and two eigenvector fields. Separately, the exact pixel-level Newton
     direction.
   - These gain 1e-5 to 7e-5 relative per round.
   - At μ ≈ 1e-10 the iterate is pressed against the PSD wall, so every new direction
     allows only a tiny step.
   - The k × k Newton matrix passes condition 1e16 and goes singular.
5. **Column generation along the path works, and is slow.**
   - One exact full-space Newton column added at μN/|D| = 3e-2 certified **3.8392721**
     at 1λ (+0.77%). That is 0.56% below its starting basis's optimum.
   - From the pod basis, two rounds of Newton columns from μN/|D| = 1 certified
     **3.8386762** (+0.75%), 0.27% below GCD.
   - At 2λ the best path run certified **12.877096** (+1.44%), 0.15% below GCD's
     12.896195.
   - All are slower per second than stock GCD at k = 300 (+0.68% in 106 s at 1λ,
     docs/gcd-calibration.md).
   - The cost is in following the path: each 5× drop in μ took 100–130 Newton steps.
     Re-centring after new columns took 8–34.
6. **Double precision limits the method at 2λ and beyond.**
   - At GCD's final 2λ point, λ_min(A)/λ_max(A) = 1.4e-15 and ‖AR − I‖ = 4e-5.
   - Lifting the start along the global −i field to a ratio of 1.2e-8 fixed centring at
     μN/|D| = 3e-2.
   - Below μN/|D| ≈ 1e-3 the central point is again within roundoff of the wall and
     Newton stalls.
   - The method needs extended-precision solves, or a primal–dual method, before it
     scales.
7. **Barrier duals near the wall do not certify.**
   - At 1λ, the subspace optimum (μ = 1.2e-10) certified only through the certifier's
     correction, which overshot to 1125.34. Duals stopped at μN/|D| ≈ 3e-2 certified
     with margins of 1.4e4× to 4.5e4× and no correction.
   - At 2λ, the stalled iterates sit on the wall even at μN/|D| = 3e-2 to 1e-3. One
     certified with margin 3.1×. Two others certified only through the correction, at
     28.93 and 33.76.
   - GCD's own 2λ dual had margin 4.3e4×.
8. **4λ ran the step only.** The 4λ GCD basis (k = 291, ε 1e-5) certifies 28.149551
   (+1.99%). Six restricted steps at 184 s each lowered η to 28.0996 (not certified).
   A full solve, about 60 steps, would take about 3 hours on 24 cores. I stopped it.

Confidence 0.8 that the subspace, not GCD's inner solve, sets GCD's gap at 1–2λ. That
rests on item 3. Falsifier: a converged subspace optimum at 3–4λ more than 0.5% below
GCD's value on the same basis.

Confidence 0.3 that a barrier polish can certify the 10λ GCD duals that fail today.
The idea is to choose μ so the certifier's shift clears its proof error (10λ today:
shift 1.9e-8 against an error of 3.1e-8).
- For: at 1λ, centred barrier duals certified with margins of 1e4× and more.
- Against: at 2λ the double-precision barrier stalls on the wall.

It would need extended-precision solves first. Falsifier, after that: lift the
iteration-26 10λ field from docs/gcd-fast.md along the −i field until
λ_min(A) ≥ 1e-7 λ_max, then run 5–10 barrier steps at μN/|D| = 1e-2. If the margin
stays below 1, or the bound rises past the ε = 3e-4 run's 67.2, the claim is refuted.

## What the photonics papers do

Tags: [opened] means a research agent loaded the paper's text this session (full or
partial). [abstract] means only the abstract or landing page. [recalled] means from
memory only, not re-read.

**Every group restricts the multiplier field to a subspace.** They differ in which
subspace and how it grows.

| Group | Which constraints are kept | How pixels are aggregated | Tightness against count | Solver and size |
|---|---|---|---|---|
| Kuang and Miller, PRL 125, 263607 (2020), arXiv 2008.13325 [opened]; Kuang thesis arXiv 2308.08698 §3.2, App. H.2 [opened] | Start from the two global constraints. Add one per round, the maximally violated diagonal D = diag(ω[φφ†(ξ + Γ₀) + φψ_inc†]) from the current optimal polarization φ, Frobenius-normalized | Each D is a complex-weighted sum of all pixel constraints ("m weighted averages", m ≪ n) | 0.18λ cylinder: 2 local constraints converge, matching all pointwise constraints after about 4 rounds. Delta-function and random weights converge slowly | Generic SDP interior point. Cost "prohibited structures far larger than wavelength scale" |
| Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints", arXiv 2504.10469, Opt. Express 34, 7337 (2026) [opened]; theory companion arXiv 2504.14083 [opened] | GCD (App. B): add the dual-gradient (violation) field and the min-eigenvector field of Z, Gram–Schmidt them, and merge the oldest constraints, weighted by their multipliers, past a cap | Diagonal projectors. Merging is value-preserving. "Verlan" is the design scheme that uses the dual solution as a topology-optimization template; it is not a constraint method | 4λ: 10 GCD constraints beat a 2¹⁰-block naive partition in a tenth of the time. dolphindes LDOS example (20×20 px): 800 pixel constraints give 1.5329; GCD with 10 gives 1.5639 (+2.0%). No curve at N ≥ 6,400 | Newton/BFGS on the small dual, about 10 constraints by default. Largest quoted 57,600 px (6λ) |
| Molesky, Chao, Rodriguez, hierarchical mean-field T-operator bounds, PRR 2020, arXiv 2008.08168 [opened]; T-operator limits on optical communication, arXiv 2102.10175 [opened] | Constraints projected onto nested subdomains, starting from the global constraint | Spatial clusters (shells, spheres); 8 to 256 clusters | Finer partitions are never looser. Re χ = 2 tightens with subdivision; Re χ = 10 needs many more clusters before the bound moves | Arnoldi reduced basis, strong duality. No solver sizes given |
| Chao, Kuate Defo, Molesky, Rodriguez, max LDOS, arXiv 2209.08668 [opened]; Physical limits review, arXiv 2109.05667 [opened] | Subregion energy conservation, refined to the pixel level until the bound converges | Subregions V_k | One global constraint is tight for large or broadband devices; high-Q sources need many subwavelength regions. No table | In the SI |
| Amaolo et al., heterostructures, arXiv 2307.00629 [opened SI] | Projector count swept | Projectors | The bound drops fast near a "critical" count, then saturates. At L/λ = 0.7 it was looser at 100 constraints than at 25, which the SI blames on optimizing the dual surface | |
| Angeris, Vučković, Boyd, Opt. Express 2021, arXiv 2011.08002 [opened]; ACS Photonics 2019, arXiv 1811.12936 [recalled] | All pixel constraints, solved as the "diagonal dual" in ν ∈ ℝⁿ. They describe Kuang's append-D scheme | None | 1D: power bound 0.639 against the diagonal dual's 0.634. 251×251 2D diagonal dual in 48.5 s | Mosek, SCS, COSMO (chordal) |
| Gertler, Kuang, Christie, Li, Miller, Sci. Adv. 11, eadl3237 (2025), arXiv 2303.17691 [opened] | Every pixel (either-or material constraints), plus redundant products over the non-design region | No aggregation: chordal clique decomposition (SparseCoLO) | Redundant constraints tighten the bound substantially. Cost linear in the long dimension; metalenses to 100λ | Clique-decomposed SDP, interior point |
| Dalklint, Christiansen, Sigmund, SMO 2025, arXiv 2410.20375 [opened] | All n local inequalities plus n cross-correlation equalities | None | Cross-correlation is essential: without it the mode-converter bound was sometimes unbounded. Gaps 0.07–0.33% (mode converter) | Mosek; 1,849 design variables; cost about n³ |
| Miller and Monticone tutorial, arXiv 2605.24738, §5.3 [opened] | Names two strategies: spatial averaging refined until convergence, and maximal-violation selection, which "converges surprisingly quickly" | Default N_s N_ns² diagonal D matrices | Fig. 31(d): maximal violation converges in a few rounds; random and pointwise are far slower. Open question 11: no general theory of an optimal constraint set; redundant constraints can change the relaxation | Points at Burer–Monteiro and sketching solvers for scale |

- **The published selection rule is the gradient field.** Kuang's maximal-violation D,
  GCD's dual-gradient field and rip.py's q = viol − μ conj(diag X) are the same
  quantity: the reduced cost of the pixel constraints at the current dual. GCD adds the
  min-eigenvector field to push off the PSD wall.
- **Nobody publishes tightness against count at N ≥ 6,400.** Our calibration
  (docs/gcd-calibration.md, docs/gcd-fast.md) is the only such curve. 200–600 combined
  constraints give 0.3–2% at 2–4λ, far past Princeton's default of 10.
- **Spatial piecewise-constant aggregation is the weakest choice.** Kuang's delta and
  random weights converged slowly. Our tiles and adaptive spatial refinement were worse
  than stock GCD at every size (docs/gcd-calibration.md, "Variants"). Smooth modulations
  of the violation field helped (docs/gcd-fast.md).
- **Amaolo's SI blamed the dual solver for a looser bound at more constraints.** At our
  sizes the solver costs GCD only 0.1–0.3% (Answer, item 3).
- **The one structural lever nobody has pushed at scale is redundant constraints**
  (Gertler et al., Dalklint et al., tutorial OQ 11). They change the relaxation itself,
  which no selection among the 2N pixel constraints can do.

## What the optimization literature offers

| Method | What it needs from the inner solver | Guarantee | Fit with a certified full dual | Evidence at scale | For us |
|---|---|---|---|---|---|
| Restriction y = Bz with column generation (our loop; LP analogue: primal–dual column generation, Gondzio–González-Brevis–Munari, EJOR 224, 2013 [opened]; MPC 8, 2016 [abstract]) | A warm-startable inner solve, stopped at a loose, well-centred point (ε_k = min(ε_max, gap_{k−1}/D)) | LP: finite, strictly decreasing gap. SDP: monotone, exact at B = I, no rate | Every iterate is a full dual | LP column generation: 2–17× faster than stabilized column generation and ACCPM, growing with size | Measured here: gains of 0.27–0.56% per run at 1λ, slower than GCD per second |
| Interior-point warm start after adding cuts (Gondzio, Math. Prog. 83, 1998 [abstract]; Mitchell, J. Comb. Optim. 5, 2001 [opened]; Engau–Anjos–Vannelli, SIOPT 20, 2010 [abstract]) | Restart from an earlier, less converged iterate; reset slacks for new constraints | None proven for SDP | Padding z with zeros keeps A(Bz) unchanged and strictly PD | About 50% fewer iterations (LP, max-cut). "A few extra iterations, even with thousands of cuts" (HOPDM) | Confirmed: end-of-path restarts failed at 1λ, centred restarts worked |
| Build-up interior point with constraint selection (Engau–Anjos–Bomze, MMOR 78, 2013 [opened report G-2011-08]) | Add violated constraints inside the run, with auxiliary slacks at √μ; drop ones with residual < 1e-4 | None | Inside the run | n = 100–600, up to 179,700 candidates, SDPT3 | The path-wise generation in Answer item 5 |
| Cutting planes for SDP (Krishnan–Mitchell, OMS 21, 2006 [opened]; Sherali–Fraticelli 2002 [abstract]; Dong, SIOPT 2016, arXiv 1403.5317 [opened]) | LP or small SDP per round | Krishnan–Mitchell: "very poor rate of convergence in practice" | Outer approximations: no valid dual until converged. Dong's diagonal perturbations are valid each round | Small (n ≤ a few hundred) | No |
| Constraint reduction (Tits–Absil–Woessner, SIOPT 17, 2006 [abstract]; Park–O'Leary, JOTA 2015–16 [opened]) | Subset of terms when forming the m × m normal matrix | Polynomial, superlinear | Not relevant | m ≤ 256 | No: the matrix stays m × m |
| Gap-safe screening (Fercoq–Gramfort–Salmon, arXiv 1505.03410 [opened]) | Duality gap | Safe for strongly concave duals | Our pixel constraints are equalities with free multipliers: nothing is inactive | No SDP version found | No |
| Random constraint aggregation (D'Ambrosio–Liberti–Poirion–Vu, Math. Prog. 183, 2020 [opened]; Vu–Poirion–Liberti, arXiv 1507.00990 [opened]) | Solve the projected problem | Probabilistic, needs an inradius | Valid (a random B) | Not on SDP | No: random weights converged slowly in Kuang's tests |
| Sketching (Yurtsever et al., SketchyCGAL, arXiv 1912.02949 [opened]; Bluhm–Stilck França, arXiv 1707.09863 [opened]) | Primal sketch / positive maps | 1e-1 accuracy | No dual certificate | 10¹⁴-entry matrices | No |
| Multilevel SDP (Campos–Parpas, SIOPT 28, 2018 [abstract]; Lin–Di–Leyffer ANL report [search summary]) | Interior point per level, prolongation operators | Heuristic | Coarse duals not shown to bound the fine problem | Preliminary | Only as a choice of B (a Galerkin coarse space), which keeps validity |
| Chordal decomposition and completion (Fukuda–Kojima–Murota–Nakata 2001, Nakata et al. 2003 [recalled]; Vandenberghe–Andersen monograph, FnT Optim. 1(4), 2015 [opened §9–10, 14]) | Sparse Cholesky; Π_E(S⁻¹YS⁻¹) by two elimination-tree passes | Standard interior point | Standard | Our completion IPM (certified 4λ) | Already in completion/. A restricted version would be primal–dual, and its per-iteration cost is the n-RHS passes (2λ: 20 of 37 s) |
| Dualized clique-tree conversion (Zhang–Lavaei, Math. Prog. 2020, arXiv 1710.03475 [opened]) | Sparse normal matrix | O(ω^6.5 n^1.5 log 1/ε) | Standard | n = 13,659; 5–6 digits | No: the 2D Maxwell treewidth ω is about √N |
| Inexact dual log-barrier (Bellavia–Gondzio–Porcelli, Math. Prog. 178, 2019 [opened]); DSDP (Benson–Ye–Zhang, SIOPT 10, 2000; Benson–Ye, TOMS 34, 2008 [recalled]) | Newton steps by CG on the Schur matrix, partial-Cholesky preconditioner | O(√n ln(n/ε)) iterations with inexact steps | **Strictly feasible dual at every iterate** | Max-cut, n = 3,000–10,000: gap 1e-4 to 1e-5, 48–188 iterations; ill-conditioned last iterations | What rip.py implements, with exact steps. Same failure here: the last iterations lose precision (Answer, item 6) |
| Spectral bundle (Helmberg–Rendl, SIOPT 10, 2000 [abstract]; Helmberg–Overton–Rendl, OMS 29, 2014 [opened]; Ding–Grimmer, SIOPT 33, 2023, arXiv 2008.07067 [opened]; Liao–Ding–Zheng, arXiv 2307.07651 [abstract]) | Eigensolves, small QP, constant trace | Linear rate only with strict complementarity and the bundle holding rank X*; time to reach it O(1/δ²) with δ the eigengap | Not strictly feasible | 1e-8 at n = 2,000; 1e-4 at n = 160,000 sketched | No: δ² ≈ 1e-18 to 1e-22 for us |
| Rigorous bounds from approximate duals (Jansson–Chaykin–Keil, SINUM 46, 2007 [opened]) | λ_min lower bound; a trace bound on X when λ_min < 0 | Rigorous | What our certifier does | SDPLIB | Already in certifier/ |

- **Restriction is an inner approximation of the dual feasible set.** Cutting planes are
  outer approximations, so their iterates certify nothing until the end. Every
  restriction iterate with A ≻ 0 certifies.
- **No paper treats near-degenerate optima at gaps of 1e-8 or below** for a sparse SDP.
  The closest evidence is Bellavia–Gondzio–Porcelli (ill-conditioned last iterations at
  gap 1e-5) and Ding–Grimmer's 1/δ² constant. Our 2λ run hit the same wall at
  μN/|D| ≈ 1e-3.
- **Dual-only path following is slow when ν = N is large.** Long μ steps cost 100–130
  damped Newton steps per level here. Primal–dual methods with a Mehrotra predictor take
  1–3 per level. That is why SDPT3, Mosek and our completion IPM are primal–dual.

## What adjacent fields do

| Field | Selection rule | Per round | Removal | Tightness and size | Valid bound every round? |
|---|---|---|---|---|---|
| OPF moment relaxations: Molzahn–Hiskens, IEEE TPS 2015, arXiv 1404.5071 [opened]; Molzahn et al., PSCC 2016, arXiv 1603.05188 [opened]; Josz–Molzahn, SIOPT 2018, arXiv 1709.04376 [opened] | Local mismatch: raise the moment order at the buses whose block is farthest from rank one | h = 2 buses; saturates near h = 4 (7 for the complex hierarchy) | Post-hoc greedy pruning (case39Q: 2,857 s → 290 s) | Global optimum within 1e-3 on IEEE 14–300; 2–3 rounds for most cases, 19 for case39Q. Up to 4,500 variables | Monotone except where Mosek did not converge |
| OPF cutting planes: Kocuk–Dey–Sun, Oper. Res. 2016, arXiv 1504.06770 [opened] | Separate the SOCP point from the SDP cone over each cycle, by a small SDP whose solution is a weighted sum of constraints | Five rounds | None | 99.96% of the SDP bound | Outer approximation |
| OPF numerics: Eltved–Dahl–Andersen, Optim. Eng. 2020, arXiv 1806.08620 [opened] | None | | | Mosek solved 159 of 159 cases to 1e-7; SeDuMi 53, SDPT3 52, CDCS 146 at low accuracy, SCS 17. 82,000 buses in 7–8 h | |
| MAX-CUT: BiqMac, Rendl–Rinaldi–Wiegele, Math. Prog. 121, 2010 [opened preprint] | The t most violated triangle inequalities | Dynamic t | Multipliers ≈ 0 | Exact to n = 100; most of the gain in the first rounds | **Yes**: bundle method on the Lagrangian dual, any γ ≥ 0 bounds |
| Exact subgraphs: Gaar–Rendl, Math. Prog. 183, 2020, arXiv 2006.04571 [opened] | Subgraphs farthest from the exact polytope | A few hundred | Every inactive constraint, every cycle (best) | 30 bundle iterations: 95% of the value in 8% of Mosek's time; b = 15,000 constraints | **Yes**: "any y is feasible"; warm start extends y with zeros |
| Term sparsity: TSSOS, arXiv 1912.08899; Chordal-TSSOS, arXiv 2003.03210 [opened theorems] | Structural support extension until it stabilizes | | | Monotone; no guarantee of reaching the dense bound | Yes: each step restricts the dual |
| 2-RDM: Zhao–Braams–Fukuda–Overton–Percus, JCP 120, 2004 [opened]; Mazziotti partial 3-positivity [recalled] | Fixed families (P, Q, G, T1, T2); no adaptive selection found | | | Dual form: m ~ r⁴ instead of r⁶ | |
| Sensor localization: Kim–Kojima–Waki, SFSDP [opened]; Wang–Zheng–Boyd–Ye ESDP [recalled] | Fixed family of node subsets from the radio graph | | | Sparse relaxation as strong as Biswas–Ye | |

Tricks that transfer, in order of expected value:

1. **Certify from the dual, every round** (BiqMac, Gaar–Rendl). Their bundle iterates
   are valid because every γ ≥ 0 bounds. Restricted iterates are valid for the same
   reason. A barrier keeps them strictly inside, which a bundle does not.
2. **Extend the dual with zeros when columns are added** (Gaar–Rendl). A(Bz) is
   unchanged, so the warm start stays strictly feasible. We measured that the point it
   extends must be well-centred.
3. **Select by local mismatch, a few at a time** (Molzahn–Hiskens). Their per-bus
   mismatch is our per-pixel residual. Their h ≈ 2–4 per round mirrors Kuang's one per
   round and GCD's 2 + 15.
4. **Remove or merge constraints only with a re-solve.** Gaar–Rendl drop every inactive
   constraint. Our multipliers are free, so nothing is inactive. GCD's value-preserving
   merge (fold the current field d = Bz into one column) is the safe compression.
5. **Pick a solver that reaches high accuracy** (Eltved–Dahl–Andersen: only Mosek solved
   every OPF case to 1e-7). First-order methods are ruled out at our gaps, as
   docs/inner-solve-prior-art.md found.

## Recommendation

**Keep fast GCD as the engine. Spend effort on more and better columns, and on the
certificate.**

1. **More columns: tested, and it works.** At 4λ, one hour of fast GCD on an A10G at
   15 constraints per iteration certified **27.607937** (+0.022%) with the cap at 1,500.
   With the cap at 600 it certified 27.677904 (+0.28%). The runs match until the 600
   cap binds at iteration 36, then the uncapped run pulls away; see "Cap test at 4λ".
   That is the tightest 4λ GCD certificate so far (the previous best was 27.703616).
   Make the default cap 1,500 or more, and size the budget by iterations: the gap
   follows the number of iterations past about 35.
2. **Leave barrier polish for the certificate as an open idea.** It would replace the
   ε objective shift, which cost 4.4% at 2λ and about 13% at 10λ. It needs two things
   first:
   - solves accurate well past double precision near the wall (iterative refinement in
     double-double, as verify2 does for its witness);
   - an N-column solve streamed in blocks (memory N × b + k²), in place of rip.py's
     dense A⁻¹.

   The 10λ falsifier in the Answer tests it.
3. **Do not build an outer column-generation loop around the dual barrier.** It loses
   to GCD per second (Answer, item 5). It cannot follow the path below
   μN/|D| ≈ 1e-3 at 2λ (item 6). Each step costs N² (item 2).
4. **If a tight interior point on combined constraints is wanted anyway, make it
   primal–dual.** Run the completion IPM with its Schur matrix replaced by BᵀMB,
   accumulated in column blocks without storing M:
   - This removes the N² memory and the N³ Schur Cholesky.
   - It keeps the n-right-hand-side passes, which are 20 of 37 s per iteration at 2λ.
   - It inherits the completion IPM's robustness at gaps of 1e-9.
   - It gives columns from the primal X directly.

   This is the separate matrix-free and compressed-Schur workflow's territory. Its
   cheapest falsifier is one restricted 2λ solve on the k = 359 basis
   (runs/20261104T0345Z-c8a.16xlarge-cgen-L2-gcd), compared with the bracket
   12.870–12.884 found here.
5. **The structural gain is redundant constraints, not selection** (Gertler et al.,
   Dalklint et al.'s cross-correlation constraints, tutorial OQ 11). A relaxation with
   extra valid constraints can be tighter than the full pixel SDP, which no choice
   among the 2N pixel constraints can be.

## The falsifier runs

Code:
- research/cgen/gcd_basis.py: fast GCD that saves its basis P.
- research/cgen/rip.py: the restricted dual-barrier interior point, with optional
  generation rounds, cold or lifted starts.
- research/cgen/pod_chain.sh: the pod job.

Every η comes from D at a strictly feasible dual. "Not certified" means the certifier
has not run on that dual. Certificates use `certify sparse-ldos` (certifier 6478382b)
through gcd/calib_cert.sh or gcd/cert_local.sh with `MARGIN=1e-4`. None needed a
correction except where noted.

### 1λ (N = 1,600; tight certificate 3.8100940)

| Run | What | η | Above tight | Work |
|---|---|---:|---:|---|
| Desktop GCD basis | fast GCD (`--ls fast --inner newton --batch 15 --batch-mode modes`), 30 s, loaded desktop | 3.8730872 | +1.65% | 11 iterations, 541 factorizations, k = 172 |
| Round 0 on it | restricted barrier from GCD's point | 3.8609564; bracket ≥ 3.8609562 | +1.34% | 56 steps, 0.6 s each |
| End-of-path rounds, restart at 10 μ | per round: q, 15 cosine multiples, 2 eigenvector fields | 3.8609304 after round 1 (not re-centred) | +1.34% | 50 steps; k × k matrix singular from step 12 |
| End-of-path rounds, restart at the stored μN/\|D\| = 1e-4 point | same columns | 3.8606820 after round 1 (not re-centred) | +1.33% | 25 steps; singular from step 18 |
| End-of-path Newton column | the exact 2N-dimensional Newton direction at μ = 1.2e-10 | 3.8609258 | +1.33% | 45 steps; singular from step 5 |
| Path build-up | the same Newton column, added at μ = 5.7e-5 (μN/\|D\| = 3e-2) | 3.8389882; **certified 3.8392721** (shift 9.9e-10, proof error 6.9e-14) | +0.77% | 148 steps after the column, not re-centred |
| Pod GCD basis | the same GCD, 30 s on the pod | 3.8486833; **certified 3.8489682** | +1.02% | k = 240 |
| Round 0 on it | restricted barrier to μ = 1.2e-10 | 3.8403621; bracket ≥ 3.8403618. Certified only through the correction, at 1125.34 | +0.79% | 49 steps |
| Path build-up from μN/\|D\| = 1, Newton columns | 2 rounds, stopped at 400 steps at μ = 7.6e-5 | 3.8383924; **certified 3.8386762** | +0.75% | 400 steps: 137 to centre at the first μ, 97 and 124 per later μ level, 8–34 per new column |
| Path build-up from μN/\|D\| = 1, gradient columns | the same with q, 15 cosine multiples, 2 eigenvector fields per round | 3.8486884; **certified 3.8489733** | +1.02% | 400 steps; no gain over GCD |

### 2λ (N = 6,400; tight certificate 12.693391)

| Run | What | η | Above tight | Work |
|---|---|---:|---:|---|
| Pod GCD basis | fast GCD, 480 s, 4 threads | 12.895006; **certified 12.896195** (shift 4.2e-9, proof error 9.6e-14) | +1.60% | k = 359, 1,805 factorizations |
| Round 0 from GCD's point | restricted barrier, μN/\|D\| = 1e-3 | 12.88027 at step 153 (not certified) | +1.47% | stalled from step 8: decrement 3.0 at full steps, k × k matrix singular. λ_min(A)/λ_max(A) = 1.4e-15 at the start, ‖AR − I‖ = 4e-5 |
| Path build-up from GCD's point | Newton column / gradient columns at μN/\|D\| = 3e-2 | 12.86083 / 12.87590 at the kill (not certified) | +1.32% / +1.44% | the same stall, about 145 steps each |
| Round 0, lifted | the start lifted along the −i field to λ_min/λ_max = 1.2e-8 (η 12.908) | 12.883512; restricted optimum ≥ 12.870604. Certified only through the correction, at 33.757 | +1.50% | centred at μN/\|D\| = 3e-2 in 38 steps, then stalled at 1e-3 (1,800 s) |
| Path build-up, lifted, gradient columns | q, 15 cosine multiples, 2 eigenvector fields at μN/\|D\| = 3e-2 | 12.875909; **certified 12.877096** (shift 3.4e-13, proof error 1.1e-13) | +1.44% | 1 round; stalled after it (decrement 2.99) |
| Path build-up, lifted, Newton column | the exact 2N-dimensional Newton direction at μN/\|D\| = 3e-2 | 12.860636. Certified only through the correction, at 28.926 | +1.32% | 1 round; stalled after it |

### 4λ (N = 25,600; tight certificate 27.601784; ε 1e-5)

| Run | What | η | Above tight | Work |
|---|---|---:|---:|---|
| Pod GCD basis | fast GCD, 900 s, 4 threads | 28.146837; **certified 28.149551** (shift 1.2e-8, proof error 1.6e-13) | +1.99% | k = 291 |
| Round 0 | restricted barrier from GCD's point | 28.0996 after 6 steps (not certified) | +1.80% | 184 s per step on 24 threads; stopped |

### Cap test at 4λ (fast GCD, ε 1e-5, `--ls fast --inner newton --batch-mode modes`)

AWS had no p5.4xlarge (H100) or g6e capacity in us-east-1, us-east-2 or us-west-2,
so these ran on g5.2xlarge pods (one A10G each), one GPU process per pod. The A10G
is 3–6× slower per iteration than the H100 (13 s early, about 50 s late). Every dual
certified with no correction, `MARGIN=1e-4`. Gaps are against the tight 27.601784.

| Run | Wall | Iterations | Constraints at end | Best certified | Above tight |
|---|---:|---:|---:|---:|---:|
| 15 per iteration, cap 600 | 20 min | 33 | 546 (cap not reached) | 27.818110 | +0.78% |
| 15 per iteration, cap 1,000 | 20 min | 33 | 563 (not reached) | 27.800417 | +0.72% |
| 15 per iteration, cap 2,000 | 20 min | 33 | 563 (not reached) | 27.807517 | +0.74% |
| 31 per iteration, cap 600 | 17.5 min | 26 | 600 (binding from iteration 20) | 27.843164 | +0.87% |
| 31 per iteration, cap 1,500 | 17.5 min | 24 | 761 (not reached) | 27.824706 | +0.81% |
| 15 per iteration, cap 600 | 60 min | 69 | 600 (binding from iteration 36) | 27.677904 | +0.28% |
| 15 per iteration, cap 1,500 | 60 min | 60 | 1,005 (not reached) | **27.607937** | **+0.022%** |

- **The 20-minute runs could not test the cap.** None reached 600 constraints, and the
  0.04% spread among them is run-to-run noise.
- **31 per iteration is no better than 15 at the same wall time.**
- **In the 60-minute pair, the runs track each other until the cap binds.** At
  iteration 51 the capped run stood at 27.713 and the uncapped one at 27.629. The
  uncapped run did fewer iterations (60 against 69) and still ended 0.25% tighter.

## Files and runs

- research/cgen/gcd_basis.py, research/cgen/rip.py, research/cgen/pod_chain.sh.
- Desktop runs: runs/20261104T0000Z-desktop-cgen-L1-gcd,
  runs/20261104T0005Z-desktop-cgen-L1-rip (end-of-path rounds; the trace holds the
  second, warm-restart run), runs/20261104T0010Z-desktop-cgen-L1-rip-newton,
  runs/20261104T0020Z-desktop-cgen-L1-rip-path-newton,
  runs/20261104T0030Z-desktop-cgen-L2-gcd and runs/20261104T0035Z-desktop-cgen-L2-rip
  (2 steps under desktop load 156; superseded by the pod runs).
- Pod runs: runs/20261104T0345Z-c8a.16xlarge-cgen-L{2,4}-*,
  runs/20261104T0355Z-c8a.16xlarge-cgen-L1-*, runs/20261104T0425Z-c8a.16xlarge-cgen-*.
  P.npy and state.npz are not committed (up to 60 MB each). Rebuild them with
  gcd_basis.py under the same seed.
- Cap test runs: runs/20261104T1540Z-g5.2xlarge-gcdfast-L4-k{600,1000,2000}-eps1e-5,
  runs/20261104T1645Z-g5.2xlarge-gcdfast-L4-b31-k{600,1500}-eps1e-5,
  runs/20261104T1750Z-g5.2xlarge-gcdfast-L4-long-k{600,1500}-eps1e-5.
- Spend: $9.79 in all, every pod down.
  - Survey and falsifier: AWS c8a.16xlarge slot cgen, 1.29 h, $4.49.
  - Cap test: g5.2xlarge slots gcdk (1.88 h, $2.27), gcdk1 (1.19 h, $1.46) and gcdk2
    (1.28 h, $1.57).
  - Desktop runs used $0. They stopped when Ian asked for a pod.
