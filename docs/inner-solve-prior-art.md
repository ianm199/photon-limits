# Inner-solve prior art: who got past the low-rank ALM stall

2026-11-02. Owner: prior-art thread. Reading plus desktop measurements under
2 minutes each, $0, no pod. Measurements: runs/20261102T183000Z-desktop-prior-art-sstar-spectrum.
Evidence tags: [code] read in source, [paper] read in the paper text,
[log] read in our run folders, [measured] computed here, [recalled] from
memory and not re-read.

## Answer

The optimum is nearly degenerate, and that makes the inner problem too stiff
for L-BFGS. At each certified IPM optimum, the dual slack S(y*) has 3 to 5 zero
eigenvalues in LDOS, which is the rank of X*. Above those sits a dense band of
tiny eigenvalues. The first eigenvalue above zero, relative to the largest, is
3.7e-6 at LDOS 0.5λ, 1.1e-7 at 1λ and 1e-10 to 1e-9 at 2λ. At 1560 px, 2,130 of
the 3,121 eigenvalues sit below 1e-8 of the largest. Those eigenvalues are the
curvature of the ALM subproblem along the directions that grow X into the
non-radiating subspace. The penalty directions have curvature of order ρ‖𝒜‖².
So the inner condition number climbs past 1e7 at 1λ, and L-BFGS crawls along a
nearly flat valley toward an optimum with tr X* = 1.8e5. cuLoRADS crawls the
same way on both failing instances, so copying LoRADS will not fix it. The
mechanism that gets past this gap is a Newton step solved by direct
factorization, which is what an interior-point method takes. Its iteration
count follows the central path and stayed between 70 and 117 on every instance
here. Our structured IPM (ipm/, built by the l1-route thread on the SDPT3 and
DSDP pattern) converged on both failing families. At 1560 px it needs the
trace row, because without it the dual has no strictly feasible point. Confidence 0.8 in the
mechanism. Confidence 0.85 that no published low-rank or first-order SDP
method converges at a gap this small.

## The evidence for the mechanism

### The gap shrinks with physical size [measured]

The table lists the eigenvalues of S(y*) = Σ yᵢFᵢ − F₀ at certified IPM duals,
relative to λ_max(S). The floor equals the IPM's ε shift. Counts are out of n.

| Instance | n | Eigenvalues at the floor (rank X* at most) | First eigenvalue above the floor | Eigenvalues below 1e-6 | Median |
|---|---:|---:|---:|---:|---:|
| G1 400 px | 801 | 4 | 2.8e-6 | 4 | 4.1e-4 |
| LDOS 0.5λ, Im χ 1e-2 | 401 (complex) | 3 | 3.7e-6 | 3 | 2.1e-4 |
| LDOS 1λ, Im χ 1e-2 | 1,601 (complex) | 4 | 1.1e-7 | 138 | 5.3e-6 |
| LDOS 2λ, Im χ 1e-2 | 6,401 (complex) | 5 | 8.6e-10, then 1.8e-9 (floor 7.8e-10) | 60 of the 60 computed | not computed |
| G1 1560 px, R = 1e4 binding | 3,121 | 4 (61 below 1e-10) | 4.9e-11 (floor 3.4e-11) | 3,107 | 1.3e-9 |

- solver-rs converges on the first two rows and stalls on the rest. The split
  falls between a gap of about 3e-6 and one of 1e-7.
- At 1λ the gap is 34 times smaller than at 0.5λ. Measured above the ε
  floor, the 2λ gap is 100 to 1,000 times smaller again; the shift blurs the
  exact figure. At 34 to 100 times per doubling, the gap at 7λ would sit near
  1e-12 to 1e-13 of λ_max. Confidence 0.6 in that extrapolation.
- The band above the floor is the non-radiating subspace that
  docs/g6a-frontier-plan.md describes. Only material loss penalizes it, so its
  scale tracks Im χ/|χ|² = 4e-4 times the multipliers.
- The 1560 px row uses the IPM dual of the same file that solver-rs ran
  (trace row R = 1e4, which binds). The IPM reached 0.99841 there in 90
  iterations. solver-rs stalled at 0.99797 and cuLoRADS at 0.99626.

Ding and Udell (arXiv 2002.10673) tie the error-bound constants of low-rank
SDPs to this gap, which is the smallest nonzero eigenvalue of S* [recalled,
0.6]. First-order and Burer–Monteiro rates degrade with it. IPM iteration
bounds do not depend on it.

### Rank is not the blocker [measured, log]

- At 1560 px the stalled factor V (rank 53) has 27 singular values with
  σ²/σ₁² above 1e-6, and σ²_min/σ₁² is 7e-16 at outer 12, 21 and 30. So V is
  numerically rank deficient. A rank-deficient second-order point of the
  factored convex subproblem is a global minimum of that subproblem (Burer and
  Monteiro 2005; Journée et al. 2010) [recalled, 0.85]. The run is slow, and
  no spurious local minimum traps it.
- At 1λ, rank X* is at most 4 and solver-rs held rank 17.
- The earlier rank tests agree. Rank 14 converges like rank 41 at 0.5λ. Rank
  17 against 65 made no difference at 1λ (HANDOFF log).
- Boumal, Voroninski and Bandeira's guarantee needs rank r with
  r(r+1)/2 > m and a constraint set that is a smooth manifold. Then every
  second-order critical point is optimal for almost all C. Waldspurger and
  Waters (1812.03046) show the threshold is essentially sharp. Here m ≈ 3,200
  gives r ≥ 80, so our runs at 17 to 53 sit below it. The guarantee is not
  needed while V stays rank deficient, as above. [recalled, 0.85; abstract
  read for 1812.03046]
- Solvers escape saddles by appending the min eigenvector of S as a new
  column, the Riemannian staircase. solver-rs does this only after a
  converged inner solve, so at 1λ and 1560 px it never fires. HALLaR,
  ManiSDP and SDPLR+ check every outer iteration, converged or not [code,
  paper]. Since V is rank deficient, ungating it would add columns the
  optimum does not need.

### cuLoRADS crawls the same way [log]

- **1560 px** (runs/20261102T061459Z-L40S-g1-modeconv-60x96-d2-timing-culorads):
  - The first ADMM phase diverged (primal objective −1.7e24 at iteration 50).
  - The re-optimization ALM then spent its 800-step inner cap on every outer
    iteration (In Iter grows by exactly 800 per row).
  - Its primal objective crept from 0.783 to 0.996 over 30 minutes.
  - Its dual objective swung between −167 and +52 between rows.
  - The final "gap 4e-4" is one sample from that swing. Its primal (0.99626)
    sits below the IPM optimum 0.99841.
- **1λ** (runs/20261102T065825Z-L40S-g5b-ldos-L1-imchi2-culorads):
  - The primal objective rose from 0.31 to 1.89 over 3 hours and was still
    rising.
  - The certified optimum is 3.8101, and a binary design reaches 3.4864. So
    the reported dual 1.885 is infeasible, and the reported gap of 2e-3 says
    nothing about optimality.

### The inner-solve traces

The l1-route thread is recording inner traces now
(runs/20261102T181500Z-c8a.8xlarge-l1route-innertrace-*, every 50 steps).

- **1λ: the gradient was not falling at the cap.** Within each 4,000-step
  inner solve, grad_rel bounces between about 0.4 and 300. Its value at the
  start, at the quartiles and at the end are the same order, in every outer
  iteration from 4 to 24. Meanwhile ρ climbs to 1e7 and the primal objective
  sits at 2.28. A larger cap buys more of the same steps. Confidence 0.85.
- **1560 px: the gradient was still falling, slowly.** In outer 10 and 11,
  grad_rel falls from 1e-2 to 7e-4 over 2,150 steps, and the rate drops from
  about one decade per 600 steps to about 0.4 decades per 1,000 steps. The
  earlier run (runs/20261102T160714Z-…) ended outer 13 to 30 at grad_rel 3e-5
  to 2e-4 against a target near 1e-8. At the slower rate, each inner solve
  would need roughly 10,000 more steps. Successive solves did not lower the
  end gradient, because ρ doubled on most of those outer iterations. So
  raising the cap might help at 1560 px, at 3 to 10 times the cost.
  Confidence 0.4 that a 32,000-step cap converges there. The innertrace run
  settles this once it reaches outer 13.

## What each method does at the step where we stall

Port cost assumes solver-rs or ipm/ as they are today.

| Method or project | What it does at the stall step | Evidence at our size or shape | Code pointer | Cost to port |
|---|---|---|---|---|
| Structured primal-dual IPM (ours, on the SDPT3 HKM + Mehrotra pattern, with the DSDP/HDSDP rank-1 Schur trick) | Takes a Newton step on the central path. The Schur matrix comes from about four GEMMs plus Hadamard products, because each pixel constraint is rank 2. A dense Cholesky solves it. | [log] G1 400 px: 117 iterations, 75 s. LDOS 1λ: 85 iterations, 3 min. LDOS 2λ: 70 iterations, 28 min on 46 threads. 1560 px with R: 90 iterations, 4.3 min. | ipm/sdpa_ipm.py (`Problem.schur`, `solve`), ipm/ldos_ipm.py; HDSDP github.com/COPT-Public/HDSDP | Done on CPU. A GPU port is mechanical: cuBLAS GEMMs and a cuSOLVER Cholesky. It needs about 8 dense n×n matrices. |
| LoRADS / cuLoRADS (COPT-Public/LoRADS, MIT) | **ALM phase:** L-BFGS with memory 2, cleared every 300 steps, and the same exact quartic line search as solver-rs. The inner stop is ‖∇L‖/(1+‖C‖∞) ≤ 0.1/ρ. The multiplier is updated after at most 800 steps, converged or not. ρ×2 happens only after an "easy" solve of 20 steps or fewer, or after the step total passes 5,000 or an EMA stall test fires. Hard solves add to a rank flag, and rank grows ×1.5 at 15, up to the Pataki bound. ALM exits at primal infeasibility 1e-3. ρ₀ = 1/√Σn. **ADMM phase:** X = UVᵀ with U and V separate. Each block update is a strongly convex quadratic, solved by CG on I + 𝒜_Vᵀ𝒜_V. C enters only the right-hand side. CG tolerance is min(pinf·1e-2, 1e-8) with at most 800 steps. ρ rises ×1.2 every 5 iterations up to 5,000. Re-optimization scales C and the multipliers ×5 and reruns ALM then ADMM. | [log] It crawls on both failing instances (section above). [paper] It is fast on max-cut-like families (G67 in 1.6 s, 2403.09133 Sec. 5). The cuLoRADS GPU paper is 2407.15049. | scratch/lorads/src/src/src_semi/: lorads_alg/lorads_alm.c:1206 `LORADS_ALMOptimize` (0.1/ρ at :1220, 800-step break at :1362, difficulty at :1369, ρ update at :1391); lorads_alg/lorads_admm.c:462 `linSysProduct`, :113 CG tolerance, :158 ρ schedule; data/lorads_solver.c:1323 `LORADS_ALMtoADMM`, :1477 objective rescale, :1577 ρ₀; main.c:55 defaults | ρ and rank rules: small. ADMM phase: medium. The solver-rs session already ported 0.1/ρ and ρ₀ = 1/√n with no effect on 1λ (HANDOFF). |
| SDPLR (Burer) and SDPLR+ (Huang and Gleich) | L-BFGS with memory 4 and the same exact quartic line search. The inner stop is ‖∇L‖/(1+‖C‖) ≤ 0.1/σ. σ×2 only after an inner solve of 10 steps or fewer. SDPLR fixes rank at the Pataki bound. SDPLR+ doubles rank when the gap stalls for 4 majors and reports a trace-bounded dual. | [paper, via ManiSDP] It stalls near 1e-7 on G32. No instance shaped like ours. | github.com/sburer/sdplr source/sdplrlib.c:156 (0.1/σ), :181–255 (difficulty and σ rule); luotuoqingshan/SDPLRPlus.jl coreop.jl `dual_obj` | Small. It is the same algorithm family as solver-rs, so expect the same stall. |
| HALLaR / cuHALLaR (Monteiro, Cifuentes et al.) | Inner solve is ADAP-AIPP: an accelerated inexact proximal point with FISTA backtracking. After every inner solve, converged or not, it takes a Frank–Wolfe step along the min eigenvector and adds one column. X stays in a trace ball, tr X ≤ τ². | [paper] Millions of rows, but rank 3 to 8 and m ≫ n, at ε = 1e-5 (2505.13719). Our G2a runs used only toy max-eig instances. | Closed: github.com/OPTHALLaR/HALLaR ships a binary only | Cannot port the code. The Frank–Wolfe rank step is small to add. |
| ManiSDP (Wang and Hu) and Manopt RTR (Boumal) | Riemannian trust region with an exact Hessian-vector product and truncated CG, at 20 Hessian calls × 4 TR iterations per ALM step. A full eig(S) every ALM step appends up to 8 negative eigenvectors and truncates small singular values. σ can fall as well as rise. | [paper] BQP moment relaxation, n = 7,261, KKT 3.5e-13 in 8.5 h. Max-cut n = 3,000 in 21.6 s. These are well-separated spectra. | github.com/wangjie212/ManiSDP-matlab src/primal/ManiSDP.m:53–73 | Medium. Truncated CG still needs about √κ steps per Newton step, about 3e3 to 3e4 at 1λ. |
| SDPNAL+ (Zhao, Sun, Toh; Yang, Sun, Toh) | ALM on the dual. The inner solve is semismooth Newton-CG on y, whose generalized Jacobian needs a full eigendecomposition of an n×n matrix per step. An ADMM+ phase warms it up. | [paper] QAP n = 9,261 in 14.5 h. ManiSDP reports it timing out on max-cut n ≥ 3,000. | NUS MATLAB release (not read) | Large. Each step costs an n³ eigendecomposition, as an IPM step does, and the CG part degrades without nondegeneracy. |
| STRIDE (Yang, Carlone et al.) | Inexact projected gradient, rank-one strides by Manopt local search, ADMM+ warm start. | [readme] It needs a rank-one optimum. | github.com/MIT-SPARK/STRIDE (core is obfuscated) | Not applicable. |
| SketchyCGAL (Yurtsever, Tropp et al.) | Conditional gradient with a Nyström sketch. | [paper] Relative accuracy 1e-1 in days at n ≈ 2e7. Observed rate about 1/ε. | github.com/alpyurtsever/SketchyCGAL | Not applicable at 1e-8. |
| PrecGD (Zhang, Fattahi, Zhang, 2206.03345) | Right-preconditions the gradient by (VᵀV + ηI)⁻¹. That fixes the slowdown when rank exceeds rank X*. | [log] docs/archive/solver-rs-precgd.md: no fewer inner iterations, and it diverges on G4. | solver-rs `--precgd` | Done; the falsifier fired. |
| Weighted-penalty PALM (Tang and Toh, 2605.17089, per subagent reading) | Penalty ‖𝒜(X)−b‖²_W with W ≈ (𝒜_V𝒜_Vᵀ)⁻¹ by sparse Cholesky, refreshed each outer iteration. | [paper, unverified by me] n = 4,096, m = 92k. | Not read | Medium. It evens out the penalty side. It leaves the small curvature from S* unchanged. |
| Princeton dolphindes (2504.10469) | A dual with at most about 10 generalized multipliers (GCD). BFGS or alternating Newton/gradient on those multipliers. The line search shrinks ×0.7 until a CHOLMOD Cholesky of Z(φ) succeeds, then backtracks. It adds a min-eigenvector barrier when feasibility forced a backtrack. Field variables keep Z about 0.2% dense. | [paper] 57,600 unknowns. The 4λ GCD run took 3,751 s. [code] The pixel-level dual appears only at 400 pixels, 800 multipliers, 5 to 44 s. GCD lands at 1.02 to 1.03× that dual. | github.com/physical-design-bounds/dolphindes @759ef85: dolphindes/cvxopt/optimization.py:127 `_line_search`, :237 `BFGS`, :523 `Alt_Newton_GD`; qcqp.py:245 `is_dual_feasible`; gcd.py:384 `max_proj_cstrt_num = 10` | Medium. It gives a valid but looser bound. Our certifier can check any such y. |
| COPT 9, MOSEK 11, SDPA, SDPT3, CSDP (hedge) | General IPMs. COPT and HDSDP exploit rank-1 data. MOSEK does not, as far as we found. | [paper] Mittelmann, 2026-10-28, 12-core Ryzen 9 5900X, max-cut shape n = m: G48mc n 3,001: COPT 6 s, SDPA 29 s, CSDP 25 s, MOSEK 58 s. G60mc n 7,001: COPT 172 s, SDPA 506 s, SDPT3 532 s, CSDP 5,153 s, MOSEK 6,144 s. | plato.asu.edu/ftp/sparse_sdp.html | COPT needs a license. Use it as an independent cross-check, not a dependency. |

Rows tagged [paper] come from three subagent reads of the papers and code
(LoRADS, SDPLR, ManiSDP and dolphindes pointers were re-checked here against the
source). Max-cut rows are an easier shape than ours: their S* has a clean gap,
which is why cuLoRADS solves G60 in about 1 s there.

## What the photonics groups did at their largest sizes

No one in the photonics literature solves the full pixel-level Shor SDP at
3,000+ dimensions with a low-rank or first-order method. Confidence 0.65; the
search covered the web, not a full arXiv listing.

- **Princeton (Chao, Amaolo, Molesky, Rodriguez).**
  - Their largest bounds (57,600 unknowns, 2504.10469) come from GCD: Newton or
    BFGS on at most about 10 generalized multipliers. A sparse Cholesky of
    Z(φ) in field variables guards every step.
  - App. B says first-order methods are slow at low loss and second-order
    methods are impractical at large N.
  - The bound is valid because the reported φ passed Cholesky. They report no
    tolerance or rounding analysis.
  - Earlier work (2209.08668, 2008.08168) used in-house BFGS on a few
    subregion or cluster constraints, with symmetry for the largest volumes.
  - [paper, code, 0.9]
- **Stanford (Angeris, Vučković, Boyd).**
  - The 63,001-variable runs (1811.12936, 2011.08002) solve a diagonal
    Fenchel dual, an SOCP, which is a weaker relaxation. Gurobi took about
    8 minutes; the diagonal dual took 48.5 s.
  - The mode-converter SDP (2204.05243) is about 20 × 20 pixels in SCS, with
    no tolerance reported. Their 0.981 is a loose solve of a relaxation whose
    certified value is 0.97864 (G1).
  - [paper, 0.9]
- **Miller group (Kuang, Miller).**
  - 2008.13325 uses maximally violated local constraints, two of them beyond
    the global ones in the example.
  - Kuang's thesis (2308.08698) says the local-constraint SDP costs O(N⁴) with
    an IPM and does not scale past N ≈ 10³.
  - The thesis lists Burer–Monteiro and Frank–Wolfe as future work, with a
    warning that without a Hessian they are sensitive to conditioning.
  - [paper, 0.9]
- **Gertler et al. (2303.17691).**
  - Chordal decomposition of the sparse QCQP reaches 100λ, but only on
    quasi-1D strips.
  - No backend solver or time is given.
  - [paper, 0.85]
- **Certification.** Everyone checks validity with a floating-point Cholesky,
  or not at all. No group reports a certified dual value. [paper, code, 0.8]

## Ranked recommendation

1. **Keep the structured IPM as the solver of record up to 3λ, and port its
   dense kernels to the GPU.** It is the only mechanism with evidence past the
   gap, and it is already built.
   - n = 801: passed (G1 400 px, 117 iterations, certified 0.97864405135).
   - n ≈ 3,200: passed (LDOS 1λ, 85 iterations; 1560 px with R, 90
     iterations).
   - Next falsifier, at 3λ (n = 14,401 complex): more than 200 iterations, any
     `schur_reg` above 0 before the gap reaches 1e-6, or per-iteration time
     off the n³ fit from 1λ and 2λ. Run one cheap step first. At 2λ, time a
     single CuPy Schur-plus-Cholesky step on an A100 against the 24 s CPU
     iteration.
   - Confidence 0.7 that 3λ converges within 200 iterations.
2. **Past dense memory (7λ), copy the dual-only route: DSDP dual scaling in
   Princeton's sparse field form.** The dual slack is then a sparse FDFD-stencil
   matrix with a cheap sparse Cholesky, the same object dolphindes factors with
   CHOLMOD. The step is still Newton with a direct factorization, so the gap
   should not matter. The cost moves into N sparse solves and one dense Schur
   Cholesky per iteration, as docs/l1-ldos-route.md estimates. Pixel clusters
   cut that further at a small loss of tightness.
   - n = 801: implement dual scaling on the dense 0.5λ problem. It must reach
     1.6465722 within 3 times the HKM iteration count (62).
   - n ≈ 3,200: the same at 1λ against 3.8100940 and 85 iterations.
   - It fails if the iteration count grows with L at fixed tolerance.
   - Confidence 0.5. DSDP needs a strictly feasible dual start, and our
     instances have one only with the ε shift.
3. **Use Princeton's GCD (dolphindes) as the fast fallback and as a
   cross-check.** It gives a valid bound at any size Cholesky can handle, at
   some cost in tightness.
   - n = 801: run examples/limits/LDOS_gcd.ipynb at 0.5λ on the desktop, in
     seconds. Compare its bound with the certified 1.6465722 (expect 1.02 to
     1.03×).
   - n ≈ 3,200: the same at 1λ against 3.8100940.
   - Feed both GCD multipliers to certifier/ dense mode.
   - It fails as a frontier route if the gap to the SDP grows past about 5% as
     L grows.
   - Confidence 0.6 that it stays within 5% at 1λ.

Not recommended as fixes, with the reason and the check that would change it:

- **LoRADS's schedule in solver-rs** (ρ grows only after an easy solve, ρ
  capped, rank grows on hard solves, ADMM phase). cuLoRADS runs all of these
  and crawls on both failing instances. Adopt the ρ rule only as hygiene: today
  ρ runs to 1e10 at 1λ, and dinf swings with it. It fails to help if 1λ with
  the rule still caps every inner solve over a 20-minute CPU pod run.
  Confidence 0.8 that it does.
- **Raising the inner cap.** At 1λ, no (the gradient is flat). At 1560 px it is
  possible but costly. The l1-route innertrace run decides: if grad_rel at step
  4,000 sits less than 10 times below step 500 in each outer iteration from 13
  on, a 32,000-step cap will not reach 1e-8.
- **PrecGD, higher rank, coarse-to-fine warm starts, ρ₀ sweeps.** Each was
  tried and failed (docs/archive/solver-rs-precgd.md, HANDOFF log).
- **Loss continuation** (solve at Im χ = 1e-1, warm start at 1e-2). It gives a
  better start, but the final problem keeps its gap, so the last digits still
  need to cross the flat valley. Confidence 0.6 that it cuts inner steps by
  less than 3 times at 1λ.
- **Riemannian trust region, SDPNAL+, weighted penalties.** Their inner CG
  still sees the S* gap, unless a preconditioner captures the near-null band.
  That band spans 138 directions below 1e-6 at 1λ and nearly all of n at
  1560 px. No published preconditioner does that.

## Interior point at scale, as a hedge

- **Generic per-iteration cost** is O(mn³ + m²n² + m³). With rank-2
  constraints and m ≈ n, the Schur matrix costs about a dozen n³ GEMMs. Memory
  is about 8 dense n × n matrices plus the m × m Schur matrix.
- **Off-the-shelf solvers on one CPU box.** COPT 9 solves max-cut-shaped
  n = m = 7,001 in 172 s on 12 cores (Mittelmann, 2026-10-28). MOSEK takes 36
  times longer, because it does not exploit rank-1 data.
- **Our IPM.** It measured 24 s per iteration at 2λ (n = 6,401 complex) on 46
  threads.
- **3λ (n = 14,401) on CPU.** About 270 s per iteration, and about 6 h on a
  c8a.16xlarge (docs/l1-ldos-route.md). On one 80 GB GPU it should take well
  under an hour.
- **7λ (n = 78,401).** Each dense matrix is 98 GB, so the dense primal-dual
  method stops and the dual-only route above takes over.
- **SDPA-GMP.** The SDPA project calls it tens to hundreds of times slower
  than SDPA. Budget hours at n ≈ 1,000 [paper, 0.5]. Use it only to check a
  small instance's digits.
- **GPU IPMs.** We found no 2024–2026 GPU IPM for SDP. The GPU solvers on
  Mittelmann's page are first-order or low-rank (cuLoRADS, cuHALLaR, COPT's
  PDSDP).

## Claims, confidence and falsifiers

- **The stall comes from the S* gap (0.8).** Falsifier: a first-order or BM
  run that converges to 1e-8 at LDOS 1λ (gap 1.1e-7), or one that stalls on
  G1 400 px or LDOS 0.5λ (gap about 3e-6) at an unchanged tolerance.
- **Rank does not cause the stall (0.75).** Falsifier: 1560 px at rank 80
  (the Pataki bound) converging where rank 53 stalls, with everything else
  unchanged.
- **cuLoRADS does not get past it (0.9).** Falsifier: a cuLoRADS run on the
  1λ file whose dual certifies within 1e-3 of 3.8101.
- **The gap falls 30 to 1,000 times per doubling of L (0.6).** Falsifier: the S*
  spectrum of a 3λ IPM optimum with a first gap above 1e-10.
