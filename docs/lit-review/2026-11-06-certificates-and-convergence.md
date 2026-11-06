# Certificates at low loss, IPM stalls, and the Morrison paper

2026-11-06. Reading only. No compute was run for this note.

Tags: **[read]** I read the text myself. **[relayed]** a Sonnet subagent read it and I did not re-open it. **[abstract]** abstract or listing only. **[repo]** a number from a stored run in this repository. Confidence is my probability that the claim holds as stated.

## Findings

### 1. The 57% correction comes from the certifier's default margin (confidence 0.85)

The 778-voxel run certified 23.99 against a raw 15.31. The stored certificate shows why the correction is large.

- The certifier raised y_ν by t = 0.001861, which cost 59.57 of the 98.19 raw objective. [repo] `runs/20261105T225946Z-x3d-a2-R03-inside/r20-inside-comp-total/certificate.json`.
- The margin it used was τ = 9.14e-8. The proof slack was 1.47e-13, about 6e5 times smaller. The certificate says `"margin": "file"`.
- The cost is c_ν/d × τ = 3.2e4 / 4.9e-5 × τ = 6.5e8 × τ. At τ = 9.14e-8 that is 59.5, which matches.
- The default margin is τ = 8·slack + 2^-30·max|F|. The 2^-30·max|F| term gives the 9e-8. `certifier/README.md` ("Margins and their cost", and the `--margin tight` paragraph) says this term dominates at large R. `docs/g6a-dense-certifier.md` says the same.
- `voxel_ipm.py` calls `certify dense-ldos` with no `--margin` argument (`research/3d/voxel_ipm.py`, lines 305–307).
- With `--margin tight`, τ ≈ 4·1.5e-13 + 2^-52·98 ≈ 6e-13. The cost is then 6.5e8 × 6e-13 ≈ 4e-4. That moves the physical bound from 15.307 to about 15.3077.
- The raw dual is already the SDP optimum. The IPM ended at pobj 98.18702637 and dobj 98.18702645, a relative gap of 8e-10 ([repo] `trace.jsonl`, iteration 98). So the 8.7 points of the correction are all repair cost.

Falsifier: rerun `certify dense-ldos` on the stored `spec.json`, `G.c128` and `y_dense.npy` with `--margin tight`. If the direct re-check fails four margin increases, or the bound stays above 16, this finding is wrong. Run it on a pod, not here.

If it holds, the ε-margin plan is not needed for this instance. The earlier note `2026-11-05-rigorous-sdp-certification.md` sizes the cost of an ε solve as ε·tr X*. Its price-floor argument is correct. It does not say the default margin sits 6e5 times above the proof slack here.

### 2. "Stalled" here means the primal residual hit a noise floor, after the dual had converged (confidence 0.8)

The same trace shows the following. [repo]

- The dual objective reaches 98.18702645454 at iteration 54. It ends at 98.18702645477 at iteration 103. That is a change of 2e-12 relative over 49 more iterations.
- Dual infeasibility is 1.6e-16 from iteration 36 onward.
- Primal infeasibility sits between 7e-9 and 3e-8 from iteration 36 to the end. The default `ptol` is 1e-8, so the test passes or fails by noise.
- The primal step length `ap` then collapses (6e-4 at iteration 98, 5e-10 at iteration 102). The four-iteration step test in `ipm/ldos_ipm.py` (lines 252–254) fires at iteration 103.
- Mean time per iteration is 4.6 s at m = 4669.
- `ldos_ipm.solve` already has a dual-stagnation stop, `dstall`, and its default is 0.

So about half the iterations and half the wall time went to a primal residual that cannot improve. The certifier reads only y.

Why the residual floors: Sturm warns that X⁻¹ products lose accuracy when X nears singularity, and "even more pronounced if the sequence X(1), X(2), … is unbounded" ([Sturm 2003](https://optimization-online.org/2001/05/323/), Math. Program. 95:219–247, [relayed] quotes; paper existence confirmed by search). Our tr X* is about 1e10 at low loss. That fit is my inference (0.5). Sturm's remedy is for the Nesterov–Todd direction, not HKM.

Backward error does not bound forward error on these problems. [Pataki 2026](https://arxiv.org/html/2607.12942) [relayed, partial] reports a DIMACS error of 3.3e-6 with a forward error of 16.1 on a small SDP without strict complementarity. So a small residual alone says little about distance to the optimum. Here the certificate does not depend on that distance.

The 3× runtime overshoot at 1,386 voxels is not explained by any source I found. The killed runs left no trace, so iteration count versus per-iteration cost is still unknown (`docs/3d-plan.md` says the solver emits nothing until it ends).

### 3. How the solver family documents the same trouble

- SDPT3 perturbs its Schur matrix: M ← M + ρ·diag(M) + λ·ΣAAᵀ, with ρ and λ shrinking geometrically. It raises tiny diagonal entries to 1 when the condition number exceeds 1e14. The author calls this "a delicate trade-off" between stability and accuracy. Source: [Ito, "A Study on the Algorithm and Implementation of SDPT3"](https://arxiv.org/pdf/2512.24623), §6.1 [relayed; I confirmed only the title and abstract].
- HDSDP (dual scaling) warns that M can become ill-conditioned near the optimum, that dense full-rank constraints give it no advantage, and that "for some applications dual method fails to recover a correct primal solution" ([arXiv 2207.13862](https://arxiv.org/pdf/2207.13862), [relayed]). Our per-voxel constraint matrices have rank 2, so the dense-constraint caution does not apply.
- Todd–Toh–Tütüncü found the AHO direction most accurate near the boundary (reported in Sturm 2003, [relayed]). Superlinear convergence of HKM needs strict complementarity (Kojima–Shida–Shindoh line, [relayed from snippets]).
- Kuang's thesis says the specialized solvers "are sensitive to problem conditioning, requiring us to switch from the ill-conditioned differential formulation … back to the well-conditioned integral formulation" ([arXiv 2308.08698](https://arxiv.org/pdf/2308.08698), ch. 7, [relayed]). Our dense-G form is the integral formulation.
- The Princeton group's current failure is the same one: "Limit curves terminate where the solver could not find an initial dual-feasible point" ([arXiv 2610.42003](https://arxiv.org/abs/2610.42003), χ = 5 + 1e-6i, from the earlier note).
- For the trace constraint: `docs/l1-ldos-route.md` records an IPM that stalls with the trace multiplier pinned at 0 and converges in 90 iterations with a placeholder trace row. HDSDP says an empty dual interior makes the embedding "spend a long time deciding feasibility" ([relayed]). That matches.

### 4. Certificate cost accounting in the verified-SDP literature

- Jansson's bound carries a multiplicity factor: f_p ≥ bᵀỹ + l·d⁻·x̄, where l is the number of negative eigenvalues of the dual slack and x̄ bounds λ_max(X) ([arXiv 0707.4366](https://ar5iv.labs.arxiv.org/html/0707.4366), Corollary 6.1(a), **[read]**; the Max-Cut form is l·n·d⁻ in Corollary 9.1). The earlier note wrote the factor as the block size. This form is cheaper only if the negative space is small and λ_max(X) is far below tr X. Our X has λ₂/λ₁ of 0.1–0.5 and rank 8–11 (`research/3d/README.md`), so λ_max(X) is within a small factor of tr X and the gain is small.
- Huang and Gleich give the same formula for any λ when tr X ≤ α: ⟨C,X⟩ − ⟨C,X*⟩ ≤ ⟨C,X⟩ − λᵀb − α·min{λ_min(C − A*(λ)), 0} ([arXiv 2406.10407](https://arxiv.org/abs/2406.10407), Corollary 2, [relayed]). It applies to the output of a low-rank solver.
- Naceur, Wang, Magron and Acín lift a rounded Gram matrix by adding ε·I with ε = −μ_min, exact in rationals, with Arb enclosures for μ_min. Their CHSH bound moves from 2.828427122879 to 2.828427125402. They write that "bound lifting scales with Gram block size" ([arXiv 2512.17713](https://arxiv.org/html/2512.17713v1), [relayed; the earlier note re-opened it]). This is the margin-times-trace floor in another setting.
- No source states the floor "margin μ in metric W costs at least μ·tr(W X*)" as a theorem. It follows from weak duality, and the earlier note proves it. Treat it as ours.
- Rump has two 2026 SIMAX papers, "Verified error bounds for sparse systems", [Part I](https://www.tuhh.de/ti3/paper/rump/sparselss_I_final.pdf) and [Part II](https://www.tuhh.de/ti3/paper/rump/sparselss_II_final.pdf) (inertia-based bounds). Part II says its algorithms solve Challenge 10.15 of his 2010 survey. It verifies 96 of 96 symmetric indefinite and 35 of 35 SPD SuiteSparse matrices, n between 1e3 and 1e5, condition up to 1e16, with K-fold-precision residuals (`spProdK`) and equilibration [relayed, partial text extraction]. The earlier note said no verified inertia exists at scale, with confidence 0.6. That statement needs softening. Our saddle (628,481 rows) is larger than anything in these tables, and the method is the same family as our double-double witness.
- Cohn, de Laat and Leijenhorst change coordinates so the optimal face becomes positive definite, then round exactly ([arXiv 2403.16874](https://arxiv.org/abs/2403.16874), [relayed]). Their largest case needed 219,131 s to solve and 6,147 s to round. It is exact by construction and reports no bound loss.
- Correction to the earlier note: the SAS 2016 paper "Validating numerical semidefinite programming solvers for polynomial invariants" is by Roux, Voronin and Sankaranarayanan (Formal Methods Syst. Des. 53(2):286–312, 2018), not Roux, Voisin and Magron ([relayed], bibliographic record only). I did not read its method.
- VSDP 2012 returns an upper bound of +∞ for ill-posed problems and says "the distance to the next primal infeasible problem is zero" ([manual](https://optimization-online.org/wp-content/uploads/2013/01/3724.pdf), [relayed]). I found no ε-perturbation step in the text the subagent extracted. The perturbation step is in the 2007 SINUM paper, which the earlier note read.
- Löfberg and Henrion: I found no rigorous-dual-bound method by either. The closest is YALMIP's [strictly feasible sum-of-squares page](https://yalmip.github.io/Strictly-feasible-sum-of-squares) ([relayed]). It says that in the image (dual) form a violated PSD constraint leaves the certificate "theoretically useless", and that the kernel form can relate the smallest eigenvalue of X to the largest constraint violation (citing Löfberg, IEEE TAC 54(5):1007–1011, 2009). Our F(y) is the image form. This matches the need for a bound on X.

### 5. What photonics-bounds papers do at low loss

None of them certify a bound rigorously, scale the dual by Im χ, or use a loss-weighted norm in the solver. They use six other devices.

| Device | Source |
|---|---|
| Closed form in ζ = \|χ\|²/Im χ for one or two global constraints | [1903.07968](https://arxiv.org/abs/1903.07968), [1907.04418](https://arxiv.org/abs/1907.04418), [2001.11531](https://arxiv.org/abs/2001.11531) (earlier note, [read]) |
| Complex frequency ω̃ = ω₀(1 + i/2Q) | Kuang–Miller [2008.13325](https://arxiv.org/abs/2008.13325); Chao et al. [2209.08668](https://arxiv.org/abs/2209.08668); Shim et al. [2112.10816](https://arxiv.org/abs/2112.10816), who add δ = 0.1 "to avoid the singularities and infinite-Q resonances … which cause numerical instabilities" [relayed] |
| Limit of vanishing loss, taken by hand | Gustafsson [2405.11499](https://arxiv.org/abs/2405.11499): "Bounds for lossless cases solved using CM must hence be treated in the limit of vanishing losses." It diagonalizes the dual for one or two multipliers [relayed] |
| A dual that stays finite only if some constraint combination is positive definite | Amaolo–Molesky–Rodriguez, Shannon capacity [2409.02089](https://arxiv.org/abs/2409.02089): "if the constraint matrix A … is indefinite, then the optimum diverges" [relayed]. This is our near-singular Asym part, written down for the global case |
| Cholesky-protected Newton or BFGS on few multipliers | Princeton GCD (1% tolerance, from the earlier note); Chao et al. use "an in-house implementation of BFGS" [relayed]; Capek and Jelinek's FunBo (Newton with Cholesky step control, cost about n^3.4, [2110.05312](https://arxiv.org/abs/2110.05312)) [relayed] |
| Primal-side loss ramp | Q-ramping in 2504.10469; Shaker–Chao–Johnson [2511.16643](https://arxiv.org/abs/2511.16643) multiply ε by (1 + iα) and send α → 0 [relayed] |

Values of Im χ in published bound computations (from this note and the earlier ones):

- 2008.08168: Im χ = 1e-2 and lower. At 1e-2 and below "the corresponding optimal polarization field implies large local constraint violations". No solver, tolerance or gap is stated.
- Gustafsson 1912.06699: ε = 11 + 1e-5i, global constraints.
- dolphindes notebooks: χ = 4 + 1e-4i.
- Gearbox cavities 2610.42003: χ = 5 + 1e-6i, with the dual-feasibility failure quoted above.
- Virally et al. 2510.01128: χ = 13.6 + 0.05i, two global constraints.

Solvers named: Angeris et al. [2204.05243](https://arxiv.org/abs/2204.05243) use SCS through JuMP. Dalklint and Sigmund ([2410.20375](https://arxiv.org/abs/2410.20375)) use MOSEK in CVX and write that "we cannot guarantee the tightness … due to the numerics involved … sensitive to … scaling and round-off errors" [relayed]. Gertler et al. [2303.17691](https://arxiv.org/abs/2303.17691) name only SparseCoLO for the clique decomposition. Kuang–Miller name no solver but report "widely separated numerical scales" with global constraints only.

The one rigorous-looking report is Lee ([arXiv 2608.08492](https://arxiv.org/abs/2608.08492), a plasmonic solar-chemistry paper): "A dual largest-eigenvalue correction ensured positive-semidefinite slack, so reported dual objectives are certified upper bounds" [relayed, main text and Methods]. The problem has 9 voxels, and the check is floating point.

### 6. Morrison et al. (PR Applied 26, 034051): read in full; it is not a bound paper

The full text is public. The Ma Lab [publications page](https://sites.google.com/berkeley.edu/ma-lab/publications) links a PDF on Google Drive. The code is at [github.com/Ma-lab-cal/ConvexPreOpt](https://github.com/Ma-lab-cal/ConvexPreOpt) (MIT, Python, needs a MOSEK license). The journal page is [10.1103/lh46-y9hy](https://journals.aps.org/prapplied/abstract/10.1103/lh46-y9hy). No arXiv version exists. **[read]**, 18 pages. Local copy: `/tmp/scratch/morrison/morrison.pdf`, with text beside it. The journal says the accepted manuscript opens on 2027-09-23, but the lab link is already public.

What it does:

- It lifts the fields to X = x̂x̂ᵀ, relaxes rank 1, and solves the SDP once to get a starting design (a choice map plus an ambiguity map) for gradient topology optimization.
- Constraint set: one product constraint per pixel, r_A·r_B = 0, where r_A and r_B are the local Maxwell residuals if the pixel is silicon or silica. The real and imaginary parts give four products per pixel per frequency pair. Also (X)_ss = 1 and a trace penalty γ = 0.01 (Eq. C5).
- Eight devices: four silicon photonic (long-pass filter 1310/1550 nm, wavelength demultiplexer, TM00/TM10 mode splitter, phase-locked 1:3 fan-out) and four microwave. SDP size is 8.7e6 to 2.1e7 free variables for the photonic ones, solved in 0.65 to 3.3 CPU-hours on an i9-14900KF with 128 GB (Table I).
- Solver: MOSEK 10.2.17, interior point, chordal decomposition (Appendix C).
- The SDP lives on a 2D effective-index slice of a 220 nm layer. Non-designable pixels are eliminated by an exact Schur complement, which cuts the variable count 9–24× (Appendix A, Eq. A2). That elimination is the same reduction as our dense Green-function form. Only the final refinement is full 3D.
- The authors write: "SDP formulations for problems with material variation in all three dimensions remain an open scalability challenge."

What it does not do:

- It reports no SDP value as a bound, no LDOS or radiated-power objective, no Im χ study, no certification and no rounding analysis.
- Its only tightness measure is g, the gap between the relaxed objective and the objective of its own rank-1 projection (Appendix H). The authors say the true relaxation gap "cannot be reliably computed".

Prior-art threat to a "per-voxel 3D bound" claim: low (0.9). The per-pixel SDP here is 2D, uncertified, and aimed at design. The claim that holds up against it is "certified, 3D vector, per-voxel, LDOS". The claim "first per-pixel SDP on a photonic device" does not hold up, since Gertler et al. and this paper both exist.

Useful for us: it solves a sparse field-space SDP of 1e7 variables on one workstation with MOSEK's chordal path. It also cites the rank-promoting trace and spectral penalties of Liu et al. for choosing among near-optimal X.

### 7. Faster solvers for degenerate problems: no evidence at our accuracy

- [Mittelmann, sparse SDP benchmark, 28 Oct 2026](https://plato.asu.edu/ftp/sparse_sdp.html) [relayed]: 75 instances. Solved: MOSEK 11.2.3 73, COPT 9.0.0 75, SDPT3 69, cuLoRADS 1.1.0 73. Instances with some DIMACS error above 1e-4: cuLoRADS 29, SDPT3 13, MOSEK 0. The benchmark says nothing at 1e-8.
- cuLoRADS reports ε = 1e-5 ([arXiv 2407.15049](https://arxiv.org/pdf/2407.15049), [relayed]). cuHALLaR uses ε = 1e-5 with a largest run ending at 4.1e-3 ([arXiv 2505.13719](https://arxiv.org/html/2505.13719v2), [relayed]). CARDAL uses 1e-4 tolerances ([arXiv 2607.17933](https://arxiv.org/pdf/2607.17933), [relayed]).
- ManiSDP is the only 1e-8 evidence on degenerate problems ([paper](https://wangjie212.github.io/jiewang/research/manisdp.pdf), [relayed]). It is CPU MATLAB, runs a full eigendecomposition per step, and says it "may not be suitable for large-scale problems".
- Burer–Monteiro guarantees (Boumal–Voroninski–Bandeira; [Cifuentes, arXiv 1904.07147](https://arxiv.org/abs/1904.07147)) need generic constraints. A Maxwell-structured A and an LDOS cost are not generic ([relayed]). Ding and Udell note spurious second-order critical points even for a rank-1 SDP ([arXiv 2002.10673](https://arxiv.org/abs/2002.10673), snippet). The Miller–Monticone tutorial cites Burer–Monteiro and Boumal et al. only as promising directions ([arXiv 2605.24738](https://arxiv.org/abs/2605.24738), bibliography items 291–294, **[read]** in the local text).
- ADMM, SCS or Burer–Monteiro applied to LDOS bound SDPs by a photonics group: only Angeris et al. (SCS, 2204.05243), and the tightness caveat from Dalklint above. Chao et al. say earlier low-rank attempts were "only applied to small-scale problems" ([2504.10469](https://arxiv.org/abs/2504.10469), [read] by the earlier note).

## What to try, ranked

1. **Rerun the 778-voxel certificate with `--margin tight`** (stored inputs, one pod run, minutes). Expected: about 15.31. If it holds, add `--margin tight` to `voxel_ipm.certify_dense` and rerun the R = 0.3λ rows. Falsifier in finding 1.
2. **Stop the IPM on dual stagnation.** Pass a nonzero `dstall` (1e-9 relative would have stopped near iteration 55). Certify y from that iteration and compare with the iteration-103 y. Falsifier: the certified bound from the early y differs by more than 1e-6 relative. Expected saving: about half the wall time on the 778-voxel run.
3. **Add a per-iteration progress line** to `voxel_ipm.py` before any 1,400-voxel rerun, as `docs/3d-plan.md` already says. Compare the measured seconds per iteration with 4.6 s × (8317/4669)³ ≈ 26 s. That separates "more iterations" from "slower iterations".
4. **Check the constraint Gram matrix for dependent rows** (m × m, cheap on a pod). If dependent rows exist, drop them. The only source for this is a CSDP mailing-list report that I could not open ([relayed], snippet), so treat the benefit as unproven.
5. **Size any ε solve by the proof slack, not the file margin.** Price: ε·tr X* in the shift metric, or R·τ along y_ν. With R = 6.5e8, a margin of 1e-12 costs about 6.5e-4 of the 98.19 raw objective along y_ν. Use ε only where the tight-margin re-check fails.
6. **Try the SDPT3 Schur perturbation** (ρ·diag(M) shrinking geometrically) as an option beside the existing `schur_reg`. Tag: changes the search direction, so check that dobj matches the unperturbed run to 1e-9.
7. **Form the Schur products in long double** on one iteration near the floor and compare M. This tests the Sturm cancellation explanation (0.5).
8. **Read Morrison's repository** for its MOSEK chordal setup if a sparse field-space formulation is ever worth trying at 2D slice sizes. Not for the 3D claim.
9. **Do not spend time on** Jansson's l_j refinement (small gain, finding 4) or on switching to cuLoRADS, cuHALLaR or CARDAL for the certified path (accuracy 1e-4 to 1e-5, finding 7).

## Corrections to earlier notes

- `docs/3d-plan.md` and `2026-11-05-3d-bounds.md` call Morrison et al. paywalled and unread. It is public through the lab page and is a 2D-slice design method (finding 6).
- `2026-11-05-rigorous-sdp-certification.md` states the Jansson bound with the block size as the multiplier. The source form uses l, the number of negative eigenvalues (finding 4).
- The same note says no verified inertia is known at scale. Rump's 2026 SIMAX papers verify sparse symmetric indefinite systems up to n = 1e5 with the same method family (finding 4).
- The IPM review cites Sturm 2000 and 2002 but not Sturm 2003 (finding 2).
- Kuang–Miller's supplement reports a scaling failure with global constraints only. "Nothing reported" in the earlier numerics note is too strong [relayed].
- Gertler et al. name SparseCoLO, not a solver [relayed].

## Not found

- A rigorous or interval-arithmetic bound in any photonics or EM bound paper. Lee's 9-voxel floating-point eigenvalue shift is the closest.
- A Löfberg or Henrion method that turns an SDP dual into a rigorous bound.
- A published statement that margin in a fixed metric costs at least μ·tr(W X*).
- Any photonics paper that rescales the dual by Im χ for conditioning, or uses a loss-weighted norm inside the solver.
- An arXiv listing for Amaolo et al., "lossless limits" (the gearbox paper cites it as in preparation). The subagent saw ten Amaolo papers, newest 2610.42003. Coverage of new preprints in the tools I used is incomplete.
- Any 2026 paper with per-voxel 3D vector bounds at scale, or a certified local-constraint SDP.
- An IPM that switches to extended precision for the final iterations.
- Any evidence that a first-order or GPU low-rank SDP solver reaches 1e-8 on a problem with a 1e-10 spectral gap.
- Explanation of the 3× runtime overshoot at 1,386 voxels (finding 2).
- The Hsu, Monticone, Alù and Fan-group numerics. The subagent did not cover them.

## Corrections from the independent review (6 Nov)

From `docs/review-2026-11-06-a2-continuum.html`, section 03:

- The Gearbox paper's "could not find an initial dual-feasible point" limitation belongs to its main lossless χ = 2 figure, not the χ = 5 + 10⁻⁶i supplemental case. Ref. [21] carries no title; "lossless limits" was inferred from context.
- Burer–Monteiro guarantees: Cifuentes gives separate generic-cost and generic-constraint results (1904.07147, Theorems 1–3). Genericity of constraints is not a universal requirement.
- Morrison et al. is not irrelevant: its local residual-product relaxation is related methodology and reports relaxed objectives, though it gives no 3D upper bound.
