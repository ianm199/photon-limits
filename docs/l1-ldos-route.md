# Certified bounds where the low-rank solver stalls: the structured interior-point route

2026-11-02. Owner: l1-route thread. Code in `ipm/`. Pod slot `ldos-l1`.

## Result

A primal-dual interior-point method (IPM) that exploits the rank-2 pixel
constraints solves both problem families where solver-rs's inner L-BFGS
stalls. Every bound below passed the independent certifier with no identity
correction (R never enters).

| Instance | Certified bound | Primal (ε removed) | Iterations | Wall time, hardware | Best binary design |
|---|---:|---:|---:|---|---:|
| LDOS 0.5λ, Im χ 1e-2 | **1.6465722** | 1.6465717 | 62 | 16 s, desktop, 1 thread | |
| LDOS 1λ, Im χ 1e-2 | **3.8100940** | | 85 to converge | 180 s, c8a.16xlarge, 16 threads | 3.4864 |
| LDOS 1λ, Im χ 1e-4 | **4.5733051** | | 75 | 205 s, c8a.16xlarge, 6 threads | 3.7502 |
| LDOS 2λ, Im χ 1e-2 | **12.693391** | 12.639449 | 70 | 28 min, c8a.16xlarge, 46 threads | 1.185 (thresholding failed) |
| G1 mode converter, 400 px | **0.97864405135** | 0.97864405000 | 117 | 75 s, c8a.8xlarge, 5 threads | 0.9659 |
| G1 mode converter, 1560 px, placeholder trace bound R = 1e4 | 0.99841370 (not a bound: R is a placeholder and binds) | 0.99840367 | 90 | 257 s, c8a.8xlarge, 30 threads | 0.98121 |
| G1 mode converter, 1560 px, no trace constraint | none: the IPM stalls, no strictly feasible dual | | 150 | 497 s | |

- **The previous 1λ picture was wrong.** The handoff put the 1λ, Im χ = 1e-2
  value near 1.7 by extrapolation. A topology-optimized binary design reaches
  η = 3.4864 at that size, so no valid bound can sit below it. The dual
  certifies 3.8100940 from above. The IPM primal, at relative infeasibility
  9e-10, meets it to 1.5e-10 in the ε-shifted problem, so the relaxation value
  lies within ε·tr X* of 3.8100940. solver-rs's feasible primals (2.286, 1.520) and cuLoRADS's raw
  1.885 all stopped short of the optimum.
- **Small cases get tighter too.** LDOS 0.5λ beats the previous best R-free
  certificate (1.6465743, dual recovery) by 2e-6. G1 400 px beats the
  recovery-plus-polish certificate (0.9786440519) by 6e-10.
- **2λ pays for ε.** tr X* is 5.9e6 there, and the certifier's proof slack
  grows to 3.4e-9, so ε = 1e-8 was needed. That shift costs 0.054 in η: the
  relaxation sits in [12.6394, 12.6934]. The same dual with ε = 1e-10 and the
  identity correction (`--margin tight`) certifies only 12.809.
- **The 1560 px mode converter has a formulation blocker as well.** With the
  trace multiplier pinned at 0, the IPM stalls: after 150 iterations primal
  infeasibility is still 1.7 and both step lengths stay below 0.02. An IPM
  does not care about conditioning, so this points at a relaxation with no
  strictly feasible dual. With the placeholder trace constraint
  tr X + Σ s ≤ R = 1e4 the same IPM converges in 90 iterations (4 minutes).
  At that optimum tr X* = 9,998, so the constraint binds (μ = 3.3e-8, worth
  3.3e-4 of the objective). The certifier accepts the dual without correction
  at 0.9984137, but that number bounds only the R-truncated relaxation. The
  binding constraint says the untruncated relaxation wants tr X above 1e4.
  The stall without it suggests (confidence 0.6) primal directions of
  unbounded trace, which would leave no strictly feasible dual. Falsifier:
  the IPM converging without the constraint at a larger placeholder-free
  setting, or with R = 1e6 at a finite tr X* below R. A certified 1560 px bound therefore needs a valid
  trace bound R first (the auxiliary SDP gave none below 1e10), or a stronger
  relaxation. A better inner solver alone will not produce one. The same
  instance family at 2× resolution and the original size (1600 px, 400 px)
  certifies with μ = 0, so the problem is physical size, as in LDOS.
- **Against Princeton.** Fig. 2a of arXiv 2504.10469 reads 4.4 ± 0.1 at 1λ,
  Im χ = 1e-4. We certify 4.5733 for the exact pixel-level Shor relaxation.
  Their GCD bound can only sit at or above that relaxation if the setups
  match, so the 1.7σ gap points at a geometry or figure-reading difference.
  Our 0.5λ value matched theirs (1.6538 against 1.66 ± 0.03).

Certificates (certifier source_sha256 dd2c2508…, unchanged):

- LDOS 1λ, Im χ 1e-2 (y sha256 cae413ee…5c75): dense mode certifies
  3.810093995839194 (λ_min ≥ 9.65e-11). File mode on
  g5b-ldos-L1-imchi2.dat-s certifies 3.8100939958391926 (λ_min ≥ 3.4e-11).
  builder/build_g4.py wrote the file. The dense spec comes from
  instances/dense/ldos-L1 through `ipm/make_spec.py`. The two inputs agree.
- LDOS 1λ, Im χ 1e-4: dense mode with κ = 16,964 certifies 4.573305135206519.
  File mode with κ = 15,000 certifies 4.5733051352065175. With κ = 1100 the
  certifier refuses, because F_ν is then not positive definite.
  `ipm/remap_kappa.py` re-expresses y for another κ without changing F(y).
- LDOS 2λ, Im χ 1e-2 (y sha256 b217c82c…3630): dense mode with κ = 3069
  certifies 12.693390764531514 (λ_min ≥ 7.4e-9) in 7.7 s on 16 threads.
- G1 400 px (y sha256 37a61749…4b54): file mode certifies 0.9786440513459465
  with the trace multiplier pinned at 0 (`--fix-zero 802`).
- Runs: runs/2026110{2T163626Z,2T165500Z,2T180000Z}-*-l1route-*.

## Why the interior-point method works where the low-rank solver stalls

solver-rs's inner L-BFGS must resolve directions that the objective barely
penalizes. In LDOS these are the non-radiating null space of Asym(G), which
only material loss penalizes, so the inner condition number grows like
|χ|²/Im χ. The mode converter at 1560 px shows the same stall: every inner
solve ends at the 4,000-step cap. An IPM takes Newton steps on the central
path and solves each Newton system with a direct Cholesky factorization. Bad
conditioning then costs digits, not iterations. Iteration counts stay between
62 and 150 across every case above.

Generic IPMs are slow here for a different reason. The Schur complement has
m ≈ n rows, and a generic code forms each entry from the constraint matrices.
CSDP needed about 8 minutes per iteration at 1λ. But each pixel constraint is
Sym(e_k u_kᵀ): one row and column of the matrix (Herm(α e_j q_jᴴ) in the
complex LDOS form). So every Schur entry tr(F_i X F_j S⁻¹) is a sum of four
products of entries of UX, US⁻¹, UXUᵀ, US⁻¹Uᵀ, X and S⁻¹. Four GEMMs and some
Hadamard products build the whole matrix. One iteration costs about a dozen
n³ operations, independent of m. The few constraints without this structure
(the G1 normalization Q) cost three GEMMs each. The HKM direction with a
Mehrotra corrector follows SDPT3. `ipm/tests/` checks every operator against
brute-force traces.

- `ipm/ldos_ipm.py` solves the dense LDOS family in complex Hermitian form,
  from the dense-ldos spec and G file that the certifier reads.
- `ipm/sdpa_ipm.py` reads any SDPA file with one SDP block and an optional LP
  block. It detects the row-structured constraints itself.

## Certifying without R

The solver targets F₀ + εI in place of F₀. Its dual iterates then satisfy
F(y) ⪰ εI up to the dual residual, which stays at 1e-17 relative once the
dual has taken one full step. The certifier proves λ_min(F(y)) > 0 directly
and applies no correction. The price is ε·tr X* in the objective. ε must
exceed the certifier's proof slack: 8e-13 at LDOS 0.5λ, 3.5e-12 (dense) and
6e-11 (file) at 1λ, 3.4e-9 at 2λ. The slack grows with the size of y, so ε
must grow with L.

Every iterate after the first full dual step is a valid bound. A run stopped
early still yields a certificate: at 1λ, iteration 42 already certifies 3.92.

## Prior art

- **Princeton, arXiv 2504.10469 (Chao, Amaolo, Molesky, Rodriguez).** They
  never solve the pixel-level SDP at large L. App. A.1 writes the dual in
  closed form, D(φ) = zᴴZ(φ)⁻¹z, finite only when Z(φ) ⪰ 0. App. A.2 uses
  field variables p′ = G₀p, which makes Z sparse (0.2% dense at 4λ). App. B
  says first-order methods are very slow at low loss and second-order methods
  are impractical at large N. Their remedy is generalized constraint descent
  (GCD): at most about ten generalized constraints, each a complex
  combination of pixel multipliers, with Newton steps on that small space.
  Fig. 2's "local dual" up to 6λ comes from GCD. It is an upper bound on the
  pixel-level relaxation. They report no validity check. Their package
  dolphindes (github.com/physical-design-bounds/dolphindes) uses CHOLMOD with
  a cached symbolic analysis, BFGS or alternating Newton–gradient steps, and
  a line search that must keep the Cholesky successful.
- **Chao et al., arXiv 2209.08668.** The LDOS limits paper runs in-house BFGS
  on a few subregion constraints. Its SI shows that Asym(G) has a null space
  of longitudinal and evanescent waves, the conditioning mechanism above.
- **Gertler et al., arXiv 2303.17691.** Chordal sparsity in field variables
  gives near-linear scaling up to 100λ for quasi-1D geometries. It does not
  cover 2D square design regions.
- **Kuang and Miller, arXiv 2008.13325.** An interior-point SDP with
  maximally violated constraints. They say SDP cost prohibited structures
  much larger than a wavelength.
- **Angeris and Diamandis, arXiv 2204.05243.** SCS on the dual SDP at about
  20 × 20 pixels.
- **Generic SDP.** The rank-structured Schur complement is the DSDP idea
  (Benson, Ye, Zhang, SIAM J. Optim. 10, 2000; HDSDP, arXiv 2207.13862,
  Sec. 3.2). The diagonal-constraint special case is Helmberg, Rendl,
  Vanderbei and Wolkowicz. We found no photonics paper that uses it. The
  spectral bundle method (Helmberg and Rendl, SIAM J. Optim. 10, 2000) needs
  a constant-trace primal, which these problems lack.

## Raising the inner cap will not fix LDOS 1λ

solver-ldos reran the failed 1λ, Im χ 1e-2 configuration (ρ₀ 10, adaptive cap
to 4,000) with `--trace-inner 50`
(runs/20261102T181500Z-c8a.8xlarge-l1route-innertrace-L1-imchi2-solver-rs).
Outers 4–23 all hit the 4,000 cap. In every one of them, the inner gradient
stops falling after about 1,000 steps. The median grad_rel per 1,000-step
block stays between 1.6 and 57 for steps 1,000–4,000, with no downward trend.
The inner tolerance is below 0.1. So more steps buy nothing: the inner
problem is too ill-conditioned for L-BFGS (confidence 0.85). Falsifier: a
16,000-step inner solve at one of these outers that reaches grad_rel 0.1.

The same check could not reach the capped regime at 1560 px on a CPU pod
(outer 11 in 18 minutes, inner solves still converging). The IPM result
above points at the formulation there: without a valid trace bound the
relaxation has no strictly feasible dual.

## Cost against fixing the inner solve

The inner-solve options for solver-rs price out worse than the IPM at every
size we have measured.

- **solver-rs now.** After the hot-row fix, one inner step costs 18.4 ms on an
  L40S at n = 3201. The 1560 px run spent 4,000 steps per outer iteration
  (74 s) for 30 outer iterations and did not converge. A raised cap buys more
  of the same steps against a condition number of order |χ|²/Im χ.
- **Newton-CG or trust-region inner.** Each CG step costs about one inner
  step. Without a preconditioner that captures the null space, CG needs on
  the order of √κ steps per Newton step, which is again thousands of steps
  per inner solve. No such preconditioner is known for this problem.
- **The IPM, measured.** One iteration is about a dozen dense n³ products.
  At n ≈ 3200 that is about 1e12 flops: about 2 s on 16 CPU threads, and well
  under a second on any GPU with fast fp64. A full solve takes 70–150
  iterations: 3 minutes and $0.17 at LDOS 1λ on a CPU pod.

| Size | n | Seconds per iteration | Hardware | Iterations | Total |
|---|---:|---:|---|---:|---|
| LDOS 1λ (complex) | 1,601 | 2.2 | 16 threads | 85 | 3 min (measured) |
| G1 1560 px (real, with trace constraint) | 3,121 | 2.9 | 30 threads | 90 | 4.3 min (measured) |
| LDOS 2λ (complex) | 6,401 | 24 | 46 threads | 70 | 28 min (measured) |
| LDOS 3λ | 14,401 | about 270 (11× 2λ) | 46 threads | about 80 | about 6 h, about $21 |
| LDOS 7λ | 78,401 | | | | not feasible dense |

- **3λ:** about 6 h on a c8a.16xlarge. The solver is all GEMM, Cholesky,
  triangular solves and one eigenvalue call per step, so a CuPy port is
  mechanical. Dense matrices are 3.3 GB each at 3λ and fit one H100 or A100,
  where a run should take well under an hour.
- **7λ:** dense n × n matrices are 98 GB each and the Schur matrix is
  197 GB, so the dense primal-dual method stops. The route there is a
  dual-only interior-point method (DSDP-style dual scaling) in Princeton's
  sparse field form. The dual slack S is then a sparse FDFD-stencil matrix
  with a cheap sparse Cholesky. The Schur matrix needs the design block of
  S⁻¹, which costs N sparse solves, and a dense Cholesky of size 2N = 156,800
  (1.3e15 flops per iteration). Aggregating pixels into 2 × 2 clusters cuts
  that by 64× and gives a slightly looser bound that is still valid. The
  multipliers are the same per-pixel γ as in the dense form, so the existing
  dense-ldos certifier checks the result on a 768 GB pod.

## Falsifiers and confidence

- **The LDOS 1λ bound is a valid upper bound (0.99).** Two certifier modes on
  two separately built inputs agree to 1e-15. A binary design sits below it
  (3.4864 < 3.8101). Falsifier: any binary design above 3.8101 at this
  geometry and grid.
- **3.8101 is the relaxation value, not just a bound (0.95).** The IPM primal
  has relative infeasibility 9e-10 and meets the dual within 1.5e-10 before
  the ε correction. Falsifier: a certified dual below 3.8100 from another
  solver.
- **The IPM reaches 3λ in hours of CPU (0.7).** It rests on the measured
  per-iteration costs and on iteration counts staying under 150. Falsifier:
  a 3λ run that needs more than 200 iterations, or a Schur Cholesky that
  needs regularization (`schur_reg` > 0 in the trace) before the gap reaches
  1e-6.
- **The Princeton 1λ gap is a setup difference, not an error in either bound
  (0.6).** Falsifier: a geometry audit against their App. A that finds
  identical settings.
