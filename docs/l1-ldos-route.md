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
| LDOS 2λ, Im χ 1e-4 | **219.87253** | 204.84873 | 100 | 149 s, H100 SXM | |
| LDOS 3λ, Im χ 1e-2 | **20.694913** | 20.586207 | 100 | 20 min, H100 SXM | |
| LDOS 3λ, Im χ 1e-4 | not certified (dual converged at η 699.75 raw; certifier slack 2.4e-9 > ε 3e-10) | | 121 | 19 min, H100 SXM | |
| LDOS 4λ, Im χ 1e-2 | **27.601784** | 27.288633 | 95 | 2.16 h, H200 (`--lowmem`, 83 s per iteration) | |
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
- **Against Princeton.** We certify 4.5733051 at 1λ, Im χ = 1e-4, for the
  exact pixel-level Shor relaxation. The audit (docs/correctness-audit.md,
  commit dbdd8a2) found their setup identical to ours. Their own code,
  dolphindes, gives 4.5955 for it, which sits above our optimum as a valid
  dual must. Their Fig. 2a point, about 4.37, sits below both. The audit's
  explanation (confidence 0.85) is that their GCD accepted a multiplier at
  which the dual matrix was slightly indefinite. Our 0.5λ value matched
  theirs (1.6538 against 1.66 ± 0.03).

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
| LDOS 1λ (complex) | 1,601 | 2.2 | CPU, 16 threads | 85 | 3 min |
| LDOS 1λ (complex) | 1,601 | 0.17 | H100 SXM | 87 | 14 s |
| G1 1560 px (real, with trace constraint) | 3,121 | 2.9 | CPU, 30 threads | 90 | 4.3 min |
| LDOS 2λ (complex) | 6,401 | 24 | CPU, 46 threads | 70 | 28 min |
| LDOS 2λ (complex) | 6,401 | 1.46 | H100 SXM | 73 | 105 s |
| LDOS 3λ (complex) | 14,401 | 11.9 | H100 SXM | 100 | 20 min |

All rows are measured. The H100 holds 64 GB at 3λ.

## GPU port

`ipm/ldos_ipm_gpu.py` runs the same method through CuPy (`--device gpu`) or
NumPy (`--device cpu`). It never stores F₀ or C dense. It finds step lengths
by Lanczos on the implicit operator L⁻¹DL⁻ᴴ, so it forms no n × n temporary
there. `--lowmem` recomputes the Cholesky factors of X and S where they are
needed and keeps the Schur factor in host RAM. `ipm/gpu_pod.sh` drives a
Runpod pod, writes `config.json` with `predicted_s` and `max_iter`, and
certifies each result on the pod's CPU.

**Gate passed.** The H100 duals reproduce the CPU certificates in the
certifier (dense mode, same specs and G files). Every later code revision
was re-gated at 1λ and 2λ the same way.

| Case | CPU certified | H100 certified | H100 time |
|---|---:|---:|---:|
| 1λ, Im χ 1e-2 | 3.8100939958392 | 3.8100939958949 | 14 s |
| 1λ, Im χ 1e-4 | 4.5733051352065 | 4.5733051357483 | 4 s |
| 2λ, Im χ 1e-2 | 12.693390764532 | 12.693390765300 | 105 s |

**4λ, Im χ 1e-2.** G (sha256 b20bd852…f7e, κ 7,345) was built on an H200 pod in
504 s. With `--lowmem` the run held about 140 GB. The dual became feasible at
iteration 71 and converged at 95 (7,768 s, 83 s per iteration). It certifies
**27.601784** R-free (λ_min ≥ 1.35e-8, ε 2e-8, certifier 6.8 min and 21 GB on
the pod CPU). The primal with ε removed is 27.288633, so the relaxation lies
in [27.2886, 27.6018]. Pod cost $15.33 (2.9 h including setup and a stopped
managed-memory attempt).

**3λ, Im χ 1e-2.** `builder/ldos_g.py --L-cells 120` built G on the pod in
194 s (sha256 ae819eac…64f4, spot check 1.4e-14). The κ rule gives 5,084 at
Im χ 1e-2 and 184,682 at 1e-4. The dual certifies **20.694913** R-free
(λ_min ≥ 2.8e-9, ε = 1e-8) after 100 iterations and 20 minutes. The primal
with ε removed is 20.586207, so the relaxation lies in [20.5862, 20.6949].
The width is ε·tr X* with tr X* = 1.19e7.

## Low loss: the stall and its fix

The first 3λ, Im χ 1e-4 run stalled. From iteration 60 both step lengths
stayed near 1e-3 to 5e-3, μ and primal infeasibility rose, and the gap sat
at 0.055. Its last dual iterate was not yet feasible. The certifier needed
the identity correction and returned 36,107, which is useless. The same
stall appeared at 2λ, Im χ 1e-4 (gap 0.04 after 150 iterations), for both
ε = 1e-10 and ε = 1.5e-8, so the shift does not cause it.

The cause is the starting point. At low loss tr X* is about 1e10 at 2λ,
because only material loss penalizes the non-radiating patterns. Starting
from X₀ = 1000·I, the iterates must grow by six orders of magnitude, and they
lose centrality on the way. With X₀ = 1e5·I and S₀ = 1e3·I, 2λ Im χ 1e-4
converges in 100 iterations to gap 3e-6. 3λ Im χ 1e-4 converges the same way
(gap 6.5e-5 at iteration 105, dual feasible, raw η 699.75), then stalls in
the primal at iteration 120. The same start with ε = 3e-9 stalled at gap
0.04, so the fix is not yet robust at 3λ. A cheap rule follows: take
X₀ = (tr X* of a smaller or coarser solve) / n.

**The certifier, not the solver, now limits low-loss bounds.** At n above
2048 the certifier estimates λ_min by block Krylov and proves a bound a
"gap" below its estimate. That gap was 3.4e-9 at 2λ, 7.6e-10 to 8.5e-9 at 3λ,
while its rounding term was 5e-11. ε must exceed the gap, and the shift costs
ε·tr X*. At 2λ Im χ 1e-4, ε = 1.5e-9 costs 15 in η: we certify **219.87253**
while the relaxation lies in [204.849, 219.873]. That still beats
Princeton's published 235 ± 10. At 3λ Im χ 1e-4 the same rule would cost
hundreds. A certifier whose λ_min proof slack is near its rounding term
(1e-11 to 1e-10) would cut these costs by 10–100×. That is the certifier
agent's work. Our converged low-loss duals are saved for it.

## Profile on the H100 (nsys, 3λ, 3 steady iterations)

The first profile (`runs/20261102T194500Z-H100SXM-l1route-L3-imchi2-nsys-profile`)
covered the original port.

| Operation | Share of GPU time | Note |
|---|---:|---|
| ZGEMM (cuBLAS, tensor cores) | 76% | 21 large products per iteration, 0.48 s each, 50 TFLOPS = 75% of the 67 TFLOPS fp64 peak |
| Triangular solves (forming L⁻¹DL⁻ᴴ for step lengths) | 4% plus GEMMs inside | |
| Cholesky (herk/syrk/potrf) | 6% | X, S and the real Schur matrix |
| Elementwise, copies | 6% | |
| Lanczos GEMV | 2% | |

The GPU was busy about 95% of wall time; host gaps were negligible.

The second profile (after moving step lengths to implicit Lanczos) found
`cupyx.scipy.linalg.solve_triangular` copying the n × n factor to Fortran
order on every call: 24% of GPU time in copies. Converting the factor once
fixed it. Per iteration at 3λ went from 11.9 s to 9.4 s, and at 2λ from
1.46 s to 0.97 s. What remains is about 14 ZGEMM-equivalents per iteration.

Fixes still open, with expected gains:

- **herk for W = Si^H Si.** Saves half of one GEMM, about 4%.
- **Keep the X and S factors between predictor and corrector** when memory
  allows (the default without `--lowmem`). `--lowmem` pays four extra
  Cholesky factorizations, about 10%.
- **Schur factor in place.** `cupy.linalg.cholesky` copies its input, so the
  Schur step briefly holds three copies. A direct cuSOLVER potrf in place
  saves two units of memory, not time.
- **A dual-feasible or better-scaled start.** At 3λ Im χ 1e-2, 67 of 100
  iterations were spent before the dual became feasible. A start scaled to
  tr X*, or from t·F_ν (dual feasible from the first iteration), should cut
  20–40% of iterations. Not yet tested at Im χ 1e-2.
- **Warm starts from a smaller L do not help an IPM** beyond setting that
  scale: the central path of one instance is not near another's.

## Waste audit

Run on a Runpod H100 NVL (slot ipm-waste; H100 SXM was out of stock), Im χ
1e-2, ε 1e-8. Every variant's dual certifies to the reference value within
the certifier margin (12.6933908 at 2λ).

**Start point (iteration count).**

| Start | 2λ iterations | 2λ wall | 3λ iterations |
|---|---:|---:|---:|
| X₀ = S₀ = 1000·I (today) | 76 | 146 s | 100 (H100 SXM) |
| SDPT3 infeaspt (ξ = 6,401, η = 80 from ‖b‖, ‖A_k‖, ‖C‖) | 74 | 130 s | |
| Centering floor σ ≥ 0.3 after a step below 0.2 | 69 | 112 s | 97 (26 min on the NVL) |
| Dual-feasible S₀ = c·F_ν − C, c = 2, 100, 1e4 | stalls at 7 | | |
| Dual-feasible and centered, X₀ = s·S₀⁻¹ | stalls at 4 | | |

- No start variant cuts the count by more than 10%. The crawl phase
  (iterations 20–60 at steps 0.03–0.1) is not a scaling artifact. Starts
  near the identity direction F_ν stall at once, because F_ν spans
  eigenvalues from 2.6e-4 to κ ≈ 3,000, so S₀ is badly conditioned.
- A warm start from the solved smaller L (option b) only fixes the scale,
  and the scale already matches: tr X*/n is about 900 at 2λ and 830 at 3λ,
  against today's 1000. Embedding a smaller-L primal into the larger grid
  would not be centered, and IPMs lose more than they gain from off-path
  starts. Not tried.

**G is block Toeplitz to 1e-6.** Over every pair of pixels with the same
displacement, G departs from the value of the most central pair by at most:

| L / λ | max dev / max\|G\| | max dev / \|g(displacement)\| | edge pixels (4 cells) | interior |
|---:|---:|---:|---:|---:|
| 1 | 1.05e-6 | 7.1e-6 | 1.05e-6 | 1.02e-6 |
| 2 | 9.0e-7 | 9.0e-6 | 9.0e-7 | 8.9e-7 |
| 3 | 8.1e-7 | 9.5e-6 | 8.1e-7 | 7.9e-7 |

Edge and interior deviations are the same. The departure comes from PML
reflections over the whole region, not from the region's edges.
(`ipm/toeplitz_check.py`)

**FFT products.** `ipm/fft_bench.py` applies the 2D block-Toeplitz kernel by
batched zero-padded FFTs:

| L / λ | ZGEMM G·X | FFT G·X | Speedup | Relative error |
|---:|---:|---:|---:|---:|
| 2 | 0.075 s | 0.012 s | 6.1× | 2.4e-6 |
| 3 | 0.97 s | 0.083 s | 11.7× | 2.6e-6 |

The four Schur products (K X, K W, (K X) Kᴴ, (K W) Kᴴ) and the two X·dS
products all have K on one side. dS = Herm(D K) + t e_s e_sᵀ, and G is
symmetric by reciprocity. FFT can replace those 6 of the 14 GEMMs, which
cuts about 40% of an iteration. The error (2.6e-6) enters only the Newton
system. A(X), A*(y) and the residuals stay exact. The certifier always
uses the exact G. So the certificate is unaffected and at worst the
Newton steps get slightly less accurate. That has not yet been tested
inside the IPM.

**Housekeeping, measured or estimated per iteration.**

- HERK for W = Si^H Si: half of one GEMM, about 3–4%.
- `--lowmem` recomputes the X and S Cholesky factors twice: four potrf,
  about 1.3 GEMM-equivalents, about 9%. Recompute only when memory forces
  it.
- Host round trips for the Schur factor at 4λ: 21 GB from device to host and
  two host potrs per iteration, about 3–5 s of the 83 s.
- 4λ runs at 83 s per iteration against 53 s predicted from 3λ. The items
  above explain about 10 s. The rest needs a 4λ profile.

**New dense estimates** with the FFT products and the housekeeping fixes,
about 0.55× of today's iteration (3λ: about 5.2 s on one H100), and
iteration counts unchanged:

| L / λ | Hardware | Seconds per iteration | Iterations | Wall | Cost |
|---:|---|---:|---:|---:|---:|
| 5 | 2 × H200 | about 80 | about 125 | about 2.8 h | about $30 |
| 6.5 | 8 × H200 | about 96 | 100–130 | 2.7–3.5 h | $115–150 |
| 7 | 8 × H200 | about 150 | 100–130 | 4.2–5.4 h | $180–230 |

## 7λ design: the dense route

Ian chose dense first for 6.5λ and 7λ. A separate agent builds the sparse
field-form solver; it will check its results against the dense certificates
and specs committed here (`ipm/specs/`, `runs/*-l1route-*`).

**Memory.** One complex n × n matrix holds 16n² bytes; the real Schur matrix
holds 8(2N+1)² ≈ 2 matrix units.

| L / λ | n | One matrix | Schur matrix |
|---:|---:|---:|---:|
| 4 | 25,601 | 10.5 GB | 21 GB |
| 5 | 40,001 | 25.6 GB | 51 GB |
| 6.5 | 67,601 | 73.1 GB | 146 GB |
| 7 | 78,401 | 98.3 GB | 197 GB |

**Matrices held at once.** With `--lowmem` the solver holds K (built from G),
X, S and W throughout, plus the Schur matrix while it is built. The predictor
and corrector each add a direction pair (dX, dS), the corrector term and two
GEMM outputs. The Schur factor goes to host RAM after factorization. The
measured peak at 4λ on the H200 was 140 GB, about 13 units. With tiled At
and Hermitian parts (done) and an in-place Schur potrf (not yet done), the
floor is about 10 units. Doing the work in place means:

- build the Schur matrix block by block from four GEMMs (done);
- factor the Schur matrix in place with cuSOLVER and keep its factor on the
  host or in the slack of the distributed layout;
- form every Hermitian part tile by tile (done);
- never form L⁻¹DL⁻ᴴ (done);
- recompute Cholesky factors of X and S rather than store them (done).

That gives 10–13 units: 1.0–1.3 TB at 7λ, 0.73–0.95 TB at 6.5λ.

**Card.** One H200 (141 GB) or B200 (180 GB) cannot hold even two 7λ
matrices. CUDA managed memory at only 1.2× oversubscription (4λ on the
H200) ran 2.2× slower, so paging is not a route at 7–10×. The dense route
therefore needs one node with eight GPUs and distributed dense algebra
(cuSOLVERMp potrf and cuBLASMp or SLATE GEMM). 8 × H200 (1.13 TB) holds
6.5λ comfortably and 7λ only at the 10-unit floor. 8 × B200 (1.44 TB) holds
7λ with margin, but its fp64 rate is about 60% of the H200's. 8 × H100
(640 GB) holds neither. Choice: **8 × H200 for 6.5λ, and 8 × H200 at the
10-unit floor or 8 × B200 for 7λ.**

**Flops and iterations.** One iteration is about 14 ZGEMM-equivalents plus
three Cholesky factorizations: about 115n³ real flops, 5.5e16 at 7λ.
Measured: 9.4 s per iteration at 3λ on one H100 (about 46 TFLOPS sustained).
Iterations grew 62 (0.5λ), 85 (1λ), 70 (2λ), 100 (3λ), 95 (4λ).
The projections assume 130 iterations (or 80 with a better start) and 70%
parallel efficiency on 8 GPUs.

| L / λ | Hardware | Seconds per iteration | Iterations | Wall time | Cost |
|---:|---|---:|---:|---:|---:|
| 4 | 1 × H200 | 83 (measured, `--lowmem`) | 95 (measured) | 2.2 h (measured) | $15 (measured, with setup) |
| 5 | 2 × H200 | about 140 | about 125 | about 5 h | about $53 |
| 6.5 | 8 × H200 | about 175 | 80–130 | 4–6.3 h | $165–270 |
| 7 | 8 × H200 | about 270 | 80–130 | 6–9.7 h | $250–410 |

The 6.5λ and 7λ runs alone exceed the project's $200 cap, and both need a
distributed rewrite of every step. Before either, the cheaper levers are a
better start (fewer iterations) and the certifier's λ_min slack (smaller ε,
tighter bounds at the same cost).

## Reference certificates for cross-checks

Each row is a certified dual y (SDPA convention, m = 2N + 1) with the
dense-ldos spec it certifies against. G files are gitignored. Rebuild them
with `builder/ldos_g.py --L-cells <40·L>` (deterministic: the 3λ rebuild
on a second machine reproduced sha256 ae819eac…) or use instances/dense.

| Case | Spec | y | Certified η |
|---|---|---|---:|
| 1λ, Im χ 1e-2 | ipm/specs/ldos-L1-imchi2.json | runs/20261102T163626Z-c8a.16xlarge-l1route-L1-imchi2-eps1e-10-ipm/y_last.npy | 3.8100939958 |
| 1λ, Im χ 1e-4 | ipm/specs/ldos-L1-imchi4-k.json | runs/20261102T185636Z-H100SXM-l1route-gate-L1-imchi4-eps2e-11-ipm-gpu/y.npy | 4.5733051357 |
| 2λ, Im χ 1e-2 | ipm/specs/ldos-L2-imchi2-k.json | runs/20261102T163626Z-c8a.16xlarge-l1route-L2-imchi2-eps1e-8-ipm/y.npy | 12.693390765 |
| 2λ, Im χ 1e-4 | ipm/specs/ldos-L2-imchi4-k.json | runs/20261102T201500Z-H100SXM-l1route-L2-imchi4-eps1.5e-9-x1e5-ipm-gpu/y.npy | 219.87253 |
| 3λ, Im χ 1e-2 | ipm/specs/ldos-L3-imchi2-k.json | runs/20261102T190104Z-H100SXM-l1route-L3-imchi2-eps1e-8-ipm-gpu/y.npy | 20.694913 |
| 4λ, Im χ 1e-2 | ipm/specs/ldos-L4-imchi2-k.json | runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu/y.npy | 27.601784 |

## Falsifiers and confidence

- **The LDOS 1λ bound is a valid upper bound (0.99).** Two certifier modes on
  two separately built inputs agree to 1e-15. A binary design sits below it
  (3.4864 < 3.8101). Falsifier: any binary design above 3.8101 at this
  geometry and grid.
- **3.8101 is the relaxation value, not just a bound (0.95).** The IPM primal
  has relative infeasibility 9e-10 and meets the dual within 1.5e-10 before
  the ε correction. Falsifier: a certified dual below 3.8100 from another
  solver.
- **The low-loss stall was the starting scale, not ε or fp64 (0.8).** Both
  ε values stalled at 2λ with X₀ = 1000·I, and X₀ = 1e5·I converged at 2λ and
  3λ with `schur_reg` 0 throughout. Falsifier: a stall at X₀ = tr X*/n.
- **Princeton's published 1λ point is not a valid bound for this setup
  (0.85, the audit's figure).** Falsifier: a setting their paper supports
  under which dolphindes itself returns about 4.37.
