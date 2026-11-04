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
| LDOS 2λ, Im χ 1e-4 | **205.11629** (bundle `ldos-L2-imchi4-lowloss`, ε 1e-12) | | 92 | 161 s, H100 SXM | |
| LDOS 3λ, Im χ 1e-2 | **20.694913** | 20.586207 | 100 | 20 min, H100 SXM | |
| LDOS 3λ, Im χ 1e-4 | **687.16316** (bundle `ldos-L3-imchi4-lowloss`; the solve stalled at iteration 120, one checker) | | 121 | 19 min, H100 SXM | |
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
  dual must. Their Fig. 2a point, about 4.37, sits below both. No stated
  setting and no public code reproduces it. A change to the 1λ point alone,
  such as a design square one pixel short, fits both published points
  (docs/correctness-audit.md, "Follow-up 2: why the Fig. 2a 1λ point sits at
  4.37", confidence 0.9). Our 0.5λ value matched theirs (1.6538 against
  1.66 ± 0.03).

Certificates (certifier source_sha256 dd2c2508…, unchanged):

- LDOS 1λ, Im χ 1e-2 (y sha256 cae413ee…5c75): dense mode certifies
  3.810093995839194 (λ_min ≥ 9.65e-11). File mode on
  g5b-ldos-L1-imchi2.dat-s certifies 3.8100939958391926 (λ_min ≥ 3.4e-11).
  builder/build_g4.py wrote the file. The dense spec comes from
  instances/dense/ldos-L1 through `builder/ldos_dense_spec.py`. The two inputs agree.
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

## FFT products in the solver (2026-11-03)

**3λ now runs 4.62 s per iteration on one H100 SXM, down from 9.05 s.** Both
numbers come from the same pod. Every gate certifies the same bound as the
old code, to 1e-9 relative, in the same number of iterations or one fewer,
with one exception: 1λ Im χ 1e-2 took one more (87 against 86). The original
H100 gate also took 87 there. Pod cost $3.75 (slot ipm-fft, 0.94 h).

**How.** G = T + U Vᴴ. T is the symmetric block-Toeplitz part of G, applied
by zero-padded 2D FFTs. U Vᴴ is the remainder G − T, which PML reflections
make smooth over the region, so it has low rank. Rank for a tail below
1e-14 ‖G‖_F: 69 at 1λ and 104 at 2λ. The solver finds U Vᴴ at startup against the dense K and checks
kmul and khmul against the GEMM on a random block. The check gives 2e-15
at 1λ and 4e-15 at 2λ, so the products equal the GEMM to roundoff.
`--gop dense` keeps the GEMM path. The iteration was also restructured
around K products:

- U = dS·W is formed from K products: A*(dy)·W = [γ ∘ (K W); 0] + Kᴴ diag(γ̄) W[:N].
  dX = −Herm(X U) + σμW − X and the corrector term Herm(dXa Ua) then cost
  one GEMM each. The old code needed two.
- The dual residual stays at θ·R0, with R0 = A*(y0) − S0 − C (diagonal
  plus the s row and column). θ shrinks by (1 − ad) at each step, and each
  new S is built from y as A*(y) − C − θ·R0. A(Herm(X Rd W)) then comes
  from diagonals of K X W and K W X, with no product.
- W = S⁻¹ comes from one cuSOLVER `potrs` against the identity. The old
  code used a TRSM plus a GEMM.
- The Schur triangular solves use the Fortran-ordered transpose of the
  factor, so `solve_triangular` no longer copies it.

Per iteration, that takes about 14.5 GEMM-equivalents down to about 5,
plus 6 FFT K products.

**Gates.** Run on H100 SXM, old code (`git show 5c12c64:ipm/ldos_ipm_gpu.py`)
against new, on the same G and spec, with each dual certified by
`certify dense-ldos` on the pod CPU. None needed a correction.

| Case | Old: iterations, certified | New: iterations, certified | λ_min lower bound (new) |
|---|---|---|---:|
| 1λ, Im χ 1e-2, ε 1e-10 | 86, 3.8100939961 | 87, 3.8100939962 | 9.7e-11 |
| 1λ, Im χ 1e-4, ε 2e-11 | 62, 4.5733051356 | 61, 4.5733051354 | 1.6e-11 |
| 2λ, Im χ 1e-2, ε 1e-8 | 72, 12.693390767 | 71, 12.693390779 | 1.0e-8 |
| 2λ, Im χ 1e-4, ε 1e-12, X₀ 1e5 | 94, η 205.1162954 (cert lost when the pod ended) | 92, **205.1162948** | 7.9e-13 |

The 2λ low-loss rows use the desktop G (a39a4b88). The published 205.11629
came from a pod-built G (a010951f), so the bounds agree to 1e-9 there and
are not bit-comparable.

**3λ timing** (H100 SXM, Im χ 1e-2, iterations 1–5 from a 1000·I start):

| Code | Seconds per iteration |
|---|---:|
| Old (5c12c64) | 9.05 |
| New, `--gop dense` (restructure only) | 8.0 |
| New, FFT products | **4.62** |
| New, FFT products, `--lowmem` | 5.32 |

Phases of one FFT iteration at 3λ (5.1 s, from the `phase_s` trace field):
W 0.62, Schur build 0.51, Schur Cholesky 0.42, predictor 1.14, step-length
Lanczos 0.68 (4 calls × 33 matvecs), corrector term 0.64, corrector 0.77,
update and Cholesky of X and S 0.29. Three ZGEMMs, `potrs` and three
Cholesky factorizations make up about 2.8 s. Most of the rest is
elementwise work and Lanczos.

The 3λ timing ran on a G that was only partly written, because the builder
on this pod was too slow to finish (the sha did not match ae819eac). The
remainder rank was therefore capped at 128 (`bench_worker.py
--lr-rank-cap`). Time per iteration does not depend on the values of G, but
it does depend on that rank. The uncapped run on the same broken G, with
rank 1596, took 5.27 s. Falsifier for the cap: a real 3λ G whose remainder
needs rank above about 200 for 1e-14. The 1λ-to-2λ trend (69 to 104)
predicts about 130.

**`--lowmem` changed meaning.** It now recomputes the X and S factors and
K·W and keeps the Schur factor on the GPU. `--schur-host` keeps the factor
in host RAM as before. At 2λ the old host path ran 16 s per iteration under
pod CPU contention (certifiers and the G builder), against 1.14 s in an
earlier uncontended run. That run (`*-L2-imchi2-fftlow`) hit its time limit
and is not a result. 4λ memory with the new `--lowmem` has not been measured.
The GPU-resident Schur factor adds 2 matrix units (21 GB) over the old peak
of 140 GB, so the H200 may need `--schur-host`.

**Claims checked on the way** (confidence before the test, then the verdict):

- The remainder G − T is low rank (0.6): confirmed at 1λ and 2λ (69, 104).
- FFT products match the GEMM to ≤ 1e-13 (0.85): confirmed, 2e-15 and
  4e-15. The startup check caught a conjugation bug in Qᴴ Δ on its first
  run (error 8e-7).
- The structured residual θ·R0 tracks the computed Rd to roundoff (0.9):
  **refuted** in the first version, which updated S as S + ad·dS. After θ
  reached 0, roundoff accumulated in S with nothing correcting it, and
  dinf grew to 1e-10 at 2λ. The old code holds 7.7e-16. That raised the 2λ
  dual by 1.5e-8 relative (12.6933909535). Building S from y fixed it: dinf
  9e-18 at 1λ, and every gate matches.
- 3λ at or below 5.2 s per iteration (0.65): confirmed, 4.62 s.

**Projections** (per-iteration time scaled as n³ from the 3λ 4.62 s,
fp64 peak the same on H100 and H200, 70% efficiency on 8 GPUs):

| Case | Hardware | Seconds per iteration | Iterations | Wall | Cost |
|---|---|---:|---:|---:|---:|
| 4λ, Im χ 1e-4 (low loss) | 1 × H200 | 26–30 (old: 83) | 110–130 | 0.8–1.1 h solve, about 1.4 h with G build and certifier | $7–8 (old about $18) |
| 5λ | 2 × H200 | about 71 | about 125 | about 2.5 h | about $26 (old about $53) |
| 6.5λ | 8 × H200 | about 85 | 80–130 | 1.9–3.1 h | $80–130 (old $165–270) |
| 7λ | 8 × H200 | about 133 | 80–130 | 3.0–4.8 h | $125–205 (old $250–410) |

6.5λ and 7λ still need distributed dense algebra. Memory is about 10–11
matrix units, against 10–13 before: Rd and the triangular inverse of the
S factor no longer take a unit each.

**Fast loop.** `ipm/bench_worker.py` loads one instance once, then reruns
a few iterations every time the solver file changes. It writes
`bench.jsonl` lines with per-iteration seconds, phase times and Lanczos
matvec counts: 34 s per cycle at 3λ on a warm pod. Every trace line now
carries `phase_s`, `lanczos` and `rd_err`.

**Next levers, by measured share.** Step-length Lanczos, 0.68 s (13%):
fewer vectors per cycle, or a looser tolerance with the Cholesky backtrack
as the guard. Predictor overhead, about 0.4 s above its one GEMM: A(W) and
the R0 terms in row chunks. Mixed precision for the early iterations, not
yet started. Dropping the dense K, since A and A* could read the Toeplitz
kernel. A 3λ G cached off the pod, so the next timing session skips the
build.

Runs: runs/20261103T004334Z-H100SXM-l1route-fft-*,
runs/20261103T010534Z-H100SXM-l1route-fft-*,
runs/20261103T010302Z-…-L3-timing-v2-*,
runs/20261103T012935Z-…-L3-bench-cap128,
runs/20261103T013300Z-…-L3-bench-cap128-lowmem.

### Round 2: fp64 cleanup and early TF32 (2026-11-03)

**3λ now runs 4.21 s per iteration in fp64 and 2.91 s while the gap is
above 0.99 with TF32 direction GEMMs.** Round 1's code runs 4.63 s on the
same H100 SXM and the same real G (ae819eac). All three numbers come from
that one pod. Every gate certifies with no correction, within 4e-9 of the
old code. Pod cost $3.31 (H100 NVL $2.64 for development, H100 SXM $0.67
for the headline numbers).

| 3λ, H100 SXM | Seconds per iteration |
|---|---:|
| Round 1 (b82eb17) | 4.63 |
| fp64 defaults now | **4.21** |
| `--mp-gap 0.99` (TF32 GEMMs while the gap > 0.99) | **2.91** |
| `--lowmem` (round-2 code, batch-last FFT layout) | 5.29, peak pool 38.7 GB against 50.9 GB |

What changed, each checked by iterate-match against the code before it:

- W = S⁻¹ comes from cuSOLVER `potri` (triangular inverse and product)
  instead of `potrs`. 0.64 → 0.38 s at 3λ. It is slower at 2λ (0.19
  against 0.14 s), and matches `potrs` to 1e-13 over 6 iterations at 1λ.
- The Schur matrix is factored in place with `dpotrf`. The solves use the
  Fortran view of the factor, so nothing copies it. 0.41 → 0.22 s, and
  2 matrix units less memory at the peak. Matches to 1.6e-13.
- The low-rank remainder is applied with one product per K product
  instead of one per 1024-column chunk. Thin GEMMs of rank 104–136 were as
  slow as the FFTs. At 2λ the profile went 0.76 → 0.06 s.
- `--mp-gap g` runs the three direction GEMMs in complex64 on TF32 tensor
  cores while the relative gap is above g. One TF32 CGEMM takes 0.16–0.19 s
  at 3λ against 0.59 s for the ZGEMM, with relative error 3e-4. The solver
  sets `CUPY_TF32=1` itself.

Tried and dropped, each measured: a 12-vector Lanczos basis (restarts,
more matvecs), a looser predictor Lanczos tolerance (no change: one
33-vector cycle converges either way), keeping CuPy's memory pool instead
of freeing it (no change), and a batch-last FFT layout (2× faster padding
at 2λ, but `kmul` 0.148 s against 0.099 s at 3λ). The FFT chunk size does
not matter (512 to 4096 all 0.098 ± 0.003 s).

**Gates** (H100 NVL, full solves, each certified by `certify dense-ldos` on
the pod, no correction):

| Case | fp64 default: iterations, certified | `--mp-gap 0.99`: iterations, certified | Old code (round 1 table) |
|---|---|---|---|
| 1λ, Im χ 1e-2, ε 1e-10 | 87, 3.8100939959 | 81, 3.8100939958 | 86, 3.8100939961 |
| 1λ, Im χ 1e-4, ε 2e-11 | 61, 4.5733051363 | 60, 4.5733051361 | 62, 4.5733051356 |
| 2λ, Im χ 1e-2, ε 1e-8 | 72, 12.6933907665 | 70, 12.6933907667 | 72, 12.6933907671 |
| 2λ, Im χ 1e-4, ε 1e-12 | 97, 205.1162950 | 90 (stop: lost definiteness), 205.1162955 | 94, 205.1162954 |

`--mp-gap 0.5` at 2λ Im χ 1e-2: 73 iterations, 12.6933907650. TF32 for the
whole solve (gap thresholds 1e-2 and 1e-3, where the gap never falls below
the threshold) stalls at iteration 67, with pinf stuck near 3. The 3e-4
product error then sets a floor on primal feasibility. TF32 is only safe
while the iterates are far from optimal. At low loss the gap drops below
0.99 within about 9 iterations, so `--mp-gap` buys little there. The 2λ
low-loss default takes 97 iterations against 94. That is 3% more. It
reaches gap 5e-6 by iteration 86 in both codes, then the primal crawls (pinf
0.01–0.04), and the iteration where the dual-stall test fires varies by a
few.

**A bug the full solves caught and iterate-match did not.** The Schur
solve reused the name `low` for its triangle flag, which overwrote the
mixed-precision switch. Every run then did its direction GEMMs in complex64,
and every 2λ solve stalled at iteration 67. The 6-iteration iterate-match
at 1λ ran before that code existed, so it could not catch it. Full 2λ solves
take about a minute on the warm worker. Run one after every change to the
iteration, not only the iterate-match.

**Projections** (n³ scaling from the 3λ SXM numbers; H200 has the same
fp64 rate; 70% efficiency on 8 GPUs; the share of iterations above gap
0.99 was 60% at 2λ Im χ 1e-2, 40% at 1λ and 10% at 2λ low loss):

| Case | Hardware | Seconds per iteration | Iterations | Cost (round 1 → now) |
|---|---|---:|---:|---:|
| 4λ, Im χ 1e-4 (low loss) | 1 × H200, `--lowmem` (3λ peak 38.7 GB scales to 122 GB) | about 28 | 110–130 | $7–8 → about $7 |
| 5λ, Im χ 1e-2 | 2 × H200 | about 50 (64 fp64, 45 TF32) | about 125 | $26 → about $19 |
| 7λ, Im χ 1e-2 | 8 × H200 | about 99 (121 fp64, 84 TF32) | 80–130 | $125–205 → $93–150 |

Low-loss runs gain little from this round, because `--lowmem` costs about
18% and TF32 applies to few iterations. Im χ 1e-2 runs gain about 25%.

**Lessons** for the next speed work on this solver:

- Time each phase before optimizing. The phase timers moved the target
  twice: Lanczos after round 1, the thin low-rank GEMMs in round 2. Neither
  showed in the flop count.
- Measure layout choices at the size that matters. Batch-last won at 2λ
  and lost at 3λ.
- Keep a quantity exact by rebuilding it from its source, not by
  accumulating updates (S from y in round 1).
- Library calls copy silently (`solve_triangular`, `cholesky`). Check the
  layout each one wants.
- Use a warm worker on a cached G, iterate-match for exact changes, and a
  full 2λ solve for anything that touches the trajectory. One edit-to-number
  cycle took 5–60 s this round.

**Next.** The three direction GEMMs are still 39% of an fp64 iteration
(1.77 s). Lanczos step lengths are 15% (0.67 s, 4 × 33 matvecs at about
5 ms, latency-bound). K products and the Schur build are 15%. Ideas, in
order: a custom Lanczos with fewer kernel launches per matvec; fp32 or TF32
FFTs during the TF32 phase; dropping the dense K once A and A* read the
Toeplitz kernel. Also: whether the low-loss late primal crawl can be cut,
which is iterations rather than seconds.

Runs: runs/20261103T042000Z-H100NVL-l1route-fft2-* (bench jobs, full solves
and certificates), runs/20261103T051200Z-H100SXM-l1route-fft3-bench. The 3λ
G is cached at instances/dense/ldos-L3.G.c128 (gitignored, sha ae819eac).

### Round 3: own Lanczos, fp32 FFTs in the TF32 phase, a looser stall stop (2026-11-03)

**3λ now runs 3.90 s per iteration in fp64 and 2.45 s in the TF32 phase.**
Round 2's code runs 4.17 and 2.91 s on the same H100 SXM. All 8 gate solves
certify with no correction. Pod cost $1.23.

| 3λ, H100 SXM, same pod | Round 2 | Round 3 |
|---|---:|---:|
| fp64 | 4.17 | **3.90** |
| `--mp-gap 0.99` | 2.91 | **2.45** (2.62 without the fp32 FFTs) |

- **Own Lanczos.** It calls cuBLAS `ztrsm` directly, with full
  reorthogonalization. It stops when the Ritz residual is below 1e-6 |θ|,
  the same test as `eigsh`, and starts from the last Ritz vector for the
  same factor. Calls take 9–26 matvecs instead of 33, so step lengths cost
  0.67 → 0.42 s. Against `eigsh`, step lengths agree to 3e-11 over 6
  iterations at 1λ and to 9e-9 over 30 at 2λ. Each matvec still costs about
  5.4 ms, almost all of it in the two single-vector triangular solves.
  The `eigsh` path on the GPU was removed after this comparison.
- **fp32 FFTs while `--mp-gap` is active.** The K products of the Schur
  build and both directions run their FFTs in complex64. The low-rank term
  stays fp64. Schur build 0.47 → 0.33 s, `khmul` 0.096 → 0.062 s.
- **`--dstall 1e-8` for low-loss runs.** A replay of the stall test over the
  recorded round-2 traces predicted the stop iterations. At 2λ low loss the
  dual is within 2e-8 of its final value from about iteration 81. From
  there the primal crawls (pinf 0.001–0.08) while the dual moves by 1e-8
  per step. The run confirmed the replay: 83 iterations instead of 97, and
  the certified bound rose by 9e-9 relative (205.1162967 against
  205.1162949). At Im χ 1e-2 it saves only 2–7%.

**Gates** (H100 SXM, full solves, `certify dense-ldos` on the pod, no correction):

| Case | fp64: iterations, certified | `--mp-gap 0.99`: iterations, certified |
|---|---|---|
| 1λ, Im χ 1e-2, ε 1e-10 | 87, 3.8100939961 | 59, 3.8100939959 |
| 1λ, Im χ 1e-4, ε 2e-11 | 61, 4.5733051356 | 60, 4.5733051361 |
| 2λ, Im χ 1e-2, ε 1e-8 | 70, 12.6933907653 | 71, 12.6933907664 |
| 2λ, Im χ 1e-4, ε 1e-12 | 97, 205.1162949 | |
| 2λ, Im χ 1e-4, ε 1e-12, `--dstall 1e-8` | 83, 205.1162967 | |

The 1λ Im χ 1e-2 TF32 run took 59 iterations instead of 87. One case is
not a trend.

**Projections** (same method as round 2, from 3.90 and 2.45 s):

| Case | Hardware | Seconds per iteration | Iterations | Cost (round 2 → round 3) |
|---|---|---:|---:|---:|
| 4λ, Im χ 1e-4 | 1 × H200, `--lowmem`, `--dstall 1e-8` | 20.3 (measured) | 95–110 | about $7 → about $5.5 |
| 5λ, Im χ 1e-2 | 2 × H200 | about 46 | about 125 | about $19 → about $17 |
| 7λ, Im χ 1e-2 | 8 × H200 | about 87 | 80–130 | $93–150 → $82–133 |

From round 1's start (9.05 s fp64) to now, a 3λ iteration is 2.3× faster
in fp64 and 3.7× faster in the TF32 phase.

**4λ measured on one H200** (141 GB; G rebuilt on the pod in 10.5 min, sha
b20bd852, remainder rank 167, product error 1.1e-14; 3 timed iterations
each; device memory sampled every 0.5 s; $1.68):

| 4λ, H200 | Seconds per iteration | Device peak |
|---|---:|---:|
| `--lowmem`, fp64 | **20.3** (the 4λ run measured 83 s) | 134.6 GB |
| `--lowmem`, TF32 phase | **12.5** | 142.8 GB, the card's capacity |
| full memory, fp64 | 17.4 | 142.8 GB, the card's capacity |
| full memory, TF32 phase | out of memory (5.2 GB short) | |

Only `--lowmem` in fp64 leaves margin (9 GB). The TF32 path casts both
GEMM operands to new complex64 arrays, which costs 1.5 matrix units.
Casting in place would bring it under the cap. Per-iteration time grew
4.5× from 3λ to 4λ against the n³ prediction of 5.6×, so the 5λ and 7λ
rows below are conservative. In a `--lowmem` iteration, `steps` takes
3.4 s (17%), because it refactors X and S twice.

**The 4λ low-loss run** with `--lowmem --dstall 1e-8 --x0 1e5 --s0 1e3`
on one H200: 20.3 s × 95–110 iterations is 32–37 min of solve. Add about
10 min for G, 7 min for the certifier and 5 min of setup, which makes about
1 h and about $5.5. The old code would take about 3 h and $17.

**What is left** at 3λ fp64 (3.90 s): the three direction GEMMs, 1.77 s
(45%). Then Lanczos at 0.42 s (11%), bound by triangular-solve latency. The
S side could run Lanczos in the S inner product with W and avoid the
triangular solves (three GEMVs per step). Then W by `potri` (0.38 s), the
Schur build (0.47 s) and the X and S updates (0.28 s). The fp64 GEMM floor
is close. The remaining big levers are the TF32 phase share and iteration
counts.

Runs: runs/20261103T052900Z-H100SXM-l1route-fft4-* (jobs, results, full
solves, certificates), runs/20261103T055700Z-H200-l1route-fft5-L4-bench
(4λ timing and the memory samples).

### GEMM row alignment (2026-11-03)

**The three direction GEMMs were losing 20% to an odd row length.** At
3λ n is 14401, so every n × n matrix has rows of 14401 complex128 entries.
cuBLAS ZGEMM on those strides runs at 60% of fp64 peak on an H100 SXM.
The same product with rows padded to 14464 runs at 72%, with a bitwise
identical result. The matrix dimension is not the cause: n = 14400 runs at
74.5%, n = 14402 at 67%. The output's row length matters most (63% when
only it is odd), the inner dimension less (70%), the outer one not at all.
`perf_table.py` found the lead, by comparing these runs with the mirror
session's full solver at n = 14642 (69–70%).

`mm` now passes columns of B and of the result through two aligned n × 1024
buffers whenever the row length is not a multiple of 64. That is 0.47 GB
extra at 3λ and 0.84 GB at 4λ. A padded copy of A as well would give 0.499
s instead of 0.509 s, for a full matrix unit of memory, so it is left out.
Measured in place: one 3λ GEMM 0.597 → 0.516 s (error 4e-16), so about 0.24
s per 3λ fp64 iteration (3.90 → about 3.66 s). The mirror blocks (n 7382)
go 0.066 → 0.062 s. Iterate-match at 1λ against the previous code is
bit-identical over 6 iterations. Not yet re-timed in a full 3λ iteration.
The TF32 path still casts to unpadded complex64 arrays. `potri`, `potrf`
and the Lanczos `trsm` may lose to the same stride, which is not tested.

Runs: runs/20261103T193000Z-H100SXM-l1route-gemm-align (ipm/bench_gemm_align.py
results, blocked variants, in-place check), pod cost $0.39.

### Round 4: aligned factorizations, TF32 that fits at 4λ (2026-11-03)

**3λ now runs 3.60 s per iteration in fp64 and 2.35 s in the TF32 phase on
an H100 SXM. 4λ on one H200 runs 18.5 s with `--lowmem`, and 12.15 s in
the TF32 phase, which now fits with 9 GB of margin.** All 7 gate solves
certify with no correction. The fp64 ones are bit-identical to round 3.
Pod cost $2.97.

Kernel stride check at 3λ on the H100 SXM (`ipm/bench_lapack_align.py`,
contiguous ld = n against rows padded to a multiple of 64):

| Kernel | ld = n | Padded |
|---|---:|---:|
| `zpotri` (W) | 0.368 s | 0.324 s |
| `dpotrf`, Schur matrix (m 28801) | 0.226 s | 0.203 s |
| `zpotrf`, X and S factors | 0.106 s | 0.099 s |
| one-column `ztrsm` (Lanczos) | 1.83 ms | 1.82 ms |
| TF32 CGEMM: CuPy `@` / `gemmEx` / `gemmEx` padded | 0.154 / 0.171 / 0.152 s | |

Changes:

- `potri` works on a row-padded copy of the factor, which the old code
  copied anyway, and the Schur matrix is built in a row-padded buffer.
  The in-place `dpotrf` reads its leading dimension from the strides, and
  the Schur solves call `dtrsm` on that buffer. The X/S `zpotrf` (7 ms)
  and the Lanczos `trsm`, which latency bounds and stride does not affect,
  stay as they were.
- `mm_tf32` casts A once into a row-padded complex64 buffer and passes
  columns of B and of the result through 1024-wide buffers, with
  `cublasGemmEx` and explicit TF32 compute. That is half a matrix of extra
  memory instead of 1.5. `--mp-gap` no longer depends on `CUPY_TF32`.

| 3λ, H100 SXM, same pod | Before (6a653d0) | Now |
|---|---:|---:|
| fp64 | 3.68 | **3.60** (W 0.379 → 0.344, Schur Cholesky 0.223 → 0.201) |
| `--mp-gap 0.99` | 2.44 | **2.35** (pool peak 54.3 → 51.0 GB) |
| `--lowmem`, fp64 | | 4.31 (pool peak 38.7 GB) |

Round 3 measured 3.90 s fp64, so most of today's 3λ gain is the aligned
direction GEMMs: `perf_table.py` now shows 71% of fp64 peak, up from 60%.

| 4λ, H200 | Seconds per iteration (round 3 → now) | Device peak (round 3 → now) |
|---|---:|---:|
| `--lowmem`, fp64 | 20.3 → **18.5** | 134.6 → 134.6 GB |
| `--lowmem`, TF32 phase | 12.5 → **12.15** | 142.8 (the cap) → **134.5 GB** |
| full memory, fp64 | 17.4 → 15.6 | 142.9 GB (the cap) |
| full memory, TF32 phase | out of memory → 9.3 | 142.9 GB (the cap) |

**Gates** (H100 SXM, full solves, `certify dense-ldos`, no correction):
1λ Im χ 1e-2 87 iterations 3.8100939961 (TF32 88, 3.8100939961); 1λ Im χ 1e-4
61, 4.5733051356 (TF32 60, 4.5733051355); 2λ Im χ 1e-2 70, 12.6933907653
(TF32 74, 12.6933907648); 2λ low loss with `--dstall 1e-8` 83, 205.1162967.
The TF32 iteration counts move by a few with each change to the TF32
product. Round 3's 59 at 1λ was one of those swings, not a trend.
Iterate-match against 6a653d0 is bit-identical at 1λ (6 iterations) and 2λ
(20).

**The 4λ low-loss run** now projects to 18.5 s × 95–110 iterations, which
is 29–34 min of solve. With G, setup and the certifier that comes to about
50 min and $4.5 on one H200 (`--lowmem --dstall 1e-8 --x0 1e5 --s0 1e3`).
`--mp-gap 0.99` adds little at low loss.

Runs: runs/20261103T193500Z-H100SXM-l1route-align4 (kernel check),
runs/20261103T201400Z-H100SXM-l1route-r4-* (3λ timing, gates, certificates),
runs/20261103T200700Z-H200-l1route-r4-L4-bench (4λ timing, memory samples).

## Step rule: SDPT3's centering exponent and step fraction (2026-11-04)

All three emitter solvers (`ipm/ldos_ipm.py`, `ipm/ldos_ipm_gpu.py` in both
solve paths, `completion/cipm.py`) now take the Mehrotra centering σ and the
step fraction from SDPT3, as `ipm/sdpa_ipm.py` and `ipm/block_ipm.py` already
did for the mode converter (docs/modeconv-frontier.md, "The λ/60 crawl and
its fix"):

- σ = (μ_aff/μ)^e. The exponent e is 1 after a short predictor step
  (min(ap, ad) < 1/√3), else max(1, 3 min(ap, ad)²). It is capped at 3 once
  μ ≤ 1e-6. The old rule fixed e = 3.
- The step fraction is 0.9 + 0.09 min(ap, ad) of the previous iteration. The
  old rule fixed it at 0.95.

`centering` and `step_fraction` live in `ipm/ldos_ipm.py`. The other solvers
import them from there. The fixed rule and `--tau` are deleted.

**Iterations, old rule against new** (X₀ = S₀ = 1000·I, ε as listed, stop at
gap and dinf < 1e-9 and pinf < 1e-8; every dual certified by `certify
dense-ldos` or `sparse-ldos` with no correction):

| Case | Solver | Old (e = 3, 0.95) | Exponent only | New (SDPT3) | Certified, old → new |
|---|---|---:|---:|---:|---|
| 0.5λ, Im χ 1e-2, ε 1e-10 | CPU reference | 62 | 65 | **39** | 1.6465721696 → 1.6465721696 |
| 0.5λ, Im χ 1e-2, ε 1e-10 | `ldos_ipm_gpu.py --device cpu` | 64 | | **39** | 1.6465721696 → 1.6465721696 |
| 0.5λ, Im χ 1e-2, ε 1e-10 | completion | 58 | | **40** | 1.6465721696 → 1.6465721696 |
| 0.5λ, Im χ 1e-4, ε 2e-11 | CPU reference | 75 | 57 | **38** | 1.6530913535 → 1.6530913536 |
| 0.5λ, Im χ 1e-4, ε 2e-11 | `ldos_ipm_gpu.py --device cpu` | 75 | | **38** | 1.6530913535 → 1.6530913536 |
| 1λ, Im χ 1e-2, ε 1e-10 | CPU reference | 91 | 71 | **52** | 3.8100939958 → 3.8100939958 |
| 1λ, Im χ 1e-2, ε 1e-10 | `ldos_ipm_gpu.py --device cpu` | 87 (H100, round 4 gate) | | **58** | 3.8100939961 → 3.8100939959 |
| 1λ, Im χ 1e-2, ε 1e-10 | completion | 63 | | **49** | 3.8100939959 → 3.8100939958 |
| 1λ, Im χ 1e-4, ε 2e-11 | CPU reference | 68 | 96 | 71 | 4.5733051352 → 4.5733051352 |
| 1λ, Im χ 1e-4, `--dstall 1e-8` point | CPU reference | 59 | 64 | **51** | |
| 2λ, Im χ 1e-4, ε 1e-12, X₀ 1e5, S₀ 1e3, `--dstall 1e-8` | `ldos_ipm_gpu.py` | 83 (H100, round 3 gate) | | **79** (`--device cpu`) | 205.1162967 → 205.1162945 |

Counts near the stop test shift by a few with the BLAS thread count: the
tight 0.5λ solve takes 39 iterations on 3 threads and 43 on 8 in
`check.sh`. At 0.5λ and 1λ certified values move by at most 6e-11 relative,
far inside the 1e-8 falsifier. At 2λ low loss the new 205.1162945 is 1.1e-8 below the
old `--dstall 1e-8` run's 205.1162967, which is just past it. That move is
downward, to a tighter valid bound. It agrees within 5e-10 with the old
rule's longest run, 205.1162946 after 110 iterations
(runs/20261102T230016Z-H100SXM-l1route-L2-imchi4-eps1e-12-x1e5-ipm-gpu).
Round 3 measured the same 9e-9 cost of the early dual stop.

The 0.5λ low-loss spec is new: `ipm/specs/ldos-L0p5-imchi4-k.json`, with
κ = 3251.14 from `builder/ldos_g.py`'s rule. Its tight bound 1.6530913536
sits below the solver-rs bundle's 1.6530915137
(`bundles/ldos-L0p5-imchi4-lowloss`), as the tight optimum should.

- **Only the pair wins everywhere.** The exponent rule with the fixed 0.95
  cuts 0.5λ low loss (75 → 57) and 1λ Im χ 1e-2 (91 → 71), but takes 96
  iterations at 1λ low loss against 68. With the adaptive step fraction as
  well, every case reaches gap 1e-6 sooner. The exponent-only variant is not
  kept.
- **At 1λ low loss the new rule reaches the optimum sooner and then waits
  on the stop test.** It reaches gap 1e-6 at iteration 48 against 55 and the
  dual-stall point at 51 against 59. From iteration 55 its gap sits at
  1–2e-9 and pinf at 6e-9 to 1e-8, on the boundary of tol = 1e-9 and
  ptol = 1e-8, for 15 iterations. The old rule crosses both later and in one
  pass. Low-loss runs use `--dstall 1e-8` (round 3), which stops on the dual
  and counts 51 against 59.
- **At 2λ low loss the new rule shortens the approach, and the primal
  crawl stays.** Against the old rule's H100 trace, the new rule makes the
  dual feasible at iteration 49 against 58, pinf < 0.1 at 52 against 60,
  and gap 1e-4 at 73 against 77. Below gap 1e-4 both rules crawl the same
  way: pinf climbs from 1e-3 to 0.3 while the dual stops moving, and
  `--dstall 1e-8` ends the run at 79 against 83. The new run ends at
  pinf 0.0097 and gap 1.7e-3 and certifies 205.1162945 (λ_min ≥ 6.9e-13).
  The step rule does not fix the crawl. Its 3λ and 4λ low-loss counts on a
  GPU are not measured.

The 21-cell mirror iterate-match (`ipm/mirror_match.py`) now ignores
differences below 1e-11 in the normalized residuals and 1e-12 in σ. Under the
new rule both residuals reach the rounding floor within its 21 iterations
(pinf 3e-12, dinf 1e-14). The full and mirror solves then differ by
rounding, which a relative test reads as a 55% difference. Every other field
agrees to 3e-11.

Runs: runs/20261104T030000Z-desktop-steprule-L0p5-* (0.5λ, desktop),
runs/20261104T031642Z-c8a.16xlarge-steprule-L1-* (1λ, CPU reference, three
rules), runs/20261104T033000Z-c8a.16xlarge-steprule-L2-imchi4-gpucpu-sdpt3-dstall
(2λ low loss), runs/20261104T044500Z-c8a.16xlarge-steprule-L1-imchi2-{gpucpu,cipm}-sdpt3
(1λ, the two production solvers). The old 2λ trace is
runs/20261103T004334Z-H100SXM-l1route-fft-L2-imchi4-old.

## Low-loss primal crawl: the Schur solve runs out of digits (2026-11-04)

At 2λ, Im χ 1e-4, the dual converges while pinf climbs from 1e-3 to 0.3
below gap 1e-4, and `--dstall 1e-8` ends the run with the primal
infeasible ("Step rule"). In exact arithmetic pinf cannot rise: the next
residual is (1 − ap) times the current one plus ap times the Newton defect
A(dX) − Rp. A rising pinf therefore means the defect is not zero, which
leaves three candidates. All tests ran on CPU, desktop and one c8a.16xlarge
pod, for $4.97.

| Claim | Confidence before | Falsifier | Verdict |
|---|---:|---|---|
| The crawl is Newton-solve error: the computed dy leaves a defect, and pinf follows it | 0.6 | defect far below pinf while pinf climbs | **confirmed** at 1λ and 2λ |
| pinf sits at the fp64 floor for evaluating A(X) with a huge X | 0.3 | refined defect below 1e-10 | **refuted**: refined defects reach 4e-12 (1λ) and 3e-11 (2λ) |
| Iterative refinement of dy removes the crawl | 0.5 | refined defect stays near the raw defect | **refuted below gap 2e-4** |

- **The repro needs size, not only low loss.** At 0.5λ the dual and primal
  converge in 41 iterations for every Im χ from 1e-4 to 1e-7, and tr X* stays
  at 5,797. tr X* is 1.2e6 at 1λ and about 1e10 at 2λ. The smallest case
  that shows the defect is 1λ.
- **At 1λ the defect tracks the Schur solve's residual.** Without
  refinement, the full-step defect grows from 1e-10 at gap 1e-1 to 1e-6 at
  gap 1e-6. The relative residual of the Schur solve grows from 1e-12 to
  1e-7 over the same span. pinf follows the defect: at iteration 48 a defect
  of 8.5e-7 and ap = 0.88 give the next pinf of 7.5e-7. Two refinement
  steps (dy += M⁻¹(defect)) bring the defect to 3–5e-12. pinf then stays at
  4e-12 for the whole run, and Im χ 1e-6 converges in 62 iterations against
  71, with the same η to ten digits.
- **At 2λ refinement works until gap 2e-4, then stops contracting.** From
  iteration 51 to 72 it holds pinf at 1e-8. Over the same iterations the
  defect holds the unrefined run's pinf at 1e-3 to 0.1, so its climb below
  gap 1e-4 is the end of a crawl that began at iteration 51. From iteration 72 the
  second refinement step barely improves on the first: 1.8e-2 against
  1.8e-2 at iteration 75, 1.8e-1 against 2.0e-1 at 77. Refinement contracts
  only while the computed Schur solve has relative error below 1. Past gap
  2e-4 the fp64 Cholesky factor of M carries no correct digits for the
  directions that matter.
- **The count and the bound do not change.** The refined run stops on
  `--dstall 1e-8` at 79 iterations, as before. It certifies 205.1162943
  (λ_min ≥ 7.9e-13) against 205.1162945. Its gap at the stop is 6.4e-6
  against 1.7e-3. Refinement costs 15.4 s of a 55.7 s iteration at 2λ on
  the pod (two GEMMs and two K products), so `--refine` was not added to
  the dense solver. The patch is in the run folder.
- **What the crawl costs.** It costs no certified bound: y alone carries the
  bound. It costs the primal, so the relaxation value stays bracketed only
  by the ε shift, and the late iterations, which run until the dual stops
  moving.
- **Open, not tested.** Why M loses rank that fast near this optimum. The
  likely cause is weak strict complementarity: at 2λ, S(y*) has eigenvalue
  gaps of 1e-10 to 1e-9 of λ_max above its zeros (HANDOFF prior-art note), so X and S
  have no clean split. A test is to log cond(M) per iteration at 1λ low
  loss, and the smallest eigenvalues of X and S, and check whether cond(M)
  grows like 1/μ² (degenerate) or 1/μ. A fix would need a Schur solve with
  more digits near the end (extended-precision refinement of the factor, or
  a factorization of a better-scaled system). A cheaper path is to accept
  the dual at the stall, which the solver already does.

Runs: runs/20261104T1200Z-desktop-crawl-L0p5 (0.5λ, four loss values, and
the specs used at 1λ), runs/20261104T1710Z-c8a.16xlarge-crawl-L1-* (1λ, three
loss values, with and without refinement; `ldos_diag.py` is the
instrumented CPU reference),
runs/20261104T1725Z-c8a.16xlarge-crawl-L2-imchi4-gpucpu-refine2-dstall (2λ;
`refine.patch` is the solver change). The completion IPM shows the same
signature in its own `defect` and `defect_refined` fields at 4λ low loss
(runs/20261103T2245Z-A10G-completion-ll161m, iterations 56–70).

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

## Solver options

`ipm/ldos_ipm_gpu.py` keeps the flags that select a real mode or set a
parameter: `--device`, `--mirror` (two-block solve on mirror-invariant
instances), `--lowmem` and `--schur-host` (memory modes), `--mp-gap` (the
TF32 phase), `--gop` (FFT or dense K products; dense works for any G),
`--lr-tol`, `--fft-chunk`, `--eps`, `--tol`, `--ptol`, `--dstall`,
`--max-iter`, `--x0`, `--s0`, `--time-limit` and `--keep-from`.

Removed on 2026-11-03, each after the comparison above recorded the outcome.
Default solves give a bit-identical y before and after (0.5λ on the CPU), and
the 21-cell mirror iterate-match still agrees to 1e-11.

- `--start sdpt3` and `--start dualfeas` (with `--dualfeas-mult`): the waste
  audit found 74 against 76 iterations for SDPT3's start, and the dual-feasible
  starts stall at iteration 4–7.
- `--sigma-floor`: 69 against 76 iterations at 2λ and 97 against 100 at 3λ,
  under the 10% bar, and never made the default.
- `--managed`: CUDA managed memory ran 2.2× slower at 1.2× oversubscription.
- `--winv potrs`: `potri` became the default in round 2 (0.64 → 0.38 s at 3λ).
- `--lanczos eigsh` on the GPU: the own Lanczos became the default in round 3.
  The CPU path still uses scipy's `eigsh`.
- `--schur-copy`: the in-place Schur factorization became the default in
  round 2.
- The fixed centering exponent 3 and step fraction 0.95, with `--tau` in
  `ipm/ldos_ipm.py` and `completion/cipm.py`: SDPT3's rule replaced them
  ("Step rule").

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
