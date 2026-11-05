# Low loss, large size and 3D in photonic bound computations: a source-verified review

> **Corrected 2026-11-05 by `docs/lit-review/2026-11-05-3d-bounds.md`, section 2.** Q3 here has
> errors. 2008.08168's authors are Molesky, Chao and Rodriguez. 1912.06699 has no cube and no
> dielectric Purcell bound. Gertler's constraints are the full per-point block, not per-component.
> "No per-voxel 3D bound", "no layered Green function in a bound" and "nothing certified" are false
> as stated: Lee 2608.08492 has all three at 9 voxels.

2026-11-04. Each source below was opened. Most were read from the arXiv e-print LaTeX and grepped;
local copies live under `scratchpad/papers/`, `scratchpad/papers3d/` and `scratchpad/papers2526/`.
Two subagents (Sonnet) swept the 3D and 2025–2026 literature. I re-opened their load-bearing
sources: 2610.42003, 2504.14083, 2512.17713, 2605.24738 and 2109.05667.

Labels used throughout:
- **Proven**: a theorem or derivation in the source, or exact algebra.
- **Observed**: a number or behaviour a paper or our runs report.
- **Inferred**: my reasoning, not stated in any source.

Each claim carries a confidence (0–1) that it is correct as stated.

## Summary

1. **Nobody has solved the low-loss problem.** Princeton states it, works around it with GCD, and
   stops at a 1% relative tolerance. Their open-source code exposes no conditioning control beyond
   Cholesky feasibility tests and a penalty near the PSD boundary.
2. **The complex-frequency (bandwidth-averaged) LDOS is a published, exact drop-in.** It keeps
   our QCQP and the per-pixel constraint pattern. Only ω changes, to ω̃ = ω₀(1 + i/2Q). That adds
   a strictly positive term to the anti-Hermitian part of the constraint operator. For χ = 5, the
   effective loss is roughly Im χ + 3/Q.
3. **No published 3D bound uses per-voxel constraints.** Every 3D bound uses global constraints,
   spherical shells, or symmetry. The largest 3D bound (2510.01128, about 64 λ³) has two global
   constraints.
4. **Nothing published certifies a photonic bound rigorously.** No 2025–2026 paper beats 57,600
   unknowns with local constraints at low loss.

## Q1. Low-loss numerics

### 1a. Princeton: Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints"

arXiv [2504.10469](https://arxiv.org/abs/2504.10469) (Opt. Express 34, 2026). Read from the LaTeX.

- **Proven/stated.** App. B gives the only statement about low loss: "in practice for low loss χ
  the dual problem may be ill-conditioned. This leads to the computational challenge that first
  order methods converge very slowly, but second order methods are impractical due to large N."
  GCD exists to keep at most about 10 constraints, so Newton stays affordable. [the_appendix.tex
  l.109] Confidence 0.95.
- **Proven/stated.** Two more conditioning devices appear.
  - New constraint directions are chosen to "avoid the semi-definite boundary".
  - New directions are Gram–Schmidt orthonormalized "to avoid ill-conditioning of the dual
    problem due to nearly linearly dependent constraints".
  - Contraction to one dimension, V' = span(Σ γ_k v_k), leaves the bound unchanged. This makes the
    bound sequence non-increasing. [l.184–197] Confidence 0.95.
- **Observed.** Nothing in the paper reports a tolerance, a convergence trace, a duality gap or a
  rounding analysis for the Fig. 2a bounds. It says only "up to 10 changing generalized constraints
  until the dual bound converged". [l.212] Confidence 0.9.
- **Observed.** The paper's own topology optimization uses Lorentzian Q-ramping, Q = {10, 10³, ∞},
  to fight the same ill-conditioning in the design problem. That is the complex-frequency trick
  applied to designs. [main.tex Fig. 2 caption, l.232] Confidence 0.95.

### 1b. dolphindes (github.com/physical-design-bounds/dolphindes)

Commit 74b744f, dated 2026-11-04; source read directly.

- **Observed.** The default GCD stop rule is a relative improvement below `gcd_tol = 1e-2` over a
  5-iteration window, with at most 50 GCD iterations. The inner solve also uses `opttol = 1e-2`.
  The Princeton notebooks keep `gcd_tol = 1e-2`. [dolphindes/cvxopt/gcd.py l.380–392, 615–626,
  689–694] Confidence 0.9.
  - **Inferred:** published GCD values are likely converged to about 1% of GCD's own limit, at
    best. Confidence 0.6. They are not converged to the pixel-level dual.
- **Observed.** Dual feasibility is a CHOLMOD Cholesky attempt (`is_dual_feasible`).
  - The inner optimizer backtracks until that test passes.
  - Each step adds a "min A eig" constraint to steer away from the PSD boundary.
  - `find_feasible_lags` is marked "TODO: revamp".
  - No rounding or certification exists. [qcqp.py l.249–279; gcd.py l.631–633, 717–727]
    Confidence 0.9.
- **Observed.** `omega` is typed complex: "can be complex to allow for finite bandwidth effects".
  A background susceptibility (`chi_background`) enters the sparse Maxwell operator M. TE is a
  placeholder, so the public code is 2D scalar TM only. [maxwell_fdfd.py l.30–31;
  photonics.py l.245–258, 419–425] Confidence 0.9.
- **Observed.** The example notebooks use χ = 4 + 1e-4i. The verlan notebook notes "this
  particular run takes about an hour". Confidence 0.9.
- **Observed, newest use.** Amaolo, Molesky, Rodriguez, Shaker, Johnson, Chao, "Gearbox
  cavities", arXiv [2610.42003](https://arxiv.org/abs/2610.42003) (Oct 2026).
  - They solve the dual "via an interior point method augmented with generalized constraint
    descent". The curves come from wedge-symmetric polar FDFD.
  - Materials are lossless χ = 2 and χ = 5 + 1e-6i.
  - Quote: "Limit curves terminate where the solver could not find an initial dual-feasible point,
    a numerical failure since such points exist [Amaolo et al. 2026, lossless limits, manuscript in
    preparation]".
  - [main.tex l.106–119; supp.tex l.165, 227–235] Confidence 0.9.
  - **This is the group's current low-loss failure mode, in their own words.**

### 1c. Molesky, Chao, Venkataram, Rodriguez: T-operator bounds

- **Global T-operator bounds.** Molesky, Chao, Jin, Rodriguez, arXiv
  [2001.11531](https://arxiv.org/abs/2001.11531) (PRResearch 2, 033172, 2020). Spherical domain,
  two global constraints.
  - **Proven** for that setting: "so long as real power is conserved, bounds on cross section
    enhancement exhibit sublogarithmic growth with vanishing material loss, Im χ → 0". The proof
    rests on Bessel-function decay of the high-ℓ singular values of Asym G. Confidence 0.85.
- **T-operator bounds on absorption and thermal radiation.** Molesky, Jin, Venkataram, Rodriguez,
  arXiv [1907.04418](https://arxiv.org/abs/1907.04418) (PRL 2019).
  - **Proven:** bounds "diverge sub-logarithmically (rather than linearly) with material quality
    [ζ = |χ|²/Im χ] for objects of finite extent".
  - The saturation condition is ln(ζ/2) ≥ (2ℓ+1) ln(ℓ/eπR). Confidence 0.85.
  - This covers absorption and extinction, which are incoherent sums over channels. It does not
    cover single-emitter LDOS.
- **Hierarchical mean-field bounds.** Molesky, Venkataram, Jin, Rodriguez, arXiv
  [2008.08168](https://arxiv.org/abs/2008.08168) (PRResearch 2, 043398, 2020). 3D sphere, Purcell
  enhancement, up to 8 concentric shell constraints.
  - **Observed:** "a roughly inverse scaling between radiative enhancement and material loss
    Im[χ]". Below R/λ ≈ 0.3 strong duality holds and "the dependence of the cluster bounds on
    Im[χ] is greatly suppressed".
  - When the 1/Im χ dependence appears for Im χ ≲ 1e-2, the optimal polarization "implies large
    local constraint violations". That is a duality gap the coarse shell constraints cannot close.
  - The paper states no solver. Confidence 0.85.
- **Review.** Chao, Strekha, Kuate Defo, Molesky, Rodriguez, "Physical limits on electromagnetic
  response", arXiv [2109.05667](https://arxiv.org/abs/2109.05667) (published as Nat. Rev. Phys.
  2022; venue not re-verified).
  - Quote: "Besides ill-conditioning resulting from the imposition of large numbers of local
    constraints, numerical instabilities also occur in systems with low loss (e.g., semi-transparent
    media). To address this, it may be possible to formulate alternate constraints better suited to
    handle low-loss/lossless design problems".
  - It points to Trivedi et al. and notes that those constraints "appear to provide non-trivial
    limits only for small design regions and low dielectric contrasts".
  - It also says "the onset of ill-conditioning with finer local constraints suggests ... a
    characteristic length scale beyond which more detailed structuring becomes unnecessary".
  - [boundRevMaster.tex l.2036–2066] Confidence 0.95.

### 1d. Kuang and Miller

- **Local conservation laws.** Kuang, Miller, arXiv [2008.13325](https://arxiv.org/abs/2008.13325)
  (PRL 125, 263607, 2020).
  - **Observed:** an SDP by interior point, with iteratively added maximally violated local
    constraints.
  - The SM reports a "numerical instability in the global-constraint-only approach": "Higher orders
    of the cylindrical waves yield widely separated numerical scales".
  - Quote: "the computational cost of semidefinite relaxations prohibited our exploration of
    structures far larger than wavelength scale."
  - Confidence 0.9.
- **Kuang thesis**, arXiv [2308.08698](https://arxiv.org/abs/2308.08698).
  - "Computational ... bounds ... apply to most scattering scenarios, including the case of lossless
    dielectrics where the analytical bounds diverge."
  - Local constraints "can regularize the analytical bound for lossless dielectrics (where [it]
    diverges because Im ξ = 0)".
  - Cost: "O(n^3.5) flops", and an IPM is "unable to scale to photonic devices with N beyond 10³".
  - Confidence 0.9.
  - **Proven:** local constraints keep lossless bounds finite at a real frequency in small domains.
    **Observed:** this has been demonstrated only at wavelength scale.

### 1e. Angeris, Vučković, Boyd

arXiv [1811.12936](https://arxiv.org/abs/1811.12936) (ACS Photonics 2019) and
[2011.08002](https://arxiv.org/abs/2011.08002) (Opt. Express 2021).

- **Observed.** The 1811.12936 formulation uses real fields and a real design variable
  ("z ∈ ℝⁿ ... θ ∈ ℝⁿ"). The objective is a tracking objective, ½‖W(z − ẑ)‖².
- Grep found no discussion of material loss or conditioning in either paper.
- **Inferred:** a target-matching objective stays bounded when the material is lossless. The
  low-loss blow-up is specific to enhancement objectives such as LDOS and extinction. So the
  Stanford line never met this problem. Confidence 0.75.
- **Related.** Trivedi, Angeris, Su, Boyd, Fan, Vučković, arXiv
  [2003.00374](https://arxiv.org/abs/2003.00374) (Phys. Rev. Applied 14, 014025, 2020).
  - Direct duality for absorptionless devices gives trivial bounds.
  - They add a field-norm constraint derived from Maxwell's equations. That constraint holds only
    for small or low-contrast devices.
  - Confidence 0.85, from the abstract only.

### 1f. Does anyone predict how bounds scale with loss and size?

- **Proven (material bound).** Miller, Polimeridis, Reid, Hsu, DeLacy, Joannopoulos, Soljačić,
  Johnson, arXiv [1503.03781](https://arxiv.org/abs/1503.03781) (Opt. Express 24, 3329, 2016).
  The figure of merit is |χ|²/Im χ, and the LDOS bound is proportional to it. Confidence 0.85
  (abstract plus citing papers).
- **Proven (global constraint, closed form).** Chao, Kuate Defo, Molesky, Rodriguez, arXiv
  [2209.08668](https://arxiv.org/abs/2209.08668), eq. (Born):
  - ⟨ρ⟩_max = (|ω̃|/2)⟨E_vac|[Im(e^{iθ}/χ*) + Asym(e^{−iθ}G)]⁻¹|E_vac⟩.
  - Its zeroth order, (|ω̃|/2) Im(e^{iθ}/χ*)⁻¹‖E_vac‖², is the material bound. The paper says this
    bound becomes loose "for large |χ| or large design domains ... where Asym G dominates".
  - Confidence 0.9.
- **Observed scaling laws in 2209.08668.**
  - Lossless χ = 4 at fixed Q_src: finite-size pixel-converged bounds "grow exponentially before
    saturating with increasing domain size L". At fixed L they "grow linearly before saturating
    with increasing Q_src".
  - Half-space, lossy: ∝ Q_src at small Q_src, crossing to ∝ Q_src^{1/4} "as Q_src → Q_abs". The
    paper reads this as quartic band-edge degeneracies.
  - Confidence 0.9.
- **No source gives a formula for tr X\* or for the multipliers at low loss.** Confidence 0.8.
- **Inferred model, with our own numbers as the test.** Two regimes.
  - **Regime A, radiation-limited (L below a crossover L\*).** No mode in the box can reach
    Q_abs ≈ (1 + Re χ)/Im χ. η and tr X\* are then nearly independent of loss.
    - Observed: at 0.5λ, tr X\* = 5,797 for every Im χ from 1e-4 to 1e-7 (l1-ldos-route.md
      l.906).
    - Observed: η is 1.6466 at Im χ 1e-2 and 1.6531 at Im χ 1e-4.
  - **Regime B, absorption-limited (L > L\*).** η ≈ c(L)·|χ|²/Im χ with c(L) ∝ ‖E_vac‖²_D.
    - In 2D TM, |E_vac|² ∝ 1/r, so ‖E_vac‖²_D ∝ L. This matches Princeton's "~L" guide line.
    - The Born-order dual polarization is P ≈ (|χ|²/Im χ)·E_vac, so tr X\* ≈ ‖P‖² ∝ L/Im χ².
  - **Checks against recorded numbers.**
    - At Im χ 1e-2, η is linear in L from 2λ on: slope about 7 per λ from 2λ to 4λ, and about 5.3
      per λ from 7λ to 10λ. tr X\* is 5.9e6, 1.19e7 and 1.71e7 at 2, 3 and 4λ, so ∝ L.
    - At Im χ 1e-4, Princeton's slope from 4λ to 6λ is about 420 per λ. The slope ratio is about
      80, against 100 for pure 1/Im χ.
    - tr X\* at 2λ grows about 1.7e3 to 1.5e4 times from 1e-2 to 1e-4. The docs record both
      6.6e5 and 5.9e6 for 2λ at 1e-2. Pure 1/Im χ² predicts 1e4.
    - The crossover is at about 1.5λ for 1e-2 and about 2.5–3λ for 1e-4. L\* grows slowly with
      1/Im χ, because radiative Q grows exponentially with L (2209.08668).
  - **Predictions.** At Im χ 1e-4: tr X\* ≈ 4e10 at 6λ and 7e10 at 10λ. η ≈ 2,100 at 6λ and about
    3,800 at 10λ. At Im χ 1e-6, the crossover should move to about 4λ.
  - Confidence 0.55 in the model; 0.5 in the numeric predictions.
  - **Falsifier:** a certified 4λ, Im χ 1e-4 run with tr X\* outside 2.5e10–4.5e10, or η outside
    1,100–1,500.
  - **Consequence:** at 6λ and 1e-4, a 1e-3 relative certificate needs ε·tr X\* ≲ 2. That means
    ε ≲ 5e-11 and solver accuracy near 1e-13 relative, which sits at the fp64 edge.

## Q2. Bandwidth-limited bounds and complex frequency

### 2a. Shim, Chung, Miller et al. (PRX 2019)

Shim, Chung, Hsu, ... Miller, "Fundamental limits to near-field optical response, over any
bandwidth", arXiv [1805.02140](https://arxiv.org/abs/1805.02140) (PRX 9, 011043, 2019).

- **Proven.** With a Lorentzian window H of half-width Δω, the averaged LDOS is
  ⟨ρ⟩ = Im s(ω₀ + iΔω) + 2H(0)α_L, where α_L is an electrostatic constant. This is a contour
  integral with one pole in the upper half-plane. [eq. lorsum] Confidence 0.95.
- **Stated, with citation.** "The decaying source is mathematically equivalent to a scattering
  problem in which the frequency is real-valued but material loss is increased in both the
  scatterer and the background." The reference is Hashemi et al., PRA 86, 013804 (2012), arXiv
  [1203.2190](https://arxiv.org/abs/1203.2190). Confidence 0.9 for Shim; 0.75 for Hashemi (search
  summary only).
- **Proven.** Passivity extends to the upper half-plane as Im[ωχ(ω)] > 0. Their absorption and
  extinction functionals satisfy φ_A < φ_E there. This gives a convex constraint at ω̃.
- **Proven.** The material figure of merit is f(ω̃) = (|ωχ|² + |ωχ|Δω)/(|ω| Im(ωε)). In the small
  bandwidth limit it is:
  - |χ|²/Im χ for lossy materials;
  - (ω₀/Δω)·χ²/(χ+1) for lossless materials.
  - Quote: "bandwidth naturally adds a form of 'loss' to the system, yielding finite bounds that
    vary smoothly with bandwidth."
  - Confidence 0.95.
- **Derived from that formula.** Im(ω̃ε) = ω₀ Im χ + Δω(1 + Re χ). So the effective loss is
  Im χ_eff ≈ Im χ + (1 + Re χ)Δω/ω₀ = Im χ + (1 + Re χ)/(2Q_src).
  - For χ = 5 that is Im χ + 3/Q_src.
  - Princeton's Im χ = 1e-4 then matches Q_src ≈ 3e4. Our 1e-2 matches Q_src ≈ 300.
  - Confidence 0.8. This holds at the level of the global-constraint bound, not operator by
    operator.

### 2b. Chao, Kuate Defo, Molesky, Rodriguez (bandwidth-aware LDOS)

"Maximum electromagnetic local density of states via material structuring", arXiv
[2209.08668](https://arxiv.org/abs/2209.08668) (Nanophotonics 2023; venue not re-verified). This is
the closest precedent to what we would build.

- **Proven/stated.** ⟨ρ⟩ = ρ(ω̃ = ω₀ + iω₀/2Q_src) + an electrostatic term, which they drop for
  Q_src ≫ 1.
- **Proven/stated.** The constraints hold at complex frequency in exactly our form:
  - Re,Im{⟨E_vac|I_{V_k}|P⟩ − ⟨P|U I_{V_k}|P⟩} = 0, with U = χ*⁻¹ − G*(ω̃).
  - The objective is linear: ρ_sca = −½ Im{ω̃⟨E_vac\*|P⟩}.
  - The constraints follow from "a complex frequency generalization of the time-harmonic Poynting's
    theorem".
  - Confidence 0.95.
- **Observed.**
  - **Implementation:** 2D FDFD, TM and in-plane TE, sub-regions "down to the computational pixel
    level". In-house BFGS on the dual (SI l.47).
  - **Material:** lossless χ = 4 with Q_src ∈ {10², 10⁴, 10⁶}, external and enclosed dipoles. The
    external-dipole case is our geometry.
  - **Constraint count:** many sub-wavelength sub-regions are needed "for the bounds to exhibit
    saturation as Q_src → ∞". "A single, global energy-conservation constraint appears sufficient
    to produce tight bounds when either device sizes or source bandwidths become sufficiently
    large."
  - Confidence 0.9.
- **Proven (SI).** Asym G at complex frequency has transverse eigenvalues
  ρ_t(k) = A_i k²/((k² − A_r)² + A_i²) ≥ 0, with A = k̃². This is strictly positive for every
  k > 0. It decays as A_i/k² for large k.
  - The longitudinal part cancels, which matters in 3D and TE.
  - For lossless χ, Asym(pU) can be made positive definite only for 0 < p_i ≤ A_i/A_r ≈ 1/Q_src.
    The resulting floor is about p_i/χ_r.
  - [Supp_Info.tex l.279–320] Confidence 0.85.

### 2c. Kuang and Miller

- **Proven/stated.** "The local conservation laws can also be applied at complex frequencies, as
  the inclusion of the conjugate frequency ω* leads to operators that are positive semidefinite
  over the whole upper half of the complex-frequency plane, by passivity."
- **Observed.** They compute bandwidth-averaged extinction for a lossless Lorentz–Drude material
  with global plus local constraints. Global constraints alone diverge at large bandwidth. With
  local constraints "we can identify bounds over any bandwidth".
- [2008.13325 main text] Confidence 0.9.

### 2d. Liang and Johnson (origin of the trick for design)

"Formulation for scalable optimization of microcavities via the frequency-averaged local density
of states", Opt. Express 21, 30812 (2013), DOI
[10.1364/OE.21.030812](https://doi.org/10.1364/OE.21.030812). It introduces the frequency-averaged
LDOS as one complex-frequency solve for topology optimization. Confidence 0.8; I read the
bibliographic record only, and the PDF is on MIT DSpace.

### 2e. How it maps onto our formulation (inferred from 2a–2c, confidence 0.8)

- **Operators.**
  - Replace ω by ω̃ = ω₀(1 + i/2Q) in the FDFD operator: M(ω̃) = ∇×∇× − ω̃²(1 + χ_bg).
  - G(ω̃) = ω̃² M⁻¹ stays complex symmetric. In field coordinates, G_DD⁻¹ stays sparse
    (2504.10469 App. A.2 is unchanged).
  - E_vac becomes E_vac(ω̃), which decays as e^{−Δω r/c}.
  - The objective picks up the factor ω̃: −½ Im{ω̃ E_vac(ω̃)ᵀ P}.
  - Normalize by ρ_vac(ω₀) and drop the divergent vacuum Lorentzian term, as 2209.08668 does.
- **Constraints.** The per-pixel constraint P_j\*(χ⁻¹P_j − (GP)_j − E_vac,j) = 0 encodes the
  binary choice. It comes from Lippmann–Schwinger at ω̃ and is exact at any ω̃.
  - **Result:** the problem stays a QCQP with the same pixel-local constraint pattern, and the
    Shor relaxation keeps the same block structure.
  - Shim and Kuang weight the passivity constraint by ω̃. With complex per-pixel multipliers, that
    is a phase rotation already inside the multiplier span. Confidence 0.85.
- **Conditioning.**
  - At real ω and low loss, the anti-Hermitian part has a floor near Im χ/|χ|² ≈ 4e-6 at 1e-4.
    Asym G0 is only positive semidefinite (radiation).
  - At ω̃, both Asym G(ω̃) (transverse, as shown above) and Im(ω̃/χ) gain strictly positive,
    full-rank terms of order 1/Q.
  - **Expected effect:** tr X\* scales like 1/Im χ_eff². With Q_src = 1,000, Im χ_eff ≈ 3e-3 at
    χ = 5 + 1e-4i. tr X\* would then sit about 10× above the 1e-2 runs, which certify at 10λ in
    fp64.
  - Confidence 0.6. **Falsifier:** at 2λ with Q_src = 1,000, a tr X\* above 1e9.
- **Physical meaning.**
  - It bounds what a real emitter of linewidth ω₀/Q_src can extract.
  - It stays finite for lossless χ.
  - It matches how designs are actually optimized (Q-ramping in 2504.10469, the 1% resonance
    tolerance in 2610.42003).
  - **Caveats:**
    - It bounds a different objective, so it cannot be compared with Princeton's Fig. 2a.
    - A constant χ at ω̃ is a non-dispersive idealization. Passivity Im(ω̃χ) > 0 still holds for
      real χ > 0.
    - In 3D and TE the longitudinal block of Asym G gets no lift; only the χ term lifts it.
  - Confidence 0.8.

### 2f. Other low-loss reformulations in the literature

- **Field-norm constraint** (Trivedi 2003.00374). Small or low-contrast devices only.
  Confidence 0.85.
- **P-operator relation.** Virally et al., arXiv [2510.01128](https://arxiv.org/abs/2510.01128):
  "For media with extremely low loss, it is plausible that [the P-operator relation] will improve
  numerical stability". This is stated as a conjecture. Confidence 0.8, from the subagent's quote.
- **Lossless zero-bandwidth limits.** Amaolo, Chao, Molesky, Rodriguez, 2026, "manuscript in
  preparation", cited in 2610.42003. The text is not available. Confidence 0.9 that it exists as a
  citation.

## Q3. 3D bounds

- **Observed: no per-voxel 3D vector bound exists in the literature found.**
  - 2109.05667 states: "current demonstrations of the framework are restricted to 2D ... or highly
    symmetric domains in 3D".
  - 2504.10469 says regions "≳ λ³ in 3D" demand "further improvements to computational
    efficiency".
  - Molesky et al., "Inferring structure via duality", arXiv
    [2504.14083](https://arxiv.org/abs/2504.14083):
    - Earlier 3D limits "exceeding one thousand cubic wavelengths" came "through the imposition of
      spherical symmetries, and restrictions on the number of addressable constraints".
    - Chordal Cholesky memory "[is] imposing for wavelength-scale three-dimensional systems, and
      checking positive-definiteness unequivocally remains the critical bottleneck".
    - [verlan.tex l.578–582]
  - Confidence 0.8; the search was not exhaustive.
- **Largest 3D computations found.**
  - **Virally, Chao, Amaolo, Rodriguez, Molesky, 2510.01128.**
    - Up to 64 λ³ mediators, FFT matrix-free G, randomized SVD (k = 57) on one 80 GB H100.
    - Two global constraints, χ = 13.6 + 0.05i. Not certified.
    - The text's voxel counts are internally inconsistent (32,768 per λ³ against a rank of
      3,145,728).
    - Confidence 0.8.
  - **Molesky et al., 2008.08168.** 3D ball, R/λ ≤ 1, 8 shell constraints, spherical-wave basis.
    Confidence 0.85.
  - **Gustafsson, Schab, Jelinek, Capek, arXiv [1912.06699](https://arxiv.org/abs/1912.06699)**
    (NJP 2020) **and Jelinek et al., arXiv [2103.17210](https://arxiv.org/abs/2103.17210).**
    - 3D method of moments with global constraints.
    - Spheres, spheroids, cubes and a gold-dimer Purcell bound.
    - Low-loss dielectric ε = 11 + 1e-5i appears in extinction bounds.
    - Confidence 0.85.
- **Vector constraint sets.**
  - **Per region, traced over components:**
    - 2209.08668 uses ⟨a|b⟩ = ∫ a\*·b, one complex constraint per region, for TE as well.
    - 2008.08168 uses the same. Confidence 0.9.
  - **Full 3×3 per point:**
    - Molesky et al., arXiv [2102.10175](https://arxiv.org/abs/2102.10175): the projector "may be
      any operator of the form ... M_x ... [a] 3×3 matrix ... at the point x".
    - Kuang's SM uses a 6×6 weighting over E and H. Confidence 0.85.
  - **Per component (one-hot per degree of freedom):** Gertler, Kuang, Christie, Miller, arXiv
    [2303.17691](https://arxiv.org/abs/2303.17691). Confidence 0.8.
  - **Proven (exact algebra).** The voxel outer-product constraint P_v(χ⁻¹P_v − E_v)† = 0 is 9
    complex (18 real) constraints. It holds exactly when P_v = 0 or χ⁻¹P_v = E_v, which is the
    shared binary material choice.
    - The diagonal-only (per-component) set allows each component its own choice, an "anisotropic"
      relaxation.
    - The traced scalar set is weaker still. Confidence 0.9.
  - On a Yee grid the components sit at different points, so "voxel" coupling is a modeling choice
    that must be stated. Inferred, confidence 0.8.
- **Substrates and slabs.**
  - **Observed:** 2209.08668 bounds a semi-infinite design half-space with vacuum G in
    k_∥-space (2D).
  - **Stated, not demonstrated:** arbitrary background G is "straightforward" (Kuang thesis), and
    "G° can be taken to be any background Green function" (2510.01128 footnote).
  - **Observed:** dolphindes already folds `chi_background` into M, so a 2D substrate is a
    one-argument change there.
  - No published bound computes with a layered or substrate Green function in the constraints.
  - Confidence 0.8.
- **What a reviewer would need for the first certified per-voxel 3D bound** (inferred,
  confidence 0.65):
  1. **An instance matched to published 3D numbers.** Use a dipole by a ball or cube with
     R/λ ≤ 1, where the 2008.08168 shell bounds and 1912.06699 global bounds exist. Show the
     per-voxel bound sits at or below both, and at or above an inverse design.
  2. **Exact 3×3 voxel constraints**, or an explicit statement that a looser set was used, with its
     tightening measured.
  3. **A rounding-safe certificate plus a grid-refinement study.** The audit already shows 2.7%
     grid sensitivity in 2D.
  4. **A moderate loss** such as Si-like χ ≈ 12 + 0.1i, or a complex-frequency Q, so the result
     does not hinge on the low-loss conditioning.
  - **Feasibility estimate:**
    - A 1λ cube at λ/20 is 8,000 voxels and 24,000 complex unknowns, about our 2D 4λ size.
    - Its constraint count is 16k (traced), 48k (diagonal) or 144k real (full 3×3). Full 3×3 is
      beyond a dense Schur complement, so it needs the sparse dual-only or clustered route.

## Q4. 2025–2026: beyond 57,600 unknowns at low loss, or certified

- **Observed: no paper found beats 57,600 unknowns with local constraints at low loss.**
  - The arXiv API returned HTTP 429 for much of the subagent search, so this means "not found",
    not "absent". Confidence 0.65.
  - **Closest:** 2610.42003 (Im χ 1e-6 and lossless, IPM plus GCD). Its symmetry-reduced wedges are
    not comparable in size, and its solver fails near the dual-feasibility boundary.
- **Certification: none in photonics.**
  - The only rigorous SDP post-processing found is Naceur, Wang, Magron, Acín, "Certified bounds
    on optimization problems in quantum theory", arXiv
    [2512.17713](https://arxiv.org/abs/2512.17713).
    - Steps: round, project exactly onto the affine set, then shift by a certified λ_min from Arb
      ball arithmetic.
    - Quote: SDP bounds "can - and often do - exceed the global optimum".
    - Tested up to small Gram sizes.
    - Confidence 0.85.
  - The older Jansson, Chaykin, Keil rigorous SDP error bounds are cited in our audit review.
- **Scale statements.**
  - **Miller and Monticone tutorial**, arXiv [2605.24738](https://arxiv.org/abs/2605.24738).
    - "SDP relaxations remain expensive, and the sparsity exploited in Ref. [Gertler2025] is one
      step among many".
    - It poses as open: "What minimal set of quadratic constraints ... leads to the tightest
      bounds?"
    - Confidence 0.85.
  - **Dalklint, Christiansen, Sigmund**, arXiv [2410.20375](https://arxiv.org/abs/2410.20375).
    - MOSEK at 1,849 design variables already costs more than topology optimization.
    - They call for "more efficient algorithms". Confidence 0.85.
  - **Chao, Hammond, Johnson, SERS sum-of-squares bounds**, arXiv
    [2502.09821](https://arxiv.org/abs/2502.09821). Global constraints only, MOSEK, and an SVD
    reduction because N ≳ 10³ is "intractable". Confidence 0.85.
- **Generic large-SDP solvers.** cuLoRADS (2407.15049), HALLaR (2401.12490) and cuHALLaR
  (2505.13719) exist. None has been applied to photonic bounds. Confidence 0.8.

## Q5. Open problems a certified, scalable solver would settle (ranked)

1. **Certified reference values for Princeton's low-loss Purcell benchmark.** Inferred value high;
   confidence 0.7 that it is publishable.
   - **Instance:** χ = 5 + 1e-4i, external dipole at d = 0.2λ, λ/40.
   - **What it settles:**
     - Whether published GCD bounds are converged. The default stop is 1%.
     - Our proved 1λ bracket [4.5730, 4.5733] lies above the 4.33–4.39 read from Fig. 2a.
     - At 4λ, Fig. 5 (GCD 864) and Fig. 2a (about 1,300) disagree.
   - **First step:** 4λ, which tests the tr X\* prediction from Q1f.
   - **Later:** 6λ needs about 1e-13 solver accuracy, so extended precision or a better-conditioned
     formulation.
2. **Pixel-level bandwidth-averaged LDOS bounds at scale.** Confidence 0.7 that they are feasible
   with our solver, 0.6 that they are novel.
   - **Instance:** lossless χ = 5 and χ = 5 + 1e-4i, Q_src from 10² to 10⁴, L up to 10λ or more.
   - **Prior work:** 2209.08668 did this with BFGS at small L and never certified it.
   - **What it settles:** the open scaling questions that 2209.08668 raises.
     - How fast does saturation in L happen at fixed Q?
     - Does the Q_src^{1/4} half-space law, derived from a global constraint, survive pixel-level
       constraints in finite domains?
3. **A loss-scaling map η\*(L, Im χ).** Inferred; confidence 0.6 that it is publishable on its
   own.
   - **Grid:** Im χ from 1e-1 to 1e-6, L from 1λ to 10λ, every point certified.
   - **What it settles:**
     - The crossover L\*(Im χ).
     - Whether the large-L slope is ∝ 1/Im χ, which pixel-level LDOS suggests.
     - How that reconciles with the proven sub-logarithmic laws for absorption.
     - Where strong duality fails. 2008.08168 reports large constraint violations below
       Im χ ≈ 1e-2.
4. **Extending the gearbox-cavity limits.** Confidence 0.5; it competes with the group's
   unpublished lossless-limits paper.
   - In 2610.42003, curves stop where the solver finds no dual-feasible start. A solver that
     starts infeasible and certifies at exit, like our IPM, could extend those C_N curves.
5. **The first certified 3D per-voxel bound**, built to the reviewer list in Q3. Confidence 0.5
   that a 1λ cube is reachable with the full 3×3 set without the dual-only route.
   - A side result: the measured tightening of 3×3 over traced constraints answers the tutorial's
     open question on minimal constraint sets.
6. **A rigorous certificate method for sparse Maxwell QCQPs.** Confidence 0.6 that it is novel.
   - The only nearby paper is the quantum one (2512.17713).
   - It answers 2504.14083's statement that "checking positive-definiteness unequivocally remains
     the critical bottleneck".

## Gaps in this review

- I could not open the published Gertler (Sci. Adv. 2025) version, Amaolo et al. 2026 (lossless),
  or any 2025–2026 Capek/Gustafsson paper. The arXiv API was rate-limited for the 2025–2026 sweep.
- Read from abstracts or records only: Hashemi 2012, Liang–Johnson 2013, Trivedi 2020 and Miller
  2016.
- The figure-level numbers in 2209.08668 (its L range and bound values) were not extracted; they
  live in PDF figures.
