# Spherical-wave global bound for the ball: basis, code, and a rerun of the authors' solver

Written 2026-11-06. It answers four questions about 2008.08168 Fig. 2(b): which basis the authors used, how to implement the global bound in that basis, whether convergence data exist, and what contradicts H1 or H2.
- H1: their spherical-wave basis is truncated, which lowers their bound.
- H2: our staircased surface near the dipole raises our bound.

Labels: **Observed** means I read it in the source or ran it. **Inferred** is my reasoning. Confidences are 0–1.

## Findings, most decision-relevant first

1. **The authors' code is public, and it reproduces the figure on this machine.** The repository is [github.com/PengningChao/emdb-sphere](https://github.com/PengningChao/emdb-sphere): one commit, 2020-12-04, MIT licence, Zenodo DOI. The README says "code used for the publication https://arxiv.org/abs/2008.08168". The published paper cites it as ref. [50]. That reference prints the name "SHELLCLUSTERBOUNDS" but the URL `github.com/PengningChao/emdb-sphere`, which is why the earlier search for `pengning/shellclusterbounds` failed. Observed, 0.95.
   - I ran its x-dipole example with global constraints only: χ = 10 + 0.01i, d = 0.1λ, and the shipped defaults (normtol 1e-4, Unormtol 1e-6, mpmath 60 digits).

   | R/λ | Authors' code, tangential (x) dipole | Figure 2(b) reading | Ours, voxel |
   |---|---:|---:|---:|
   | 0.2 | **4.96** (l_max 16, 33 s) | 4.9 (4.4–5.4) | 5.1 (λ/24) |
   | 0.3 | **63.1** (l_max 21, 50 s) | 62 (57–66) | 85–100 strict, 110–171 centroid |

   - So the figure was computed with this code and a tangential dipole (see finding 4 for the conflicting text). Observed, 0.9.
   - Run logs: `scratchpad/swg/run/r02.log` and `r03.log`. The driver is `scratchpad/swg/run/drive.py`. It calls the repo's own function `get_xdipole_spherical_multiRegion_shellProj_Psca_numpy` with `RPlist = [R]`, which gives the global problem.

2. **H1 is refuted for l.** I tightened the l-truncation tolerance at R = 0.3λ, and the bound moved by 0.3%. Observed, 0.95.

   | normtol | l_max | Bound |
   |---|---:|---:|
   | 1e-4 (shipped) | 21 | 63.13 |
   | 1e-6 | 30 | 63.32 |
   | 1e-8 | 39 | 63.33 |
   | 1e-10 | 48 | 63.33 |

   - The radial basis is converged too. Tightening Unormtol from 1e-6 to 1e-10 and raising the Taylor order from 25 to 40 gives 63.333, against 63.326 (109 s).
   - The dual-optimizer gap (dual minus primal objective) is under 0.5% in every run.
   - So the published global curve at R = 0.3λ is converged to well under the figure-reading error. The gap to our voxel numbers is ours to explain.

3. **The radial basis is exact by construction for the global problem.** It is not a grid.
   - Per (l, m, M/N) block, the radial basis is the Krylov (Lanczos) space of G0 restricted to the ball, seeded by the regular wave RgM_l or RgN_l. Radial functions are Taylor polynomials evaluated in mpmath. Observed in `dualbound/Arnoldi/spherical_Green_Taylor_Arnoldi_speedup.py`, functions `speedup_Green_Taylor_Arnoldi_RgNmn_Uconverge` and `rmnGreen_Taylor_Nmn_vec`.
   - Why this is exact (Inferred, 0.85). Asym G0 is rank one on each block, along the seed. For one source, S_l is parallel to the seed. Z^TT is linear in G0 and G0†. So the optimal T = (Z^TT)^-1 Z^TS S stays inside the Krylov space, and the global dual needs nothing outside it.
   - On the space orthogonal to the Krylov space, Sym G0 has only spectrum in [−1, 0]. Z^TT is therefore positive there whenever the Sym multiplier is ≥ 0. So truncating the basis cannot hide an infeasible direction.
   - Basis growth stops when the norm of the first column of U^-1 changes by less than Unormtol between steps. The relevant code is `if np.abs(prevUnorm-Unorm) > np.abs(Unorm)*Unormtol: veclim += delveclim`.
   - The resulting blocks are small: 5–9 vectors per (l, polarization) at R = 0.3λ.
   - The l loop stops when the l-th source norm falls below normtol times the cumulative norm: `if l>2 and sosqr<sumnorm*normtol: break` in the example file.
   - 2001.11531 (the method paper) explains the polynomial representation in its appendix: a grid representation breaks the √(l/(l+1)) ratio between the A2 and A3 parts near the origin, and "This precludes the use of spatial discretization based representations" (`esaArt.tex` l.2533). That claim is about iterating Arnoldi on a grid. It does not apply to a direct Galerkin matrix (see the formulation section).

4. **Dipole orientation: the published text says radial, but the figure matches a tangential dipole.**
   - The PRR text says "|Q> = G0†|J⊥>, with |J> being the dipolar current, oriented perpendicular to the bounding sphere of the design domain". Its Eq. (8) expands that field in RN_{l,0} only, which is the radial (m = 0) case. Source: [PRR 2, 043398](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.2.043398), p. 5. The arXiv v1 does not contain this sentence. Observed, 0.95.
   - The shipped code implements only an x-polarized dipole at (0, 0, −(R+d)), which is tangential. It expands that dipole in RgM_{l,1,o} and RgN_{l,1,e}. The code's 4.96 and 63.1 match the figure.
   - I ran a radial dipole with the same code: the repo's z-dipole RgN_{l,0} coefficients, with py3nj replaced by sympy (`scratchpad/swg/run/drive_z.py`). Its source norm matches direct quadrature exactly (0.0083775 at R = 0.2λ).

     | R/λ | Radial | Tangential | Figure |
     |---|---:|---:|---:|
     | 0.2 | 5.46 | 4.96 | 4.9 |
     | 0.3 | **175.6** | 63.3 | 62 |

   - **Fig. 2(b) is the tangential dipole.** The published sentence about a perpendicular dipole does not describe this figure. Observed, 0.9.
   - Coincidence to rule out: our centroid-rule λ/24 value (170.9) is within 3% of the radial continuum bound. Confirm that our built problem is tangential. Its incident energy over the voxels should be near 0.0055 (tangential) and not 0.0110 (radial), in the units of the table under the formulation section.

5. **The bound at R = 0.3λ sits in the near-field, loss-limited regime, and that explains why it is fragile there and not at R = 0.2λ.** Observed (multipliers), inferred (mechanism), 0.7.
   - The optimal multipliers from the authors' code, written as (α on Sym U, α on Asym U):
     - R = 0.2λ: (0.233, 0.942).
     - R = 0.3λ: (0.00187, 0.212).
   - At R = 0.3λ the reactive multiplier is about 100× smaller. A non-resonant, high-l near-field mode then has Z^TT ≈ (1 + 0.21)·Im χ/|χ|² + 0.0019·Sym U ≈ 3e-4 to 2e-3. At R = 0.2λ the same mode has Z^TT ≈ 0.02 to 0.26.
   - Each mode contributes about |b|²/Z^TT. So at R = 0.3λ the incident near-field energy close to the dipole is amplified 10–100× more than at R = 0.2λ.
   - Any discretization error in ∫|E_inc|² near the dipole therefore shows up much more strongly at R = 0.3λ. This is consistent with our agreement at R = 0.2λ and our miss at R = 0.3λ.

6. **The voxel excess (1.4–2.7× above 63.3) is grid error near the dipole. Plain staircasing, meaning material outside R, does not explain the rise with refinement.** Inferred, 0.6.
   - I found no paper that studies this. The explanation below is my own reasoning.
   - Our strict-rule bound (85 → 100) and our centroid-rule bound (110 → 171) both rise from λ/20 to λ/24. Both sit above the converged continuum value of 63.3.
   - If excess material outside R near the dipole were the cause, the centroid sequence would fall as h shrinks, because the protrusion shrinks. It rises.
   - If our discrete problem were a Galerkin restriction of the continuum one, every refinement would raise the bound toward 63.3 from below. A restriction can only lower a dual bound, because b†Z⁻¹b shrinks and the feasible set of multipliers grows. Values above 63.3 that keep rising mean the voxel problem is not converging to the continuum problem near the dipole.
   - The sphere's gap is exact. `research/3d/ball.py` places the ball center exactly R + d below the source node. What varies with h is the distance from the dipole to the nearest Yee component DOF.
     - Under the strict rule that distance is d plus a non-monotone offset between 0 and about h.
     - Under the centroid rule some components lie outside R, closer than d.
   - Candidates, in my order of likelihood:
     1. **Nearest-DOF wobble along the axis, amplified by the loss-limited regime (finding 5).** The README's R = 0.2λ strict series (9.26, 4.00, about 5.1 at λ/12, 16, 24) is already non-monotone. With only two grids at R = 0.3λ, "rises with refinement" may be wobble.
     2. **Lattice near field.** The lattice dipole field at 2–2.4 cells differs from the continuum field. The sign of that error is unknown.
     3. **Lattice 𝔾 error at grid scale.** This is the error in the coupling between the components nearest the dipole.
     4. **Objective conjugation.** Check that the objective uses Im ∫ E_inc·P with no conjugate (formulation section). This is unlikely, given the agreement at R = 0.2λ.
   - The gap map below converts our numbers into an effective gap.

7. **Gap map from the authors' code** (R = 0.3λ, tangential, global, normtol 1e-8). Observed. I stopped the batch early, at the coordinator's request to keep CPU work off this desktop, so only two points exist. The runs at d = 0.06, 0.05, 0.04 and at R = 0.4, 0.5 were not run.

   | d/λ | Bound | l_max |
   |---|---:|---:|
   | 0.10 | 63.33 | 39 |
   | 0.08 | 136.5 | 48 |

   - The local slope is d^−3.4, steeper than the d⁻³ near-field law.
   - Inverting it gives the gap at which a continuum ball would produce each of our values. Values above 136 are extrapolated past the measured range.

     | Our value | d_eff/λ | Shortfall at λ/24 (h = 0.042λ) |
     |---|---:|---:|
     | 85 | 0.092 | 0.2 cell |
     | 100 | 0.088 | 0.3 cell |
     | 110 | 0.085 | 0.35 cell |
     | 171 | about 0.075 | about 0.6 cell |

   - So the whole voxel excess equals the near-dipole DOFs acting 0.2–0.6 cells closer to the dipole than the continuum ball's surface. One response is roughly h³|E_inc|² ∝ r⁻⁶ at a few cells, so a shift of a fraction of a cell is enough. Inferred, 0.7.
   - Independent check: the coordinator's own converged spherical-wave solver on the AWS pod gives 4.9612 (R = 0.2λ) and 63.331 (R = 0.3λ). A Codex derivation matches to 5 digits. Both agree with my reruns of the authors' code (4.962 and 63.333).

8. **No published convergence study exists. The only independent statement found is that the global bound grows like d⁻³.**
   - Neither 2008.08168 nor 2001.11531 reports a sweep in l_max or basis size. Observed, 0.9.
   - 2102.10175 (appendix) says only that the Arnoldi representation "is effectively complete when the column norms of U_i^{-1} B_0 converge to within a certain tolerance" (`prePrint.tex` l.1604). Observed, 0.9.
   - The Nat. Rev. Phys. review ([2109.05667](https://arxiv.org/abs/2109.05667), `boundRevMaster.tex` l.1955–1962) states that global-only Purcell bounds scale "∝ 1/Im χ when d ≪ λ". It adds that even shell bounds on larger domains "exhibit ∝ d^{-3} diverging growth—implying that arbitrarily high angular momentum states can be out-coupled". Observed, 0.95.
   - Kuang, Zhang, Miller ([2002.00521](https://arxiv.org/abs/2002.00521) SM) truncate vector-spherical-wave channels with a 1% cutoff and call it an "unwanted underestimation". That is for plane-wave channel bounds (`SupplementaryMaterial.tex` l.558–562). Observed, 0.9.
   - No paper reports a bound against voxel or mesh refinement for a dipole a few cells from the design region. Observed absence, 0.7.

9. **No independent number exists for this instance.** No thesis or later paper recomputes Fig. 2. The review's Fig. 7c re-plots the same data (it cites molesky2020hierarchical). Observed (subagent), 0.8.
   - The cross-check is now the authors' own code, run by us (finding 1).
   - A loose ceiling: Miller's half-space total-LDOS bound, |χ|²/Im χ / (8(kd)³) ≈ 5.0e3 at kd = 0.628 ([2304.07253](https://arxiv.org/abs/2304.07253), Eq. rhobound). Our values pass it. Inferred, 0.7.

## Formulation to implement (global constraints, ball, spherical waves)

Conventions: λ = 1, k = 2π, ε0 = |p| = 1, e^{-iωt}. 𝔾 = k² G_phys acts on polarization t (V/m units) by ∫ dV. Here G_phys = (I + ∇∇/k²) e^{ikr}/(4πr), so E_inc = k² G_phys p̂ = e.

**Problem.** Maximize f(t) = 1 + (6π/k³) [ Im ∫ e·t dV − (Im χ/|χ|²) ∫ |t|² dV ] subject to ⟨e|t⟩ = ⟨t|U|t⟩, with U = (χ⁻¹)* − 𝔾†. That is one complex constraint, so two real ones. Note **e·t has no complex conjugate**: by reciprocity the work done on a real dipole is (ω/2) Im ∫ E_inc·P. In the paper's notation this is Q = G0†J; in the code it is `S2 = S1*` and `ZTS_S = ZTS @ S1 + (1j/2)*np.conj(S1)`.
- P0 = ωk³/(12π), W = (ω/2) Im∫e·t, Abs = (ω/2)(Im χ/|χ|²)∫|t|². Derived by me, 0.85.
- Check against the code: its `nPrad = 1 + 12π·(k/2)·dual_code`, where the code's source is G_phys p̂ = e/k². By linearity this equals my f. It reproduces 63.1.

**Dual** (PRR Eqs. 4–7, 13; code `spatialProjopt_Zops_numpy.Z_TT`, `get_ext_Prad_ZTS_Slist`).
- Z^TT = O + α_s Sym U + α_a Asym U, with O = (Im χ/|χ|²) I.
- Sym U = Re(1/χ) I − Sym 𝔾, and Asym U = (Im χ/|χ|²) I + Asym 𝔾.
- b = [ i e* + (α_s + i α_a) e ] / 2. In the code's real basis, e* means the coefficient conjugate.
- g(α) = b† (Z^TT)⁻¹ b, and the bound is f* = 1 + (6π/k³) min over α with Z^TT ≻ 0 of g(α).
- At R ≥ 0.3λ the minimum can sit near the Z^TT ≽ 0 boundary. The code handles that with a "modified source" continuation (`Optimization/modSource_opt.py`).

**Basis** (PRR Eq. 9; 2001.11531 `GreenExpand`, `regSols`, `outN`).
- Use orthonormal vector spherical harmonics (Kristensson): A1 = r̂ × A2, A2 = r∇Y/√(l(l+1)), A3 = r̂ Y. Write x = kr and X = kR.
- Regular waves: RM = j_l(x) A1 and RN = rn(x) = ((x j_l)'/x) A2 + √(l(l+1)) (j_l/x) A3. The outgoing waves M and N are the same with h_l^(1) in place of j_l.
- Blocks (l, m, M) and (l, m, N) decouple, and their Z^TT spectra do not depend on m.
- A tangential dipole on the axis feeds only m = ±1: one M block and one N block per l in the real basis.
- A radial dipole on the axis feeds only (l, 0, N).

**𝔾 on one block** (k²-normalized, integration measure y² dy, which absorbs k³):
- M (TE): (𝔾f)(x) = i [ h_l(x) ∫₀ˣ j_l f y² dy + j_l(x) ∫ₓ^X h_l f y² dy ].
- N (TM), with F = (b, p) along (A2, A3): (𝔾F)(x) = i [ on(x) ∫₀ˣ rn·F y² dy + rn(x) ∫ₓ^X on·F y² dy ] − (0, p(x)).
  - The last term is the singular part −δ r̂⊗r̂. It acts on the radial (A3) component only (2001.11531 App. A, Eq. after `outN`; code `newrmnPpol ... - rmnvecPpol`).
  - In a spherical-wave expansion the source dyadic is r̂r̂, not I/3 as for a cube. This is Yaghjian's principal-volume dependence: the remaining principal-value part differs to match.
  - So do not mix a voxel self-term with this kernel. Inferred from standard results, 0.8.
- Asym 𝔾 is rank one per block: j_l(x)j_l(y) for M and rn(x)rn(y)ᵀ for N. Sym 𝔾 is the kernel with i·h replaced by −y_l, plus the δ term.

**Radial discretization: two options.**
- **(a) Krylov, as the authors do.** Seed with RgN or RgM, apply 𝔾 exactly with polynomial algebra in extended precision, and stop on the U⁻¹e₁ norm. This is exact for the global problem (finding 3) and costs 15–50 s per R in their Python.
- **(b) Galerkin.** Use piecewise Legendre polynomials on radial panels, with the double integrals split at x = y, because the kernel has a cusp there.
  - Near the origin the semiseparable kernel j_l(x<)h_l(x>) behaves like x<^l/x>^{l+1}. With the y² weight it is integrable.
  - Compute the j_l·h_l products by ratios to avoid overflow at high l.
  - Converge by doubling panels.
  - Confidence 0.6 that double precision is enough for l ≤ 40 at kR ≤ π. Untested.
- Truncate l by the source-norm rule (normtol 1e-6 is ample per finding 2).

**Incident field inside the ball** (from PRR Eq. 9 with x < y₀; equivalent to the code's Wittmann translation, `eqconstraint_xdipole_spherical_domain.py`).
- e(r) = k² G_phys(r, r0) p̂ = i k³ Σ_{l,m} (−1)^m [ RM_{l,m}(kr) (M_{l,−m}(kr0)·p̂) + RN_{l,m}(kr) (N_{l,−m}(kr0)·p̂) ].
- On the axis, at r0 = D ẑ with D = R + d:
  - radial p̂ = ẑ: only N_{l,0}, with |N_{l,0}·ẑ| = √(l(l+1)) |h_l(kD)|/(kD) · √((2l+1)/4π).
  - tangential p̂ = x̂: only m = ±1, with |M_{l,±1}·x̂| = |h_l(kD)| √((2l+1)/16π) and |N_{l,±1}·x̂| = |(x h_l)'/x|_{kD} √((2l+1)/16π).
- Confidence 0.75 in the overall constant and phase. **Verify** in two ways: compare against the direct dipole field at a few interior points, and check the energy.
- Reference energies, ∫_ball |G_phys p̂|² dV (λ = 1, Gauss quadrature, `scratchpad/swg/run/quad.py`):

  | R | tangential | radial |
  |---|---:|---:|
  | 0.2 | 0.0030283 | 0.0083775 |
  | 0.3 | 0.0055487 | 0.0110007 |
  | 0.5 | 0.011030 | 0.014963 |

  - The authors' code gives 0.0030281 for R = 0.2 tangential, a match to 1e-4.
- Near-field scaling: term l falls off roughly as (R/D)^{2l} in energy. That is why l_max ≈ 21 already suffices at R/D = 0.75.

## Proposed next checks (cheapest first)

1. **Compare voxel energy with the ball.** Compute Σ_DOF h³|E_inc|² over our voxel set against the ball value in the table under the formulation section (0.00555 tangential at R = 0.3λ, in G_phys·p̂ units with λ = 1). Do it for both rules at λ/20 and λ/24. This also confirms the orientation, since radial would give 0.0110. The near field drives the R = 0.3λ bound (finding 5). A ratio well above 1 confirms the near-dipole discretization. This takes seconds.
2. **Read the effective gap.** Print the dipole-to-nearest-DOF distance for each grid and rule. Compare it with d_eff read off the gap map (finding 7).
3. **Check one operator matrix element.** Project the voxel 𝔾 onto the sampled RgN_1 and RgM_1 waves and compare with the exact ⟨Rg|𝔾|Rg⟩. The exact value is the first diagonal entry of the authors' Gmat, from `spherical_multiRegion_Green_Arnoldi_*_Uconverge`. This separates operator error from source error.
4. **Run an FDFD bound with the analytic field.** Replace the lattice E_inc with the analytic dipole field sampled at the Yee component positions.
5. **Use the authors' solver as ground truth.** For any further instance, run `scratchpad/swg/run/drive.py R d normtol` (about 1 min per point) before spending pod time. Use `drive_z.py` for a radial dipole.

## Not found

- **Pengning Chao and Prashanth Venkataram PhD theses.** Princeton DataSpace blocked automated access with a bot challenge, and web and OpenAlex searches found neither.
- **Any statement of l_max, radial basis size or tolerances in the papers.** The tolerances exist only as code defaults. The code does not record which values the figure runs used, and the example files have no `__main__`.
- **Code for the radial-dipole multi-region case.** Only zdipole helpers for older single-constraint code exist, in `dipole_sphere.py` and `dipole_field.py`.
- **An independent reproduction of Fig. 2, or a Gustafsson/Capek dielectric-ball Purcell bound.**
- **A published convergence of any photonic bound against voxel size with a near-field source.**
- **Other public code with spherical-domain bounds.** I searched GitHub code for `Green_Taylor_Arnoldi`, `spherical_multiRegion_Green_Arnoldi`, `RgNM_l_coeffs` and `shell_Green_grid_Arnoldi`; only emdb-sphere matched. I also checked the repo lists of `PengningChao`, `alessio-amaolo`, `physical-design-bounds` and `seanmolesky`. dolphindes ([physical-design-bounds/dolphindes](https://github.com/physical-design-bounds/dolphindes)) has 2D Cartesian and polar FDFD only.
- **2510.01128's "dark channels … singular part of the Green function" sentence.** It is commented out in the LaTeX (l.1262), so it is not a published claim.

## Sources and artifacts

- PRR full text: `scratchpad/swg/prr.pdf` and `prr.txt`. Fetched from journals.aps.org; PRR is open access.
- 2001.11531 LaTeX: `scratchpad/swg/a2001/esaArt.tex`.
- Code clone: `scratchpad/swg/repo/emdb-sphere`. Drivers and logs: `scratchpad/swg/run/`. To run them: `nix-shell --impure shell.nix --run "python3 -I drive.py R d normtol [Unormtol] [taylor_order]"`. NumPy 2 needs `np.complex = complex` shims and a `py3nj` stub, and the drivers include both.
- Subagent sweep files: `scratchpad/swg/sub/`.

`scratchpad` = `/tmp/scratch/scratch/aa2f95ff-194f-452b-873c-39e68c1d7ddf/scratchpad`. It is session-scoped, so copy the drivers into the repo if they should persist.
