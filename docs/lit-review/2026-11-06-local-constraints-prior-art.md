# Prior art for constraints local in angle: ball, spherical waves, Purcell bound

Written 2026-11-06. Reading only. No computation ran and no one was contacted. It extends `2026-11-06-spherical-wave-global-bound.md` and `2026-11-05-3d-bounds.md`; their findings are not repeated.

Labels:
- **Fetched** means I opened the page with WebFetch. The fetch tool summarizes pages with a small model, so wording marked "fragment" is verbatim and everything else is paraphrase. Raw PDFs did not decode, so I used ar5iv and arXiv HTML.
- **Relayed** means I took it from an earlier note or from a search snippet and did not re-open it.
- **Inferred** is my reasoning. No source states it.

Confidence is 0 to 1 that the claim is correct as stated.

## Findings, most decision-relevant first

1. **No one has published a bound with constraints local in polar angle for a ball, a sphere shell, or any 3D region. Nothing published beats the 8-shell value at R = 0.3λ.** Confidence 0.75.
   - Every 3D result with sub-region constraints uses concentric radial shells: 2008.08168 (8 shells) and 2102.10175 (2 or 10 shells). Relayed from the 3D note, and I re-confirmed the shell wording in 2008.08168 (fetched).
   - I found no thesis, talk abstract or preprint that goes beyond radial shells. The residual risk is unread work: Chao's thesis (not located), the 2026 Morrison et al. paper (paywalled, no arXiv version found), and the "manuscript in preparation" cited as ref. [21] of 2610.42003.
   - The only 3D per-voxel vector SDP bound is Lee 2608.08492 with 9 voxels (relayed).

2. **The Rodriguez group says in print that non-symmetric local constraints should tighten the Purcell bound, especially near the dipole.** This is the only statement in the literature about your next step. Fetched, 0.85 that I have the meaning right.
   - Source: review [2109.05667](https://arxiv.org/abs/2109.05667), Fig. 7c discussion, read via [ar5iv](https://ar5iv.labs.arxiv.org/html/2109.05667). Fragment: "if additional non-symmetric localized constraints were to be imposed". The text says tighter limits "may be anticipated", especially near the dipole.
   - The same paragraph says shell bounds on larger domains grow as d^-3, which "implies that arbitrarily high angular momentum states can be out-coupled with nearly fixed efficiency". Fragment: "arbitrarily high angular momentum states can be out-coupled with nearly fixed efficiency".
   - It gives no number, no method and no estimate of how much tightening to expect.
   - 2008.08168 makes the matching admission about its own clusters: "relatively simple clusters" that "limit the extent to which violation can be localized". Fetched.
   - The review also says finer constraints cause ill-conditioning and that constraints "down to the computational pixel level" are likely not needed. Fetched, 0.7. That is a statement about numerics, not a measurement.

3. **Closest published angle-local constraints are 2D: a polar grid with one constraint per wedge cell.** Fetched, 0.8.
   - Source: Amaolo, Molesky, Rodriguez, Shaker, Johnson, Chao, "Gearbox cavities", [2610.42003](https://arxiv.org/abs/2610.42003) (2026-10-30), read via [arXiv HTML](https://arxiv.org/html/2610.42003).
   - Setting: 2D TM, lossless and zero bandwidth, ring and disc design regions with C_N and C_Nv symmetry. A point source sits at the centre.
   - Constraint type: per-cell on the symmetry-reduced wedge, "one constraint per wedge cell suffices". Each cell is an annular sector. The constraints are complex scalar integrals, not traced shells. The constraint count and grid size are not stated.
   - Solver: interior point plus generalized constraint descent in dolphindes 0.2.1.
   - Numbers: C∞v rings give ρ/ρ0 ≈ 10, flat in R_out (χ = 2, w = 0.8λ). Symmetry-broken ring designs reach 1.5e9 at R_out = 5.4λ, which is 1.3e8 above the C∞v limit.
   - Caveats: limit curves "terminate where the solver could not find an initial dual-feasible point". C1v disc limits are converged only for R_out ≤ 1.5λ. The paper does not compare global-only against local constraints.
   - Why it matters to you: the high-m harmonics in that paper are the 2D version of your high-l channels, and the limits stay finite with pixel-local constraints. No comparison to a radial-only constraint set was reported, so it does not show how much angular locality adds. Inferred, 0.5.

4. **Pixel-local constraints in Cartesian and 1D settings are well established, and none shows how bounds behave as d → 0.** Fetched or relayed as marked.

   | Source | Instance | Constraint type | What it reports |
   |---|---|---|---|
   | Chao, Kuate Defo, Molesky, Rodriguez, [2209.08668](https://arxiv.org/abs/2209.08668) (fetched) | 2D LDOS near a square or half-space region | global, then sub-regions "down to the computational pixel level" | The d → 0 sweep is the semi-analytic global bound. TM tends to a constant. TE goes as 1/d². A 3D source goes as 1/d³ ("exponent … tied to the number of spatial dimensions"). Local constraints are used only for the finite-size figure. |
   | Kuang & Miller, [2008.13325](https://arxiv.org/abs/2008.13325) (fetched) | 2D TE, ε = 12 + 0.1i, d = 0.18λ | global plus maximally violated local constraints | Fragment: "requiring only two local constraints". Pointwise delta constraints "show slow convergence". Outgoing spherical-wave channels appear only in the power-splitter example. |
   | Amaolo et al., [2307.00629](https://arxiv.org/abs/2307.00629) (fetched) | dipole by a square region ≤ 1λ, and 1D film | 100 or 25 equal sub-domains for the dipole, per-pixel for the film | Convergence with constraint count is deferred to the SM, which I did not see. Nothing 3D. |
   | Kuang, Zhang, Miller, [2002.00521](https://arxiv.org/abs/2002.00521) (fetched) | silver sphere, VSW channels | per-channel optical theorem | Not local in space. It says localized optical-theorem constraints are "not used in this paper". |
   | Kuang thesis [2308.08698](https://arxiv.org/abs/2308.08698), App. G (fetched) | LDOS for a spherical-shell bounding volume | global | Silver only. Near-field divergence is the lossy-material one. |

5. **Validity rule for any new zone constraint (inferred, 0.85): the weight operator must be diagonal in space.** This warns against one tempting variant.
   - The constraint is t†D(χ⁻¹t − 𝔾t − e) = 0 with t = 0 outside the structure. It holds for an arbitrary binary structure only if D acts pointwise. D may carry a 3×3 matrix per point. 2102.10175 allows this (relayed, "any linear operator (3×3 matrix)"), and Gertler et al. prove the full per-point block is the exact set (relayed).
   - A projector onto one (l, m) channel is not spatially diagonal, so per-l constraints within a shell are not valid for the structured problem. The per-channel bounds of 2002.00521 come from a loosened optical theorem, a different object.
   - Angular zones that are full-φ rings (θ bands) are spatially diagonal and preserve m. They couple different l at fixed m, as you planned.
   - φ-sector zones would also couple different m. For a tangential dipole (m = ±1) that makes the problem much larger.

6. **A cheaper tightening to test before θ bands: polarization-resolved shell constraints (inferred, 0.6 that it tightens, 0.8 that it is valid and stays block-diagonal).**
   - Replace the traced shell weight by r̂r̂ and (I − r̂r̂) separately, and possibly the r̂× coupling. These are rotation-invariant and spatially diagonal. They commute with rotations, so they keep the (l, m, M/N) blocks decoupled and need no change of basis.
   - No paper measured traced against per-component constraints (relayed from the 3D note). The tutorial warns that redundant constraints can give inequivalent relaxations (relayed, 2605.24738).
   - Falsifier: at R = 0.3λ the per-component 8-shell value equals 20.8 to three digits.

7. **No source says angular locality removes the d^-3 divergence, and part of the divergence is physical.**
   - For total LDOS the 1/d³ growth is real (quenching into the material). The group states it as the 3D scaling of the maximum, in the global case (2209.08668, fetched). Miller's closed-form bounds carry the same factor (relayed).
   - Radiated power is different. The review calls the d^-3 growth a bound artefact: "several orders of magnitude" above density-optimized designs (2008.08168, fetched). Only the radiative objective can be repaired by tighter constraints.
   - A heuristic about zone width (inferred, 0.4): the near field of a dipole at gap d is concentrated within a polar angle of order d/(R + d) of the axis. For d = 0.1λ and R = 0.3λ that is about 0.25 rad, so θ bands finer than about 0.25 rad near the pole are needed to isolate the hot spot. Coarser bands will behave like the shell result. No source tests this.
   - Evidence the shell bound is nearly exhausted: your 19.21 limit against the paper's 20 is consistent with 2008.08168's own remark that its simple clusters cap localization.

8. **Strong duality fails above R ≈ 0.3λ in the authors' own words, which makes R = 0.3λ a boundary case.** Fetched, 0.85. Fragment: "So long as strong duality is present, which holds for all of (a) and (b) below R/λ≈0.3". Dual values there are valid upper bounds but may not be tight to the primal. Adding zones can narrow the gap, so check the duality gap and the primal recovery in your zone runs, not only the dual value.

9. **The group's code stack has no spherical or 3D local-constraint path.** Fetched, 0.8.
   - dolphindes changelog: 2D TM FDFD, a polar FDFD solver with rotational and mirror symmetry (0.2.0), generalized constraints and GCD. No spherical, 3D, angular or wedge entries. Source: [CHANGELOG.md](https://raw.githubusercontent.com/physical-design-bounds/dolphindes/main/CHANGELOG.md).
   - The README asks users of "Verlan design" to cite Chao et al., Optics Express (2026), and Molesky et al., arXiv:2504.14083.
   - emdb-sphere is the only spherical-wave bound code (relayed from the global-bound note).

10. **Adjacent communities do not use local constraints on 3D bodies (relayed, 0.65).**
    - Gustafsson, Capek, Jelinek, Schab, Liska use global real and reactive power plus affine "substructure" constraints on current regions (2110.05312, 1912.06699). Their only Purcell bound is a gold dimer.
    - Strekha et al. 2207.13646 and 2310.19728 (Casimir torque, ball domain) use global constraints and say that adding local power conservation "may result in better agreement" (relayed from the 3D note).
    - Capek et al. 2006.00829 warn that symmetry can create a false duality gap. That matters if you split by m (relayed).

## Answers in three lines

1. Angle-local constraints for a ball: none published. Nearest are 2D polar wedge cells (2610.42003) and radial shells (2008.08168, 2102.10175).
2. Tightest published bound for this instance family is the paper's 8-shell curve (about 20 at R = 0.3λ by your reading). Nothing lower found. Confidence 0.75.
3. Theory on d → 0 with angular locality: only the authors' expectation of tighter limits near the dipole. No derivation, no number.

## Not found

- A bound on a ball or shell with θ, cone, sector or voxel-local constraints in any basis.
- Any thesis by Chao or Venkataram. A Princeton ECE seminar titled "Optimized designs and performance limits for linear and nonlinear photonics" (adviser Rodriguez) appeared in search, but the page returned 403, so speaker and date are unknown.
- Any follow-up that cites 2008.08168 and extends its clusters. OpenAlex lists 25 citers. The 2024–2026 ones that surfaced are Chao et al. SOS Raman, Amaolo et al. Shannon capacity, Gertler et al., Strekha et al., Kuang–Miller–Miller channels, and del Hougne. None changes the clusters (titles and abstracts only).
- Any paper on how the d^-3 growth of a radiated-power bound responds to locality of constraints.
- Anything by Gustafsson, Capek, Jelinek or Angeris with angle-local constraints on a sphere. Search snippets showed none, and I did not open their 2024–2026 papers.
- Semantic Scholar citations for 2109.05667. The request got HTTP 429.
- The tutorial 2605.24738 section 5.2.2 (sphere LDOS figure). The fetch tool truncated the HTML and the PDF would not decode, so I did not read it. The prior note says its dark curves re-plot 2008.08168.
- Morrison et al., PR Applied 26, 034051, full text. APS March Meeting abstract only: "Convex Preoptimization for Photonic and Microwave Inverse Design" ([meeting abstract](https://meetings-archive.aps.org/smt/2026/vir-l05/7/)).

## Cheapest next checks (all reading or tiny)

1. Ask whether the dual-feasible region at R = 0.3λ shrinks when zones are added. Check strong duality first, since finding 8 says the paper's own claim stops near here.
2. Test polarization-resolved shell constraints (finding 6) in the current code before building θ bands. It needs no basis change.
3. Pick θ-band edges from the gap: the first band should end near d/(R + d) ≈ 0.25 rad (finding 7), then refine.
4. Ask the Princeton group for ref. [21] of 2610.42003 and for Chao's thesis. Reading only, so I sent nothing.

## Corrections from the independent review (6 Nov)

Codex (GPT-6 Astra) re-searched the literature independently: `docs/review-2026-11-06-a2-continuum.html`, section 03.

- **Finding 8 is wrong.** A statement that strong duality holds below R ≈ 0.3λ does not imply it fails above. The published PRR version of 2008.08168 reports strong duality in all its examples (Fig. 2 caption and §III).
- **Finding 7 overstates.** Local constraints can tighten total-LDOS bounds too, so "only the radiative objective can be repaired" is false in general. The review (2109.05667) expects tighter limits; it does not call d⁻³ growth an artefact as a theorem.
- **Finding 1 confidence drops to 0.65.** The general theory already permits arbitrary pointwise 3×3 weights (2102.10175, Eq. 11). The defensible claim is narrow: no earlier computed 3D polar-band bound found for this radiative-Purcell setting.
- **Coverage.** Chao's thesis is located (Princeton, defended 18 July 2023, "Probing Fundamental Performance Limits in Photonics Design"); its full text was inaccessible. Morrison et al. is public through the Ma Lab author copy: 2D effective-index SDPs seed 3D designs, with no 3D bound.
- **Finding 6 detail.** r̂× weights can mix the M and tangential N copies of the same (l, m); they do not all keep separate M/N blocks.
