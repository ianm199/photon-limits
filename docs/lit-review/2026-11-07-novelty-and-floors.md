# Novelty, floors and rigor for the R = 0.3λ ball bound

Written 2026-11-07. Follows `2026-11-05-3d-bounds.md`. Scratch files (thesis PDF and text, ConvexPreOpt code, crops) are under
`/tmp/scratch/lit7/`.

Labels:
- **Opened**: I opened the source this session and quote it.
- **Carried**: stated in the 11-05 review. I did not re-open it.
- **Unread**: I could not open it. The attempt is listed.

Each claim has a confidence from 0 to 1 that it is correct as stated.

## Summary

1. Chao's 2023 thesis has no 3D zone constraint. Its 3D sphere results use concentric shells only. Pixel-level and grid-cluster constraints appear only in 2D chapters. Confidence 0.85.
2. The thesis says outright that shells limit localization. It expects gains from non-spherical subregions near the dipole and never computes them in 3D. Confidence 0.9.
3. Ref. [21] of arXiv 2610.42003 is Amaolo, Chao, Molesky, Rodriguez (2026), "manuscript in preparation". It covers limits for lossless materials at zero bandwidth. It is not posted as of the arXiv author listing for Amaolo. Confidence 0.8.
4. Morrison et al. (PR Applied 26, 034051) has a 3D inverse-design stage. Its SDP stage looks 2D with an effective index, from the authors' public code. I could not read the paper. Confidence 0.7 that it holds no 3D bound.
5. I found no arXiv paper since 2026-10-01 with a 3D LDOS, Purcell, T-operator or QCQP bound. The arXiv search engine has low recall, so confidence is 0.65.
6. The published design on your instance family is about 15 at R = 0.5λ (Im χ = 0.01), against an 8-shell bound near 90. That ratio is about 0.17. Your robust 4.0 over a 16.4 bound is 0.24. The floor does not look weak. Confidence 0.55, because R and objective differ.
7. No published 3D bound is certified in verified arithmetic. The thesis uses mpmath high precision with no error enclosure. Lee 2608.08492 certifies finite toy problems. Confidence 0.8.
8. No paper proves that a truncated spherical-wave bound carries to the continuum. The thesis stops the Arnoldi iteration at numerical convergence. Confidence 0.8.

## Q1. Novelty

### (a) Chao thesis (Princeton, September 2023)

**Source status: Opened.**
- Title: "Probing Fundamental Performance Limits in Photonics Design", adviser Rodriguez, ProQuest 30573966.
- The ProQuest page says "This graduate work has been published as open access." It links a PDF.
- I downloaded the PDF (129 pages, 10.3 MB) and extracted the text with poppler. I grepped the whole text and read Chapters 5, 6 and 7, and Appendices D and F in the relevant spots. I did not read every page.
- Princeton DataSpace returned 401 and then a bot-verification page. I did not try to bypass it.

**Claim 1. The 3D sphere results use concentric shells only.** Confidence 0.9.
- Fig. 5.3 caption: "darker lines correspond to the addition of projected constraints over eight concentric shell sub-domains divided along the radii r/R = {0.97, 0.95, 0.93, 0.91, 0.89, 0.87, 0.85, 0.6}."
- Section 5.4: "with constraint sub-regions chosen as concentric shells for compatibility with the computational framework based on vector spherical waves".
- The shell radii match 2008.08168 Fig. 2 exactly. Fig. 5.3 is the thesis copy of that figure.

**Claim 2. The thesis expects non-spherical zones to help and does not compute them in 3D.** Confidence 0.9.
- Section 5.4: "we expect further improvement if non-spherically-symmetric constraint subregions more localized around the dipole can be specified."
- The next sentence says this is "done in the next chapter ... where a finite-difference grid is used to represent fields and operators and localized projected constraints were imposed up to the pixel level."
- That next chapter is 2D. Fig. 6.1 caption: "TM polarization, χ = 4 ... (a) dipole on the side of a square design region". Line 2971 of the text: "For computational convenience, all calculations are performed in 2d".

**Claim 3. No angular zones appear in any 3D computation.** Confidence 0.85.
- Chapter 7 uses a thin rectangular region (0.5λ by 2λ). Quote: "the projection subregions Ωk are set to form a rectangular grid partition of the design region Ω ... 8 = 2 × 4, 16 = 2 × 8, 24 = 3 × 8 and 36 = 3 × 12." This is a 2D cross-section.
- Chapter 4 names two 3D geometries, a sphere and an infinite slab, for global-constraint scattering bounds.
- A grep for "zone", "polar angle" and "subregion" found only the shell and grid cases above. The word "zone" never appears in a constraint sense.

**Duality caveat in the thesis.** Section 5.1: "the limit of infinite resolution of localized projected constraints does not necessarily lead to limiting that are exactly the optimum for the structural optimization problem, due to potential existence of duality gaps." Confidence 0.9. This matters for how you describe a 16.4 bound next to a 4.0 design.

### (b) Ref. [21] of arXiv 2610.42003

**Source status: Opened (arXiv HTML). Manuscript itself is Unread because it is not posted.**
- 2610.42003 is "Gearbox cavities: Ultrahigh wave confinement via broken rotational symmetry", Amaolo, Molesky, Rodriguez, Shaker, Johnson, Chao. Submitted 2026-10-30.
- Main-text bibliography: "[21] A. Amaolo, P. Chao, S. Molesky, and A. W. Rodriguez (2026), manuscript in preparation."
- The text cites it for limits "computed for lossless materials at zero bandwidth" with dual-feasible starting points that "exist".
- The Supplemental Material reuses the number 21 for Svanberg (1987). Do not confuse the two.
- The paper is 2D. It says "the symmetry arguments below have direct three-dimensional analogs." It also says "one constraint per wedge cell suffices" for polar cells (SM S2).
- Posted? The arXiv author listing for "Amaolo" (10 results, newest 2610.42003) does not show it. Chao's and Molesky's newest entries do not show it either. Confidence 0.8, limited by listing freshness.
- A lossless, zero-bandwidth limit paper from this group is the likeliest source of a 3D local-constraint result. Its topic overlaps ours. Re-check weekly.

### (c) Morrison et al., PR Applied 26, 034051 (2026)

**Source status: Unread.**
- Tried: APS abstract page (HTTP 403), APS meeting page (403), Crossref (metadata only, no abstract), Semantic Scholar (closed, no abstract), OpenAlex (no abstract, `oa_status: closed`).
- Crossref shows authors Nathaniel Morrison, Xujia He, Siqi Zhai, Eric Y. Ma (UC Berkeley). Published 2026-09-23. The accepted-manuscript license starts 2027-09-23, so no free copy is expected soon. It has 66 references.
- The authors' public code is Opened: `github.com/Ma-lab-cal/ConvexPreOpt`. The README says "3D photonics inverse design with SDP pre-optimization" and gives the SDP run time as "≈ 1 hour on i9-13900KF". Photonics inverse design runs "≈ 20 min on GH200".
- The code Opened: `photonicsRUNSDP.py` sets `perms=[1.4446**2,1.9725330225330227**2] #Min/max permittivity. This is the effective index for silicon to mimic 3D fields`. The SDP module indexes `designRegionX` and `designRegionY` only, and solves with MOSEK.
- Reading: the SDP is a 2D effective-index model. The 3D step is a later inverse design seeded from the SDP result. Confidence 0.7. The code is public, but I did not read the paper's text.
- The README never uses the word "bound". Confidence 0.8 that the paper reports no 3D dual bound with a certificate.
- The reference list (Crossref) cites Gertler et al. (10.1126/sciadv.adl3237). The authors know the bounds literature.

### (d) arXiv since 2026-10-01

**Source status: Opened (arXiv listing search pages).** The engine matches exact words, so recall is low.
- Queries run, each sorted newest first: "Purcell bound"; "local density of states" bound; "fundamental limits" photonic design; "upper bound" "local density of states" electromagnetic; Lagrangian duality electromagnetic bounds semidefinite; photonic inverse design bounds quadratically constrained; "T operator" bounds; Purcell enhancement upper bounds dielectric; photonic limits inverse design; electromagnetic bounds semidefinite.
- Author listings: Amaolo (10), Molesky (newest 10), Owen Miller (newest 15), Alejandro Rodriguez (newest 12), Shai Gertler (newest 6). Chao's author listing returned HTTP 400 twice. Chao's work appears in the Amaolo and Molesky lists.
- Papers dated on or after 2026-10-01 that touch bounds, all opened by abstract:
  - 2610.42003, Gearbox cavities. 2D. Quote: "We work in two dimensions for numerical and conceptual simplicity" (from the 11-05 review, Carried).
  - 2609.36350 (2026-09-28, just before the cutoff), Asymmetric imaging reciprocity bounds. Mode-counting bound: "for M > N/2, the average power asymmetry is bounded by (N-M)/M". No 3D local constraints.
  - 2611.02935 (2026-11-02), Perspective on EM information theory for programmable metasurfaces. Gives no formal bound.
  - 2610.19933 (2026-10-14), photon demultiplexing by spatial routing. Surfaced in "fundamental limits" search. I did not open it. Nothing indicates a bound.
- Result: no 3D LDOS, Purcell, T-operator or QCQP bound found. Confidence 0.65.
- Not covered: Google Scholar (no API), publisher site search, and the 25-per-page cap on each listing.

## Q2. Designs on this or close instances

**Published 3D design values: Opened (thesis Fig. 5.3, my crop at 500 dpi) and Opened (2008.08168 Letter).**

The Letter reports no design numbers in text. Its Fig. 2 caption says only: "Profiles and cross cuts of two representative density optimized structures are displayed below (a) and (b)." The thesis reproduces the figure with the same caption.

I read the thesis figure against the log gridlines. Reading error is about ±0.1 decade.

| Instance | Design value | 8-shell bound | Design/bound |
|---|---|---|---|
| Re χ = 10, Im χ = 0.01, R = 0.5λ, d = 0.1λ | about 15 (orange dot) | about 90 (range 80–110) | about 0.17 |
| Re χ = 10, Im χ = 1e-4, R = 0.5λ, d = 0.1λ | about 21 (purple dot) | about 1.6e3 | about 0.013 |
| Re χ = 5, Im χ 1e-2 to 1e-6, R = 0.5λ, d = 0.03–0.09λ (panel a) | about 3–8 (three dots) | far above | not read |

- **No published design exists at R = 0.3λ.** The R = 0.3λ curve point is on the bound curve only. The dark orange 8-shell curve at R = 0.3λ reads about 20, which matches your 20.8. Confidence 0.8.
- **Closest published ratio.** At Im χ = 0.01 the published design reaches about 0.17 of the 8-shell bound. Your design reaches 4.0 / 16.4 = 0.24 of your zone bound. Against the published 8-shell value of about 20.8 it is 0.19.
- **Reasons the comparison is loose.**
  - Their design is at R = 0.5λ and yours at 0.3λ.
  - Their design is single-frequency. Yours maximizes the worst case over f ± 1%. A nominal-f value of your design would compare directly. Compute it.
  - Dipole orientation and the meaning of d are not stated in the Letter (Carried, 0.85 absence).
- **Verdict.** The 4.0 floor does not look weak next to the one published design/bound pair. Confidence 0.55. The pair that matters most would be your nominal-f value against 16.4.
- **Strong duality edge.** Letter: "So long as strong duality is present, which holds for all of (a) and (b) below R/λ ≈ 0.3". Your R = 0.3λ sits at that edge. Global and shell bounds merge below it. Confidence 0.9 on the quote.

**Other designs near χ ≈ 10–12.**
- 2504.10469 (Bounds as blueprints): Opened. Every Purcell/LDOS result in it is 2D. Abstract: designs "approach fundamental performance limits within a factor of two" (2D square regions). Appendix A.1 mentions 3D spherical bounds only by citation: "we have computed bounds for 3D spherical design domains using a spectral basis based on vector spherical harmonics." Confidence 0.85 that it has no 3D ratio.
- 2201.01734 (Magnetic and electric Purcell control, Si on a substrate): Opened. The emitter sits inside a 50 nm core. It reports an in-plane electric Purcell factor of about 227 and 2 for the out-of-plane dipole. Quote: "We observe very low enhancement of the Purcell factor (Γe⟂/Γ0=2)". It states no upper bound. It does not match your geometry (dipole outside, free ball).
- Other floors (Mignuzzi, Albrechtsen, Vidal, Yao) are Carried from 11-05. They are slabs, disks or metals.
- **No paper puts a 3D dielectric design and a matched 3D bound side by side except 2008.08168 and its thesis copy.** Confidence 0.75.

## Q3. Rigor

**What each paper does about truncation.**

| Source | Truncation handling | Status |
|---|---|---|
| Chao thesis, App. D.1.4 | Arnoldi iteration on the Green's function. "we just need enough iterations so the representation of the U = χ−1∗ − G∗ matrix and ultimately the solution to the dual optimization problem converge." | Opened |
| Chao thesis, App. D | Radial functions as power series in r. "the Python arbitrary-precision floating-point arithmetic package mpmath [154] is used throughout." Also: "With sufficiently high floating point precision and power series order the Arnoldi iteration can be performed stably and accurately up to convergence of the U matrix." | Opened |
| Chao thesis, Ch. 4 intro | Criticizes modal bounds: "the need to justify a specific modal cut-off which may be somewhat arbitrary". The Arnoldi cutoff is the same kind of choice, justified by observed convergence. | Opened |
| 2008.08168 Letter | No statement on l_max, radial grid or precision. The Supplement was not available. | Opened (Letter), Unread (SM) |
| 2504.10469 | Only a general line: "Different numerical results under different discretizations ... is a numerical convergence issue in approaching the true value of the dual bound." | Opened |
| 2510.01128 (3D, global constraints) | "The kernel is discretized in a Galerkin fashion over piecewise-constant basis functions", at "32 768 voxels per cubic wavelength". No convergence study found. Uses randomized SVD. Extended precision only for overflow in radial functions. "we firmly believe that the current bounds are quantitatively accurate." | Opened (excerpts) |
| Lee 2608.08492 | "A dual largest-eigenvalue correction ensured positive-semidefinite slack ... reported dual objectives are certified upper bounds for the finite problems." Finite problems only. Whether the eigenvalue was computed with enclosures is not stated. | Opened (HTML) |
| Morrison et al. | MOSEK floating-point SDP in the public code. | Code opened, paper Unread |
| Angeris 2208.04411 (abstract) | Equivalence of the quadratic inequalities holds "under a technical condition ... easy to computationally (and, in some cases, manually) verify". This concerns constraint equivalence. It says nothing on basis truncation. | Opened (abstract) |

**Findings.**
- No published 3D photonic bound uses interval or ball arithmetic. Confidence 0.8. The only verified-SDP work I found is Jansson's VSDP line (search result, snippets only, electronic structure). Unread in full.
- No published 3D photonic bound proves that a truncated-basis dual value bounds the continuum problem. The thesis ties its numbers to observed convergence. Confidence 0.8.
- Lee's certificate is the closest prior art for "certified". It covers toy finite problems. The 11-05 review recorded a 9-voxel case. My re-read of the HTML saw a "seven-voxel, three-frequency benchmark" and could not find the nine-voxel text in the first 100,000 characters. The 9-voxel count stays Carried, confidence 0.6.
- Your result (certified in bounded arithmetic on finite models up to l_max 128) fits no published description. The claim that needs care is the step from finite models to the continuum. State clearly whether you prove that step or rely on observed convergence in l_max.

## What to say about novelty

Draft sentence, confidence 0.7:

> Published 3D bounds with local constraints use concentric spherical shells (at most ten: Molesky et al. 2020, 2022; Chao 2023). The thesis names non-spherical zones as the next step and computes them only in 2D. We know of no 3D bound with constraints local in both radius and polar angle.

Open risks, in order:
1. The Amaolo, Chao, Molesky, Rodriguez manuscript (ref. [21]). Unposted, lossless, zero bandwidth. Highest risk.
2. Morrison et al. full text. The public code suggests 2D SDP, but the paper is unread.
3. The 2008.08168 Supplement (PRResearch). Unread. It may describe discretization and orientation.
4. Search recall. The arXiv engine misses stemmed and synonym matches.

## Gaps and unread items

- Princeton DataSpace record of the thesis: 401, then bot check. I used the open-access ProQuest copy instead.
- Morrison et al. text: paywalled. Meeting abstract page: 403.
- 2008.08168 Supplement and the PRResearch version: not fetched.
- Ref. [21] manuscript: not posted.
- arXiv author listing for Chao: HTTP 400 twice. Covered through coauthor lists.
- Full 129 pages of the thesis: not read. Targeted grep and reading only.
- Items marked Carried (Lee 9 voxels, Miller shape bound, Mignuzzi, Albrechtsen, Vidal, Yao): re-use the 11-05 file for their evidence.

## Suggested actions

1. Compute your design's nominal-f value. Compare it with the published 15 / 8-shell ≈ 90 ratio of 0.17.
2. Compute a homogeneous ball (Mie) at R = 0.3λ, χ = 10 + 0.01i, as a second floor. It costs seconds.
3. Check arXiv for the Amaolo et al. lossless manuscript once a week.
4. Ask the 2008.08168 authors for the Supplement values (orientation, d convention, l_max).
5. Write the continuum step as a stated assumption unless a proof exists.
