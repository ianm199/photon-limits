Source A: https://arxiv.org/pdf/2308.08698, full PDF, text-extracted and searched. Page numbers are the thesis's printed pages.
Source B: https://pmc.ncbi.nlm.nih.gov/articles/PMC11706238/, full text (Sci Adv 11(1):eadl3237), cross-checked against https://arxiv.org/pdf/2303.17691 (full PDF). Supplementary Materials NOT opened.

## A1. CORRECTED (substance holds; the statement is in two places)
Ch. 3, Sec. 3.5.1 "Large-scale computational bound", p. 35: "With local-power-conservation constraints imposed at each point, the computational complexity (i.e., flop counts) of the bound scales as O(N^4) with N being the number of grid points." Same page: the computational bound "is limited to wavelength-scale two-dimensional design regions."
Ch. 7 Conclusion, pp. 82-83: "the standard interior-point method solves the computational bounds in O(N^4) flops for N designable degrees of freedom, unable to scale to photonic devices with N beyond 10^3." (PDF text layer shows "103".)
Corrections: the 10^3 limit is in the Conclusion, not Sec. 3.5.1. The cost is attributed to the standard interior-point method, not to the SDP as such. The thesis does not say per-pixel or per-voxel. Chapter 5 gets O(N) for some sparse cases. Appendix D says O(n^3.5).

## A2. VERIFIED
Ch. 7, pp. 82-83 (typos are the thesis's): "specialized solvers such as the Burer-Monteiror [99-101] and Frank-Wolf [102-104] methods, have solved semidefinite programs with N = 10^7 under general sparsity patterns [104]."
Also: "Without Hessian, however, the specialized solvers are sensitive to problem conditioning, requiring us to switch from the ill-conditioned differential formulation in Chapter 5 back to the well-conditioned integral formulation in Chapter 3." Dense integral matrices "exhibit hierarchical-low-rank structures which support fast matrix-vector multiplication."
Sec. 3.5.1 (p. 35) points to the Conclusion for "algorithms designed specifically for large-scale semidefinite programming."

## B1. VERIFIED
Discussion section, paragraph starting "There are also important efficiency questions." Exact: "When will such a method be viable on large two-dimensional "square" design regions, or on three-dimensional design regions?"
Follows: "First, the solution rank is not bounded by a small constant in these cases, and the effectiveness of this technique requires testing against conventional approaches. Second, standard SDP solvers have polynomial runtimes, but the polynomial is typically 3.5 or 4 (i.e., runtime scales as N^3.5 or N^4 for N degrees of freedom), which prevents the application of SDPs to large-scale optimization problems (66). Yet, there is auspicious recent progress on this front (15, 89-92)." Then: ref. 15 solved "SDPs with 10^7 designable degrees of freedom."

## B2. CORRECTED (two small fixes; hardware and solver are absent)
Exact: "Approaching 100 lambda in diameter, the rightmost data point in Fig. 3D has a differential operator of size 8400 x 8400, and our bound can be computed in slightly more than 10,000 s, under 3 hours."
- Size 8400 x 8400: VERIFIED. Time: VERIFIED.
- Width: "approaching 100 lambda", not "about 100". Fig. 3 caption: "diameters up to 100 wavelenths [sic]."
- Thickness 0.06 lambda: caption says (C) and (D) show "the smallest thickness, t = 0.06 lambda." Plausible for the 8400 point, not stated in that sentence.
- Setup: n = 2, NA = 0.9, 35 points per wavelength, clique decomposition with SparseCoLO.
- Hardware: NOT FOUND for this run. The only machine named is "an M2-chip Macbook Pro" (Fig. 4 multilayer example).
- SDP solver: NOT FOUND in main text. Only SparseCoLO is named.

## B3. VERIFIED, with a limit
"Designs taken from the first singular vectors of the SDP solutions can achieve real performance levels almost exactly coinciding with (but not exceeding) the bounds themselves." This covers "four notable data points" on Fig. 3B. Caption: "If the solution is low rank... nearly achieve the global bound." Nothing says the 8400-row case has a matching design.

## B4. NOT FOUND
No certificate, verified arithmetic, or interval check of a reported bound. Validity is argued from theory: "it will always represent an upper (lower) bound... dual-problem solutions always bound their 'primal' counterparts." The word "certificate" appears only for rank-1 global optimality of a design, which the authors call "unnecessary." No mention of solver tolerance or duality gap in the main text. Supplementary Materials not read, so not ruled out there.

Note: arXiv and Sci Adv texts differ in places (for example Fig. 4 timings). Cite the Sci Adv wording.
