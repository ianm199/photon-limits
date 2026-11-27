Read: https://arxiv.org/html/2504.10469v1 (full text, fetched raw and read locally). https://arxiv.org/pdf/2504.10469 was fetched but not read as text (no PDF extractor). Journal version (doi 10.1364/OE.585505 -> opg.optica.org) NOT read: it returns a Radware captcha page. arXiv lists only v1. Item 6 cannot be answered.

# Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints" (arXiv v1)

## 1. Setup: CORRECTED in part
- Susceptibility, Fig. 2 caption: "design material χ = 5 + 10^-4 i". Section III: "a low-index, lossy dielectric χ = 5 + 10^-4 i".
- Emitter distance, Fig. 2 caption: "a point source a distance d = 0.2λ from a L × L design region". The reference point (edge, pixel centre) is NOT stated. 2D, out-of-plane point source.
- Grid, Sec. III: "All Maxwell calculations for TopOpts and bounds were performed using an in-house FDFD solver on a square grid with resolution λ/40." App. B: "40 pixels per wavelength".
- Largest L is 6λ. Intro: "large square design regions up to six vacuum wavelengths along each side, involving (sparse) system matrices with size up to 57600 × 57600". 6λ x 40 = 240 per side, 240^2 = 57600 pixels. The pixel count is my arithmetic. The text gives only the matrix size.
- Dual bounds and designs both use this grid. TopOpt: MMA via NLopt, "fixed 15000 iterations" cap.

## 2. GCD constraints, time, hardware: partly VERIFIED, rest NOT FOUND
- Constraints, App. B.4: "'local dual' bounds and verlan design were obtained using the generalized constraint descent algorithm detailed above with up to 10 changing generalized constraints until the dual bound converged." App. B: inner problem has "a small (≲ 10) number of intelligently selected constraints". Each is a weighted projection (a vector in C^N), not a single pixel.
- Timing, App. B.4 (L = 4λ only): "GCD with ten constraints can achieve a bound lower than the naive sparse method with 2^10 constraints in 8% of the time". The Fig. 5 caption says something different: "for a modest number of projection constraints (five), GCD can achieve a bound better than that given by 2^10 projection constraints in approximately one-tenth the time." Text and caption disagree (ten/8% vs five/one-tenth).
- "About an hour at 4 wavelengths": NOT FOUND. No wall-clock time, hardware, core count or memory figure anywhere. Searches for hour, GPU, CPU, core, memory, seconds, minute all returned nothing relevant. Fig. 5 shows time only relative to the naive method (axis values are in the figure, not read).

## 3. Grey or binary: VERIFIED
Sec. III, exact: "Note the lack of feature size filtering or binarization of TopOpt designs, which will naturally lead to some degradation of performance; alternatively, intermediate values of ρ(r) may be interpreted as representing sub-pixel sized structural features through material homogenization". Designs use linear interpolation χ(r) = ρ(r)χ, ρ in [0,1] (Eq. 5 and text). So reported designs are grey.

## 4. Closeness to bounds: VERIFIED
- Abstract: "approach fundamental performance limits within a factor of two".
- Sec. III: "the scraped dual designs achieve an improvement factor > 5 compared to standard TopOpt, and approach the fundamental performance limits to within a factor of two." Applies to L >= 2.5λ.
- "Remarkably, while global dual bounds incorporate only a single constraint ... they are seen to also outperform standard TopOpt by around a factor of three."
- Fig. 2 caption: "the best verlan designs converging to performance within a factor of 2 of optimal and about 5 times that of standard TopOpt". Intro: "outperforming TopOpt with standard initializations by nearly an order of magnitude".
- The "factor of two" is to the local-dual bound, read from a figure; no number is given in text. "Factor of three" compares global-dual-initialised designs with standard TopOpt, not two initializations of the verlan method. The "> 5" compares scraped-dual designs with standard TopOpt.

## 5. Numbers per L: VERIFIED (figure only)
No table. Per-L bound and design values appear only in Fig. 2a (log plot). Text numbers, all at L = 6λ or the intro: "over one thousand-fold Purcell enhancement" near the maximal size; standard TopOpt V = 0.97 (λ/n)^2, Q = 1.78 x 10^4; ring resonator V = 5.18 (λ/n)^2, Q = 6.25 x 10^4. Fig. 2c panel gives eta, Q, V per design (figure). Matrix size 57600 x 57600.

## 6. arXiv vs journal: NOT FOUND
Journal full text was not accessible (captcha). Crossref confirms the DOI exists (Optica, issue 5, published 2026-02-23) but gives no body text. No comparison was made.

## 7. Bound validity checks: NOT FOUND
No certificate, verified arithmetic, rounding control or independent check of a reported bound. The only statements are theoretical: weak duality, "D(phi) always gives an upper bound" (Sec. II), and for GCD "With each changing of the subspace the dual bound is guaranteed to be non-increasing" (App. B.4). "Certified" appears only as outlook ("certified optimal photonics engineering", Sec. IV). Bound values are floating-point outputs of an iterative optimiser run "until the dual bound converged".
