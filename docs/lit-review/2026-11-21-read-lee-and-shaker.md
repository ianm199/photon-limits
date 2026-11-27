Source A: read https://arxiv.org/abs/2608.08492 and https://arxiv.org/html/2608.08492 (HTML full text, but only through a fetch tool that summarizes; quotes below are short excerpts the tool returned, not checked against the PDF; the PDF was not opened; main text and Methods read, supplementary notes partly).
Source B: read https://arxiv.org/abs/2511.16643 and https://arxiv.org/html/2511.16643 (HTML full text through the same summarizing tool; last 1.5k characters unread; PDF not opened).
Caveat for both: the tool paraphrases; re-check any quote you intend to print in a paper.

## Source A (Lee, 2608.08492)

A1. CORRECTED. Title: "Fundamental limits of hot-carrier and photothermal plasmonic solar chemistry". Single author Seungwoo Lee. Submitted 9 Aug 2026, physics.optics, cross-list physics.app-ph. It bounds plasmonic solar-chemistry efficiency by detailed balance plus an SDP relaxation. It is about optical limits, but not an inverse-design bound paper of the Chao/Johnson kind.

A2. PARTLY VERIFIED. The paper has two enumerable benchmarks: a "seven-voxel, three-frequency benchmark" (Results, "Passivity-constrained one-structure limit"; Fig. 3b) and an Au/p-GaN benchmark with "all 2^9 structures" at five bins and two polarizations (Supp. Note 5; the HTML renders it "292^9"). So nine binary voxels is plausible, but the main text never says "nine". A 32-voxel (4x4x2) design is also used, searched heuristically, not bounded. "Per-voxel bound" is NOT FOUND; the bounds are on efficiency. SDP solver: NOT FOUND (no solver, precision or tolerance named).

A3. VERIFIED for the shift, NOT FOUND for rigorous arithmetic.
- Methods, "Matrix-oscillator and one-structure bounds": "A dual largest-eigenvalue correction ensured positive-semidefinite slack." and "reported dual objectives are certified upper bounds for the finite problems."
- Supp. Note 5: "The all-cross bound is rigorous for each declared finite benchmark after the dual slack is shifted"; "The correction can loosen the bound but cannot invalidate it."
- No interval or verified arithmetic, no rounding-error bounds found. "Interval" appears only for source-data uncertainty bands. "Rigorous" appears only in the sentence above. Nothing says the shift is done outside ordinary floating point; the text is silent on that. Treat it as an unspecified floating-point shift.

A4. NOT FOUND. No claim of novelty for the validity step ("novel" absent). No citation of Jansson, VSDP or any SDP-method paper in the main references [1]-[38] or Supp. refs 1-11 (the only SDP-related citation is Shim et al., cited for another purpose).

## Source B (Shaker et al., 2511.16643)

B1. VERIFIED. "Eigenvalue-accelerated LDOS optimization of high-Q optical resonances". Authors George Shaker, Benat Martinez de Aguirre Jokisch, Pengning Chao, Steven G. Johnson (four listed on the page). Submitted 20 Nov 2025, physics.optics, cross-list physics.comp-ph. Related DOI 10.1364/OE.585517.

B2. CORRECTED (same family, not same benchmark). Main 2D case: E_z polarization, eps from 1 to 12, 1.5 lambda0 square design region, source 0.05 lambda0 above the region, lossless, 20 pixels/lambda0, start at eps = 6.5 (Sec. 6). The bound comparison (Sec. 6.1) uses L = 3 lambda0, source 0.2 lambda0 away, eps = 6 + 1e-4 i, which matches the geometry "derived for a similiar geometry [30]". Ref [30] is Chao et al., "Bounds as blueprints: Towards optimal and accelerated photonic inverse design" (cited as 2504.10469 by us; arXiv number not checked on the page). Sec. 6.1 reuses the [30] problem.

B3. VERIFIED for 2.9, Q, size, loss. Sec. 6.1: the shifted algorithm's LDOS is "about 2.9x below the theoretical bound", Q about 39000, 3 lambda0 x 3 lambda0, eps = 6 + 1e-4 i. For comparison, unshifted random/vacuum starts were about 5x below; a bound-informed unshifted start about 1.6x below.
Binary: NOT FOUND for the Sec. 6.1 run specifically. Sec. 4 says the 2D runs use SSP at beta = infinity to give "a structure that is binarized except in a 1-pixel layer at interfaces". Applying that to the 2.9x design is an inference.

B4. VERIFIED. Eigenfrequency tracking is the method: a shift-invert eigensolver tracks the eigenvalue nearest omega0 and the objective is evaluated at Re[omega*]; later optimizations "can exploit a fast shift-invert eigensolver to ensure that the LDOS remains centered at the resonance peak". A bandwidth constraint Re[omega*] in BW(omega0) stops drift and mode jumping. Initialization uses beta = 8, 16, 40, infinity; the shifted stage runs at beta = infinity. Artificial absorption is used only in unshifted initialization (Sec. 3.1). The Lorentzian model (Eq. 7) is used for Hessian analysis only, not as the objective.
