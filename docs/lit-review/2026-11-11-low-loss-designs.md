# Literature review: binary designs at low loss (2026-11-11)

Sources were fetched on 2026-11-11 through web fetch and search. PDFs were not parsed. Numbers in Fig. 2 of the Chao et al. paper could not be read from the text, so none are quoted for it.

## 1. Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints" (arXiv 2504.10469; Optics Express 34(5), 7337, 2026)

Sources: https://arxiv.org/html/2504.10469v1, https://arxiv.org/abs/2504.10469, journal listing at https://publications.polymtl.ca/73216/.

**Setup.** The design material is chi = 5 + 1e-4 i, the square has side L up to 6 wavelengths, the emitter sits at d = 0.2 wavelength, and the grid is 40 pixels per wavelength with an in-house FDFD solver. This matches our setup. Confidence: high (text of the html page).

**Results relative to the bound.**
- The text says the designs "approach the fundamental performance limits to within a factor of two".
- It reports "over one thousand-fold Purcell enhancement" for the largest sizes.
- Verlan designs beat standard TopOpt by "around a factor of three" for global-dual starts and a factor above 5 for "scraped dual" starts, "particularly at larger system sizes (L>=2.5 lambda)".
- Per-L LDOS values are only in Fig. 2a. I could not read them. Confidence that no table exists in the text: medium-high.

**Binary or grey.** The designs are grey. The text says "Note the lack of feature size filtering or binarization of TopOpt designs, which will naturally lead to some degradation of performance." Intermediate rho is read as a sub-pixel feature. So their near-bound designs are continuous and not comparable to our binary designs. Confidence: high.

**Design method.**
- The dual polarization P_D is converted to a susceptibility, chi_inf = P_D / E_t (Eq. 4), then clipped to [0,1] (Eq. 5). It is "used as a design template for further refinement using TopOpt".
- The optimizer is "the method of moving asymptotes algorithm as implemented in the open source package NLopt", run until converged or 15000 iterations.
- Verlan-initialized TopOpt "is always performed at the real frequency omega". There is no Q-ramping for verlan.
- Only the baseline TopOpt for L>=4 uses Q-ramping, "with the Lorentzian lineshape", Q = {10, 10^3, inf}, stepped every 10^3 iterations.
- "Scraping" means modifying the dual objective and constraints until strong duality is approached. The details are deferred to arXiv 2504.14083 (Molesky et al., "Inferring structure via duality for photonic inverse design"). I did not read that paper.
- There is no filter, no projection schedule and no binarization step.

**Code.** The package dolphindes is public at https://github.com/physical-design-bounds/dolphindes (docs: https://dolphindes.readthedocs.io/). It has a "Verlan Part 1" tutorial, GCD bound tutorials and FDFD solvers. Its docs list no topology-optimization module. The LDOS GCD tutorial (chi = 4+1e-4j, 0.5 wavelength square) computes only bounds. I did not inspect the repository source, so whether the full design step is there is unconfirmed. Confidence that the docs list no TopOpt module: medium.

**Implication.** The paper does not show binary designs near the bound at low loss. Our gap (24 vs 205 at L=2) is a comparison against a different class of design than theirs.

## 2. High-Q topology optimization at single frequency

**2a. Eigenvalue-accelerated LDOS optimization (Shaker, Martinez de Aguirre Jokisch, Chao, Johnson; arXiv 2511.16643, Optics Express 2026).** This is the closest match to our problem. Sources: https://arxiv.org/abs/2511.16643, https://arxiv.org/html/2511.16643v1.
- Core idea: run ordinary LDOS optimization first. Then at each step compute the eigenfrequency nearest the target with shift-invert Arnoldi and evaluate the LDOS at Re(omega*), with a lower bound on Re(omega*). The LDOS peak stays on the resonance as the structure changes.
- Cost: one extra sparse factorization per step, about 2x per step.
- 2D setup: 1.5 wavelength square, eps 1 to 12, 20 pixels per wavelength, conic filter radius 0.1 wavelength with subpixel-smoothed projection, beta = 8, 16, 40, inf at 100/200/300/400 iterations, shifted stage at beta = inf, "binarized except in a 1-pixel layer at interfaces". Artificial loss alpha is multiplied into eps and reduced toward 0+. 500,000 iterations per run.
- Results: 2D Q about 1.6e6 shifted vs 1.2e5 unshifted. Bound comparison for a 3 wavelength design region, 0.2 wavelength separation, eps = 6 + 1e-4 i: the shifted run reaches LDOS about 2.9x below the bound with Q about 39,000, versus about 5x below unshifted.
- Caveats: eps 6, not chi 5. The 2.9x figure may use a grid different from ours. SSP leaves a 1-pixel grey layer, so it is not strictly pixel-binary. I did not confirm which grid the bound test used. Confidence in the numbers: medium-high (taken from the html text).
- For us: keep the structure's own resonance tracked while beta rises, so binarization changes shape but the frequency constraint pulls the resonance back.

**2b. Liang and Johnson 2013 (Opt. Express 21(25), 30812; https://dspace.mit.edu/handle/1721.1/82939).** I could only confirm the abstract (the PDF fetch was rate limited). The idea is to maximize the LDOS averaged over a Lorentzian of width Delta-omega, which is smooth and needs no eigenproblem. Narrowing Delta-omega is a bandwidth continuation. Details of the continuation schedule are from memory and unverified. For us: optimize with a broad Lorentzian first, then narrow it as beta rises, so the pixel-scale detuning stays within the averaging band. Our Im chi = 1e-4 target is the narrow limit.

**2c. Albrechtsen et al., Nat. Commun. 13, 6281 (2022), arXiv 2108.01681.** Topology-optimized silicon cavity with fabrication constraints, measured Q about 1100 and V about 3e-4 lambda^3. Relevant as an existence proof of constrained binary designs, but Q is only about 1e3. Source: https://arxiv.org/abs/2108.01681. I did not find Sigmund, Christiansen or Wang content on resonance retuning in this search.

**2d. Binarization shifts the resonance (other fields).**
- Characteristic-mode topology optimization (https://arxiv.org/pdf/2502.03985) reports hard thresholding shifts the resonant frequency and that moderating the loss during optimization kept the binary design closer to target.
- Nanomechanical Q optimization (https://arxiv.org/pdf/2412.18682) uses a robust formulation over projection midpoints, optimizing the worst case, and bounds the fundamental frequency.
- Method-of-moments Q minimization (https://arxiv.org/pdf/2303.15290) needs a final binary projection that costs performance.
- Concretely for a pixel-binary design: robust projection means evaluating the objective at several thresholds (eta) and taking the minimum, which widens the basin where the resonance survives rounding.

**2e. Caltech single-hyperparameter discretization constraint** (https://authors.library.caltech.edu/records/b656n-jd833). Title only was read. I do not know its performance on resonators.

## 3. Discrete and combinatorial approaches

- Direct binary search flips one pixel at a time and keeps improvements (Tidy3D tutorial, https://docs.flexcompute.com/projects/tidy3d/en/stable/notebooks/PhotonicSpinSelector.html). Our greedy flip polish is this method.
- Woodbury/Sherman-Morrison flip evaluation with DBS exists in the Precomputed Numerical Green Function work, which reports speedups up to 16,000x for pixelated electromagnetic structures (found in search results; I did not open it and it targets pixelated metal devices, not cavities). Confidence in relevance: medium-low.
- I found no paper that shows DBS, genetic, annealing or digital-metamaterial methods reaching Q above 1000 on a pixel cavity. Absence in search is not proof of absence.
- The only binary Q above 1000 with pixel designs I found is gradient-based with projection (2a, Q 1e5 to 1e6, 1-pixel grey layer at interfaces).

## 4. Known physical structures

- Bullseye (circular Bragg) cavities: one surface-emitter design reports Purcell factor 22.5 at 80% collection with 10 ring periods (https://arxiv.org/pdf/2209.03256, https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10066359/). That is a 3D slab with TiO2, not 2D TM at index 2.45. Another study quotes a 1 nm radius change shifting the mode 1.14 nm, which shows the same detuning sensitivity as ours.
- I could not find Purcell factor or Q versus number of Bragg periods at index contrast about 2.45:1 in 2D TM, nor numbers for rod photonic-crystal defect cavities or whispering-gallery discs for an external emitter. Not found. A quarter-wave Bragg estimate can be computed ourselves with transfer matrices at n = 2.449, which needs no literature.
- Note: chi = 5 means eps = 6 and n = 2.449.

## Ranked experiments

1. Add eigenfrequency tracking (shift-invert) to the projection stage with a lower bound on Re(omega*), as in Shaker et al. It is the only published method that holds binary Q above 1e4 at Im eps = 1e-4 and 3 wavelengths (within 2.9x of the bound).
2. Replace the fixed-frequency LDOS by a Lorentzian-averaged LDOS and narrow the width as beta rises (Liang and Johnson), because a resonance 0.05% wide cannot be found by a fixed-frequency objective after a pixel changes it.
3. Run the beta continuation with artificial loss (multiply chi by 1 + i alpha) and anneal alpha to zero, since this widens the resonance during rounding and the same trick is used in the 2D result.
4. Use robust projection over several thresholds eta, taking the worst case, so the final hard threshold does not detune the mode.
5. Polish by pixel flips ranked by a rank-one update of the eigenfrequency and the LDOS, with frequency re-centered after each batch, because plain flip search at fixed frequency cannot see a resonance that has moved.
