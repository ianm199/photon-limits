# Design methods across fields for large binary problems with a convex relaxation (2026-11-11)

Scope: literature only. The photonics papers (Chao et al., Shaker et al., Liang and Johnson) are in 2026-11-11-low-loss-designs.md and are not repeated.

Evidence quality. Sources were read through web search summaries and web fetch of abstracts and html pages. Several PDFs came back as unreadable binary, and no PDF tool was available. Every size or number below comes from text I actually saw. Where I did not see a number, the entry says "not found". Nothing is guessed.

## 1. Structural topology optimization with discrete variables

**1a. TOBS (Sivapuram and Picelli, Finite Elements in Analysis and Design 139, 2018; 101-line code: Picelli, Sivapuram, Xie, Struct. Multidisc. Optim. 63, 935-954, 2021).**
- Core idea: keep the design variables in {0,1}. At each iteration linearize objective and constraints, relax the constraints with move limits, filter sensitivities, and solve the resulting integer linear program with a branch-and-bound solver (MATLAB intlinprog, CPLEX recommended). The move limit caps how many variables flip per step.
- Largest size reported: not found. The GitHub page gives no example sizes or scale claims (https://github.com/renatopicelli/tobs). A multimaterial extension exists (Sivapuram, Picelli, Yoon, Yi, CMAME 384, 2021). It is a local method with no global certificate.
- For us: this is "flip at most K pixels per step using a first-order model, with an exact integer solve." Our pixel flips on a resonance are not linear in the flip, so the move limit would have to be very small. The linearization is exactly what fails near a narrow resonance.
- Source: https://sites.usp.br/ottolab/topopt_TOBS/

**1b. Generalized Benders decomposition (Munoz and Stolpe, J. Global Optim. 51, 149-183, 2011).**
- Core idea: split the 0-1 design vector from the continuous state, build a master integer problem from cuts, and iterate. Aim is global optimality for single and multiple load minimum compliance with discrete variables. Truss problems are solved numerically.
- Largest size: not found in what I read. A 2010 talk notes GBD does not converge to the global optimum in general, but does when no failure criterion is present. A 2024 arXiv paper (Ye and Pan, arXiv 2406.12215) adds adaptive trust regions and staged relaxation and reports about one order of magnitude fewer iterations at comparable objective. It states no variable counts in the abstract.
- For us: Benders needs a convex or well-behaved subproblem in the state. The Helmholtz LDOS problem is indefinite and resonant, so cuts would be weak. Low relevance.
- Sources: https://iaorifors.com/paper/73568, https://arxiv.org/abs/2406.12215

**1c. Branch-and-bound for global optimality (Achtziger and Stolpe, Struct. Multidisc. Optim. 2007, DOI 10.1007/s00158-006-0074-2; Part II, Comput. Optim. Appl. 2008, DOI 10.1007/s10589-007-9152-7; Stolpe, J. Global Optim. 61, 139-163, 2015 on outer approximation).**
- Core idea: ground-structure truss with discrete bar areas (0/1 as a special case). Lower bounds come from continuous nonconvex relaxations recast as convex problems and then as quadratic programs. Children differ only in the objective, so warm starts are cheap.
- Largest size: not found. The papers claim "much larger instances ... than similar mixed-integer problems" and call Part II "by far the largest discrete topology design problems solved by global optimization" to the authors' knowledge. I did not see bar counts. A recent MILP formulation paper (EPFL, Struct. Multidisc. Optim. 2022) benchmarks member count and says its formulation verifies global optimality "in most cases"; no sizes seen (https://infoscience.epfl.ch/record/296797).
- For us: these certify problems whose compliance is convex in the continuous relaxation. Ours is not. Certification at 6,400 indefinite pixels is out of reach by this route. Confidence: medium, since I lack the bar counts.
- Sources: https://orbit.dtu.dk/en/publications/truss-topology-optimization-with-discrete-design-variables-guaran/ and https://portal.mardi4nfdi.de/wiki/Publication:849084

**1d. Moment-sum-of-squares hierarchy (Tyburec, Zeman, Kruzik, Henrion, arXiv 2009.12560, Struct. Multidisc. Optim. 2021).**
- Core idea: Lasserre hierarchy gives a sequence of SDP outer approximations that converge from below. A correction step gives a feasible upper bound and a sufficient condition for global epsilon-optimality. Examples converge in a few hierarchy levels.
- Largest size: not found (abstract gives none). Their own survey (arXiv 1909.07179) says polynomial optimization has "higher computational demands."
- For us: this is the same kind of certified gap we already have from the dual bound. It does not produce better designs.

## 2. Mixed-integer SDP and SDP branch-and-bound

- **Robust truss topology as 0-1 MISDP (Yonekura and Kanno, Optim. Eng. 2010).** B&B with SDP relaxations, solved globally. Sizes not found. Source: https://ersearch2.cvtisr.sk/vufind/SummonRecord/FETCH-LOGICAL-c413t-ecd8e6b2b758daefe17f65c6890ba338871c7ae9943ceb03f0c38fe4d2211e2e3
- **SCIP-SDP (Gally, Pfetsch, Ulbrich).** Plugin for SCIP, SDP-based B&B or LP-based cuts. Applications: robust truss design, cardinality-constrained least squares. Instance sizes not found. I found no sensor-selection benchmark. Sources: https://github.com/scipopt/SCIP-SDP, https://co-at-work.zib.de/slides/COatWork2024_Pfetsch_MISDP.pdf
- **Max-cut and binary QP exact solvers (BiqMac, BiqCrunch, BiqBin, MADAM).** SDP bound strengthened with triangle or hypermetric inequalities, bundle or ADMM bounding, B&B. Sizes not found: the abstracts I read give no vertex counts (BiqBin https://arxiv.org/abs/2009.06240; MADAM https://arxiv.org/abs/2010.07839). One 2026 paper uses a 100-vertex benchmark family as the BiqCrunch reference (https://arxiv.org/pdf/2605.07113). My reading: exact SDP B&B is limited to roughly hundreds of binary variables. That is an inference, not a quoted figure.
- **SDP variable fixing (Locatelli et al., arXiv 2211.08911, Math. Prog. Comput.).** B&B for box-constrained nonconvex QP with SDP bounds plus optimality-based cuts. An auxiliary SDP fixes variables at 0 or 1. Fixed variables stay fixed in all child nodes. Instances up to n = 200; fixing cut time 20 to 50 percent, over 30 percent on most n = 200 runs. The authors say they know of no earlier SDP-based fixing.
- For us: n = 200 against our 6,400 to 160,000 means exact B&B is not an option. The reusable idea is the fixing logic below in section 7.

## 3. Rounding a relaxation

- **Goemans-Williamson.** Random hyperplane rounding gives expected cut at least 0.878 times the SDP value, and 0.878 is tight for this SDP (Princeton COS 521 notes, https://www.cs.princeton.edu/courses/archive/fall14/cos521/lecnotes/lec15.pdf). Guarantee depends on the constraint structure (one unit-norm vector per variable).
- **Luo, Ma, So, Ye, Zhang, IEEE Signal Process. Mag. 27(3), 20-34, 2010.** Covers SDR for MIMO detection, beamforming, sensor localization, MRI. Author copy: https://www1.se.cuhk.edu.hk/~manchoso/papers/sdrapp-SPM.pdf. The PDF would not parse, so I did not verify its stated sample counts or ratios.
- **Samples used in practice (from other papers, not the SPM article).** One MIMO detection study used 100 randomizations. One MISO interference-channel study used L = 1000 (arXiv 1303.2766). Multicast beamforming papers say accuracy rises with L and the best of L candidates is kept, and that worst-case bounds are pessimistic (arXiv 1305.2123, 1407.0004). For MIMO detection with M >= 2, SDR gives a constant-factor approximation with probability tending to 1 exponentially fast (arXiv 1001.5364).
- Key structural fact: in these applications the best of L candidates is scored by the true objective, and L is 10^2 to 10^3. Each candidate costs one cheap evaluation.
- For us: the relaxed field gives a fractional density per pixel. Rounding by thresholds or random draws would yield 10^3 candidates, but each needs a full solve (about one factorization), and a 0.05 percent wide resonance means most candidates would miss the mode. The guarantee does not apply, since our relaxation (one multiplier per pixel, complex field) is not of the unit-norm type. Randomized rounding is cheap to try as an initializer for flip polish, with no expectation of a guarantee.

## 4. Local search with exact low-rank update

- **Precomputed Numerical Green Function (USC, Sideris group, arXiv 2501.18054).** DBS over pixelated microwave structures with the Woodbury identity. Evaluating one tile flip costs O(N_opt). A successful update costs O(N_opt^2) versus O(N_opt^3) for refactoring. Largest case: microstrip-SIW transition, 52x13 tiles (26x13 by symmetry), 6240 Ex/jx and 6123 Ey/jy unknowns, 222 ms per iteration, 3,510x faster than HFSS or CST. Other cases: 4032 unknowns at 84 ms (4,310x), and 3843 at 12 ms (16,600x). No resonant or narrow-band objective is tested; the examples are broadband. Source: https://arxiv.org/html/2501.18054v4
- **Earlier MoM antenna version (arXiv 1902.05975).** Search summary says Sherman-Morrison-Woodbury lets a laptop evaluate millions of mid-size antenna candidates per minute. The PDF would not parse; sizes not verified.
- Tabu search, large-neighbourhood search on resonant electromagnetic objectives: not found.
- For us: the unknown count (6,400 pixels) matches the size of their largest case, so exact per-flip evaluation of LDOS at fixed frequency is cheap. The lack of any narrow-resonance test is the gap. A single flip moves the resonance by more than its width, so the greedy flip sees a landscape of narrow spikes.

## 5. Sharp resonance or band edge under discretization

- **Characteristic-mode topology optimization (arXiv 2502.03985).** Hard thresholding shifts the resonant frequency. The optimized designs keep some loss while the thresholded ones are lossless. A loss-weighting parameter of 0.1 gave the smallest shift. The paper says sharp resonances at small electrical size are sensitive to slight geometry changes.
- **Density-based MoM Q minimization (arXiv 2303.15290).** Hard threshold gives slight frequency shift and performance drop.
- **Optomechanical resonator TO (arXiv 2412.14102).** Intermediate densities persist at large projection parameter. A double filter is applied.
- **Eigenfrequency constraints and mode tracking in structures.** MAC-based mode tracking (Kim and Kim, 1999-2000) and constrained-eigenfrequency TO with a discrete-design method (TU Delft thesis, https://repository.tudelft.nl/record/uuid:b121092a-4b02-4ec1-8888-c2cbe893094d). Repeated eigenvalues need a smooth aggregate such as KS.
- A dedicated "find the mode, then retune after rounding" two-stage method: not found. The closest analogue is the Shaker et al. frequency tracking already in the companion note.
- For us: published practice is to put loss in the optimization and track the mode. No source shows a rounding stage that re-centers frequency by pixel moves.

## 6. Learning-based proposal methods

- **Woldseth, Aage, Baerentzen, Sigmund, Struct. Multidisc. Optim. 65, 294, 2022 (arXiv 2208.02563).** Critical review of neural networks in topology optimization. Finds "few real breakthroughs" and an "overall lack of convincing success." Source: https://arxiv.org/abs/2208.02563
- **IDToolkit (arXiv 2305.18978).** Ten inverse design algorithms compared on radiative cooler, TPV emitter and color filter problems with MEEP verification. I did not obtain the per-family ranking. These are low-dimensional parametric problems, not pixel cavities.
- **Ceviche challenges and invrs-gym (arXiv 2410.24132).** Standard 2D benchmarks with a leaderboard. I found no head-to-head showing RL or generative models beating gradient TO there.
- **Quantum annealing with factorization machines (Kitai et al., Phys. Rev. Research 2, 013319, 2020).** Binary pixel vector, surrogate turned into QUBO, annealer picks candidates. Pixel count not read. Compared against human designs, not against gradient TO.
- Conclusion: I found no evidence that a learned proposal beats gradient topology optimization on a hard pixel benchmark. Nothing found for resonant objectives.

## 7. Using bound duals or the relaxed solution to guide a discrete search

- **Photonics (beyond the companion note).** Molesky, Chao, Amaolo, Rodriguez, arXiv 2504.14083 (the "scraped dual" method): modify the QCQP until primal and dual are strongly dual, infer the geometry, use it as an initial point for adjoint TO. The abstract reports about an order-of-magnitude gain over random initialization for areas above 10 lambda^2. It does not describe fixing pixels or discrete moves. Amaolo et al. (Nanophotonics 2024) extend bounds to multi-material designs, with bounds within factors of unity of inverse designs. Source: https://arxiv.org/abs/2504.14083
- **Integer programming (reduced-cost fixing).** Uses the incumbent value plus an optimal dual of the relaxation to fix integer variables at a bound. A 2026 paper (arXiv 2601.20977, SEA 2026) extends it to "dual-path fixing" that needs only a dual-feasible point. These are for LP/MILP. Source: https://arxiv.org/html/2601.20977
- **SDP fixing.** Locatelli et al. above is the only SDP-based fixing I found.
- Photonics work that fixes decided pixels by dual multipliers and searches the rest: not found.
- For us: the fixing rule needs a gap test of the form "bound minus incumbent". Our gap is 8x, so any rule that certifies a pixel from the gap would fix nothing. A heuristic version is possible: fix pixels whose relaxed density is near 0 or 1 in the relaxed primal, and search the undecided ones. That carries no guarantee.

## Ranked ideas to test

1. **Fix decided pixels from the relaxed primal, then run flip search on the undecided set.** Justification: it shrinks the search space the way fixing does in IP and uses the one thing we hold that other fields lack, the relaxed density. Main risk: the relaxed density at low loss may be uniformly fractional, so few pixels are decided.
2. **Woodbury-based exact flip evaluation at fixed frequency, scored on a Lorentzian-averaged LDOS.** Justification: PNGF reports 6240 unknowns at 222 ms per iteration, and averaging widens the target so single flips do not fall off the resonance. Main risk: no published case of this in a narrow-resonance setting.
3. **Gaussian-style randomized rounding of the relaxed field, scoring about 10^3 candidates, then polish the best few.** Justification: SDR practice uses 10^2 to 10^3 draws and keeps the best. Main risk: each draw costs a solve, and a 0.05 percent wide resonance means most draws score near zero.
4. **Loss-annealed rounding with mode re-centering (characteristic-mode paper plus the companion note's tracking).** Justification: two independent fields report that carrying loss through rounding keeps the thresholded design near target. Main risk: the loss schedule is untested at Im eps 1e-4.
5. **TOBS-style integer step with small move limits on the filtered sensitivity, solved as an ILP.** Justification: it is the one discrete method with published use across many problem classes and it moves many pixels per step coherently. Main risk: the linearization fails when one flip shifts the resonance by more than its width, so move limits must be so small that progress stalls.
6. **Warm-start flip search from the dual-inferred structure of arXiv 2504.14083.** Justification: reported order-of-magnitude gain over random starts in the continuous setting. Main risk: the structure comes out grey, and the gain may not survive binarization.

Not recommended: exact branch-and-bound (n = 200 versus 6,400 and above), Benders, and learned proposals (no benchmark evidence).
