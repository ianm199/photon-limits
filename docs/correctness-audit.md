# Correctness audit of the certified bounds (2026-11-02)

Scope: claims (a)-(e) in the audit brief, the instance files they rest on,
and certifier/. Method: derive each QCQP from the physics, check every file
term by term against an independent forward model, re-prove every certified
number with a second certifier (verify2/), and review certifier/ source.
Code: audit/ (forward models and file checks), verify2/ (second certifier).
Spend: one c8a.8xlarge pod in slot audit, 24 minutes, $0.71 (ledger line
written by `down`; ledger.jsonl is left for its owner to commit).

## Verdicts

| Claim | Verdict | Confidence | Evidence | Falsifier (status) |
|---|---|---|---|---|
| (a) PhysicalBounds.jl puts a factor 2 on the excitation term; coefficient 1 is the physics; corrected bound 0.978645 | Correct | 0.97 | My derivation gives y_r(z_r - y_r) >= 0, so coefficient 1. The Julia code halves the G term (0.5 g_i at both positions) but writes -b_i at both (i,end) and (end,i). An independent forward model reproduces every constraint of g1-modeconv-60x96 as -theta(1-theta) z_r^2 to 3e-14 relative on six designs. The coded file is violated by the Julia design (196 of 800 rows) and by every other design tried (222 to 397 rows). | A physical design that violates the corrected rows, or a rescaling of b that makes the coded rows physical in both design and target regions. Neither exists: the design-region and target-region b would need different factors. (not fired) |
| (b) Per-pixel phase equality Im(conj(y_i) z_i) = 0 is valid and tightens G1 to 0.9770677 | Valid; number re-proven. Not new | 0.95 | The equality rows of g1-modeconv-60x96-im vanish to 2e-15 relative on binary, gray and random designs and are nonzero (8% relative) off the physical set. verify2 re-proves 0.977067725989005 bit for bit. The constraint is the paper's own dropped constraint theta'_{n+i} = theta'_i (2204.05243 Sec. 4.1). Dalklint, Christiansen and Sigmund (arXiv 2410.20375) add it as "cross-correlation constraints" and call it critical; Gertler et al. (2303.17691 SM) and the Miller-Monticone tutorial (2605.24738) note that Angeris et al. dropped it. | A physical design with a nonzero equality row; holds only for real theta, so a lossy contrast would fire it. (not fired) |
| (c) LDOS formulation matches Princeton's after the eta correction (scale 0.915456) | Correct for our discrete model. Agreement with Princeton's number is within modeling uncertainty only | 0.95 (model), 0.6 (third digit vs paper) | An independent FDFD solve with the structure in the operator, with no Green's function, gives eta equal to 1 + scale x^T F_0 x from the file to 3e-15 on all four loss levels and the d = 9 file. Pixel constraints vanish to 3e-15. My source amplitude is 0.9154555816666176 against the file's ...179. P_vac converges to w/8 = 0.785398. | A design whose direct-solve eta differs from the file's objective. (not fired) For the paper comparison: the lambda/40 model overstates a fixed design's eta by 3% against lambda/320, and the source convention moves eta 4% per cell, so 0.6% agreement with Fig. 2a cannot confirm the third digit. |
| (d) Strictly feasible and recovered duals give valid bounds with no R term | Valid bounds. "No R term" holds only when y_nu c_nu = 0 or nu is the normalization row | 0.95 | verify2 re-proves all 38 certificates with correction.applied = false (37 at n = 801 plus the 1600 px one), bit for bit, including 0.9786440519, 0.97864463, 1.6465743, 1.6530915, 1.6531435, 0.9770677 and 0.974795. On G1 files c_nu = R = 2300. 0.97864463 has y_nu = 2.5e-10, so 5.75e-7 of it is R y_nu and it is valid only if R is. R rests on a float64 eigvalsh argument in builder/trace_bound.py, with 1% headroom, not on a certifier. 0.9786440519 and the 1600 px 0.974795 have y_nu = 0 and are R-free. G4 is R-free by construction (nu is the normalization row). | A strict certificate that verify2 cannot prove PSD. (not fired) |
| (e) 1600 px certifies 0.974795 against 0.978644 at 400 px | Number correct. The comparison is not a pure resolution change | 0.9 (number), 0.9 (confound) | verify2 re-proves 0.9747946136319208 bit for bit with y_nu = 0. The 120x192 file matches the forward model at h = 1/120 to 1e-13. But the point-sampled waveguide has 15 rows at h = 1/60 (width 0.25) and 31 rows at h = 1/120 (width 0.2583, 3.3% wider). A fixed design is not converged: the Julia design scores 0.9659, 0.9042, 0.9335, 0.9352 at h = 1/60, 1/120, 1/180, 1/240 (see the grid section). | A fixed-geometry refinement in which the bound moves by less than the fixed-design FOM. Needs bounds at odd multiples (1/180) with the waveguide held at 0.25. (open) |

verify2 agrees with certifier/ on every certified number it could load
(257 certificates). Where certifier/ applied no correction, the two print the
same c^T y (38 of 38). Where it applied one, verify2's smaller margin gives a
lower bound in 208 of 219 cases, by up to 7.1e-4 on G4 at R about 1e6. The
other 11 are badly infeasible duals (bounds 170 to 3,278) where verify2's
1e-7 relative margin is the larger one. Details under "Second certifier".

## Issues, most severe first

1. **The G1 figure of merit is not the one the paper states, and it is not a
   modal power fraction.** The paper (Sec. 4.2) uses a plain selector R. The
   code multiplies the output field and the mode vector by sqrt(1 + contrast).
   With that weight the waveguide modes are no longer orthogonal: modes 2
   and 4 overlap 0.44 in the weighted inner product against 0.015 in the
   plain one. The Julia design scores 0.9659 weighted and 0.8600 unweighted.
   Every G1 number here, and the paper's 0.981, bounds the weighted metric.
   The bound is valid for that metric. It is not a bound on "power in mode 2".
   Falsifier for the impact: an unweighted G1 bound within 0.01 of the
   weighted one (not run; needs one CSDP solve). audit/g1_forward.py.
2. **Model resolution error is far larger than certificate precision.** One
   physical design moves by 3% to 6% under refinement in both families, while
   certificates are tight to 1e-7.
   - G1, Julia design: 0.9659 (1/60), 0.9042 (1/120), 0.9335 (1/180),
     0.9352 (1/240). The G5a 1600 px binary design: 0.9431 at 1/120,
     0.9025 at 1/240.
   - LDOS, my best imchi4 design: 1.6272, 1.6001, 1.5886, 1.5832 at lambda/40,
     80, 160, 320. Differences halve each step (first order), so the
     continuum value is about 1.578, 3% below the lambda/40 value.
   A bound on the lambda/60 or lambda/40 model is a statement about that
   discrete model. Dalklint et al. (2410.20375, mesh study) report the same:
   designs from coarse meshes evaluated on the finest mesh exceed the coarse
   bounds.
3. **The 400 to 1600 px comparison changes the waveguide width.** The slab is
   sampled with the inclusive test |y - 0.5| <= 0.125. It keeps 15 rows at
   n = 60, 31 at n = 120, 45 at n = 180 and 61 at n = 240. Even multiples add a
   row. So the -0.0038 shift mixes refinement with a 3.3% wider waveguide,
   and the 1/120 instance models a different device. The design square also
   breaks at n = 300 (101 x 100 points). Fix: define geometry by cell areas,
   or refine by odd factors only.
4. **certifier/ can certify an invalid bound from a subnormal decimal (A).**
   `assemble.rs` charges underflow as (k+2) 2^-1074 per entry. A decimal
   below 2^-1022 parses with an absolute error up to 2^-1075, and the product
   with y_i multiplies it by |y_i|. Reproduction: audit/certifier-repros/sub.
   It has three 1x1 LP blocks with p* = 0, and the certifier returns
   `certified_objective: -1e-24`. No instance has a subnormal decimal (grep
   over every file in use), so no reported number is affected. Fix: charge
   |coef_i| 2^-1074 per term, or refuse such decimals.
5. **certifier/ can silently misread a short c vector (C).** If c is short by
   exactly five numbers, the next entry line becomes part of c and that entry
   is dropped. Reproduction: audit/certifier-repros/shortc certifies 0. The
   README says a short c is refused. No instance is affected (every c is on
   one line of the right length).
6. **R dependence is not visible in certificates (B).** With nu the trace
   direction (c_nu = R), any certificate with y_nu > 0 is valid only if R is,
   even with correction.applied = false. The output shows c_nu and y_nu but
   not the product or a warning. This matters for the -timing files, whose R
   is a placeholder. No certified number on a -timing file is reported.
   Recommendation: print c_nu y_nu and flag nonzero values; certify the aux
   duals behind R = 2300 and 3100 with certifier/ (today they rest on
   eigvalsh with 1% headroom).
7. **dense-ldos: 4 rho_vac can overflow (A, unreachable).** rho_vac >= 2^1022
   makes phi = -0 and drops the (s,c) term from the matrix and its bound.
   Reproduction: audit/certifier-repros/rho. Real instances have
   rho_vac about 0.66. Fix: refuse a non-finite 4 rho_vac.
8. **Printed bound can sit below the proven bound by under 1 ulp (B).** The
   JSON prints the shortest decimal that round-trips to the rounded-up
   binary64, and `sandwich` reads that decimal as exact. Reproduction:
   audit/certifier-repros/print.
9. **Modeling choices a referee will ask about (G1).** The integral equation
   is open (no PML). The waveguide is a finite slab from x = 0 to 1.6 in free
   space. The source sits at one end and the output column is the last
   column, at the abrupt end of the slab, so the output includes the end
   reflection. These are the paper's choices and the files reproduce them.
10. **Run-local metadata differs in text from the instance metadata.** Some
    runs certified with scale 0.915455581666618 (instance file:
    0.9154555816666179). The difference is 1e-16 relative and in the safe
    direction, but the certificate's meta hash then points at a file outside
    instances/. verify2/recheck.py finds it by hash.

## Physics derivations

**Mode converter.** WaveOperators.jl solves u + k^2 G diag(chi) u = u_inc
with the free-space kernel -(i/4) H0(k r) h^2 and a disc-averaged self term
(the average over a disc of diameter h, rescaled to the cell area). Write
y = theta z on the design pixels with theta in [0, 1] and contrast 10. After
eliminating the waveguide, z = alpha b_d - G_d y and the output is
z_t = alpha b_t + G_t y (G_t carries the minus sign from the Schur
complement). The physical design has one real theta per pixel, so for each
real coordinate r: y_r (z_r - y_r) = theta (1 - theta) z_r^2 >= 0, that is
y_r^2 + y_r (G_d y)_r - b_r y_r alpha <= 0. Coefficient 1. Summing the two
coordinates of a pixel gives Re(conj(y) (z - y)) >= 0, and the cross term
gives Im(conj(y) z) = 0 (claim (b)). The objective is |c^H W z_t|^2 over
||W z_t||^2 with W = diag(sqrt(1 + chi)) on the output column, homogenized
by ||W z_t|| = 1. The files use b_scale 256 (512 at 1600 px) on both b_d and
b_t, which only rescales alpha. The file check confirms that
x^T F_801 x = ||W z_t||^2 and x^T F_0 x = |c^H W z_t|^2 with alpha = 1/256.

**LDOS.** -lap E - w^2 (1 + chi) E = i w J with e^{-iwt}. The dipole power is
P = -(1/2) Re int conj(J) E, so with J = e_s / h^2 on the grid,
P = -(1/2) Re E(r_s). With E = E_inc + G P and P = chi E on filled pixels,
every binary design satisfies conj(P_j)(P_j / chi - (G P)_j - E_inc,j) = 0,
real and imaginary parts. The objective rho_sca = -(1/2) Re (G P)(r_s) is
linear in P. When the files normalize max |E_inc| = 1, P scales by the
source amplitude `scale`, so eta = 1 + scale x^T F_0 x. The normalization
row -sum_j (cos theta Im C_j + sin theta Re C_j) + kappa e_s e_s^T reduces to
X_ss = 1 on the feasible set, and it is the identity direction, so no
external trace bound enters.

## Sandwich checks with independent designs

Every design below was simulated with audit/ code, not with builder/.

| Instance | Design | FOM (my solve) | Smallest certified bound | Margin |
|---|---|---:|---:|---:|
| g1-modeconv-60x96 | Julia L-BFGS (rerun of PhysicalBounds.jl) | 0.9659064 | 0.9786440519 | 0.0127 |
| g1-modeconv-60x96-im | same | 0.9659064 | 0.9770677 | 0.0112 |
| g1-modeconv-120x192 | G5a binary design | 0.9430966 | 0.9747946 | 0.0317 |
| g4 imchi1 | my greedy binary design | 1.5760 | 1.5951233 | 0.019 |
| g4 imchi2 | my greedy binary design | 1.6217 | 1.6465722 | 0.025 |
| g4 imchi3 | my greedy binary design | 1.6279 | 1.6524907 | 0.025 |
| g4 imchi4 | my greedy binary design | 1.6272 | 1.6530915 | 0.026 |

My greedy single-pixel-flip designs reach within 0.3% of builder/'s best
(1.6298 at imchi4) from three starts. Files: audit/ldos_check_imchi*.json,
audit/ldos_best_imchi0.0001.txt.

## Grid and modeling grounding

- A bound on a discretized model bounds that model. It bounds the physical
  device only to within the model's discretization error, and that error is
  3% to 6% here for a fixed design (issue 2). Both families converge at first
  order in h, which is what staircased interfaces give.
- The bound need not move monotonically under refinement. A finer grid
  enlarges the design space, which pushes the bound up, and changes the
  physics of every design, which can push it either way.
- What a referee would want: (1) the same physical geometry at three or more
  resolutions (G1: odd factors 1, 3, 5 so the waveguide stays 0.25 wide;
  LDOS: lambda/40, 80, 160 with d fixed in wavelengths); (2) the bound and the
  best design at each, with a Richardson estimate of the continuum limit and
  its spread; (3) the best coarse designs re-evaluated on the finest grid, as
  Dalklint et al. do; (4) a statement of which quantity is bounded (the
  discrete model's optimum) next to every number.
- Choices that move the numbers: G1 waveguide sampling (issue 3), the
  sqrt(1 + contrast) weight (issue 1), the output plane at the slab end, the
  disc self term. LDOS: source distance (8 against 9 cells, 1.6538 against
  1.5828), PML (G0 moves 1.5e-6 with 40 vacuum and 30 PML cells, per
  docs/g4-ldos-anchor.md), point-dipole normalization by the same grid's
  vacuum LDOS (P_vac converges to w/8, so this is sound).

Runs: audit/g1_refine.py (desktop, h and h/2), audit/g1_refine_pod.py (pod,
h/3 and h/4, runs/20261102T180800Z-c8a.8xlarge-audit-g1-refine; h/5 ran out
of memory in the dense solve and was dropped),
audit/ldos_refine.py (desktop, lambda/40 to lambda/320,
audit/ldos_refine_imchi{2,4}.json).

## Literature

- **Factor of 2.** Not reported anywhere I could find. cvxgrp/PhysicalBounds.jl
  has no issues or PRs and no commit since 2023-05-25. arXiv 2204.05243 has v1
  (2022-04) and v2 (2023-06) with no erratum note. The journal version is
  ACS Photonics 10(8):2521 (2023); its page was not reachable, so its numbers
  are unchecked. Dalklint et al. re-implement the method but use a different
  geometry (bound 1.0000 against 0.9993), so they do not bear on the factor.
- **Phase equality.** Published: Dalklint et al. 2410.20375 (Sec. 2,
  thetaConst1), Gertler et al. 2303.17691 SM, Kuang's thesis 2308.08698 (local
  real-power conservation), Miller-Monticone tutorial 2605.24738. Present it
  as restoring a known constraint, not as a new one.
- **Grid convergence.** Dalklint et al. show bounds valid only at their mesh.
  Chao et al. (2504.10469) work at lambda/40 throughout and call
  discretization differences a convergence issue. No group reports a
  bound-against-h study that I found.
- **Princeton LDOS.** No v2 or erratum of 2504.10469. The paper does not
  define d. Their open Dolphindes notebook measures the source gap pixel to
  pixel, a hint toward our 8-cell convention.

## Second certifier (verify2)

verify2/README.md states its guarantee. In short: LP blocks are evaluated
exactly from the decimal text; dense blocks get an a priori assembly bound,
an untrusted LAPACK Cholesky witness, and an exact residual from Ozaki slice
products summed with Sum2. It shares no code with certifier/ and was written
before its source was read.

- Planted bad duals: 114 on the G0 known answers, none certifies below the
  optimum.
- Headline numbers (verify2/results/headline.jsonl, 1600 px in
  verify2/results/g1-120x192-y24_sf.json): every certificate with
  correction.applied = false matches bit for bit: 0.9786440519, 0.97864463,
  0.97864408, 0.97864405, 0.9770677, 1.6465743, 1.6530915, 1.6531435, the eight
  G4 polished duals and 0.9747946. Where a correction applies, verify2 is
  lower: G0 by 4e-9 to 5e-8, G1 CSDP 0.97864405 against 0.97864497, G4 CSDP
  imchi4 1.6530929 against 1.6538060.
- All 286 file-mode certificates on disk at n = 801:
  verify2/results/all_n801.jsonl. 256 certify under verify2, 29 could not be
  re-run because their inputs are gone (superseded theta = 0 G4 builds, the
  -wid y files), and one is a dense-ldos certificate. verify2 refused none.
- At very large R the certifier's default margin, 2^-30 max|F| times R,
  dominates the correction. rmath's coarse 1 lambda Im chi 1e-4 identity
  repair is 15.83 under certifier/ and 5.985 under verify2 from the same
  dual; the 2 lambda one is 2,852 against 594.5. docs/r-reduction.md
  attributes the 15.83 to R; most of it is the margin.
- One disagreement surfaced and was explained: three R-free G4 results
  differed by one ulp until verify2 read the run-local metadata (issue 10).

The certifier/ review (issues 4 to 8) found no defect in the file-mode
assembly for normal-range values, the residual bounds, the Weyl step, the
direct re-check, the strict path (LP entries that are exactly zero are
handled exactly), the SDPA mirroring and duplicate checks, or the dense-ldos
entry formulas, which match the README table.

## Follow-up: LDOS at 1λ against Princeton Fig. 2a

Question: we certify 4.5733051 at 1λ, Im χ 1e-4, but Fig. 2a of arXiv
2504.10469 seems to read about 4.4. A GCD value should sit at or above our
pixel-level SDP, so something does not match.

**Verdict: our 4.5733 is right for the setup the paper states. Princeton's
own public code gives 4.5955 for that setup. The 1λ point in their figure,
about 4.37, sits below their own code's pixel-level dual, so the mismatch is
in the figure, not in our instance.** Confidence 0.85. Falsifier: a stated
1λ setting (L, d, χ, grid, normalization) under which dolphindes gives about
4.37. None of the conventions we could check moves the value that far.

Correction, 2026-11-10: "the mismatch is in the figure, not in our instance" is withdrawn.
An upper bound cannot rule out a smaller upper bound on a different instance, and the
source distance is ambiguous by half a cell, which is worth about 7% here. See the
correction under "Follow-up 2".

- **Their setup matches ours.** The paper (main text, Fig. 2 caption and
  methods) states a 2D TM point source, d = 0.2λ from an L × L region, χ =
  5 + 1e-4 i, λ/40, and η = LDOS over vacuum LDOS. The dolphindes notebooks
  (examples/limits/LDOS_gcd.ipynb, examples/verlan/LDOS_verlan_part1.ipynb,
  git 759ef85) fill in the rest. The PML and the vacuum gap are each 0.5λ (20
  cells). The source sits at pixel cx. The design starts Dx = int(d/dl) = 8
  pixel steps later. The source row is Ny//2, which is design row L/2. J is
  1/dl² at one pixel. η is the total LDOS over the vacuum LDOS on the same
  grid. L is the full side. Every one of these equals our builder's
  convention. The only difference is the PML target reflection: e^-30 for
  dolphindes against 1e-8 for us.
- **Our 1λ instance matches my FDFD.** G, E_inc, g_src, ρ_vac and the scale
  of instances/dense/ldos-L1 agree with audit/ldos_forward.py to 1.5e-14. η
  of test designs from a full solve agrees with the file data to 5e-15.
  Script: audit/ldos_L1_check.py.
- **The PML difference does not matter.** I rebuilt the 1λ, Im χ 1e-4
  instance from my FDFD with dolphindes' PML (ln R = -30) and solved it with
  ipm/ldos_ipm.py. The dual gives η = 4.573307 and the primal 4.573286, equal
  to the certified 4.5733051 within 2e-6. (runs/20261102T185000Z-c8a.8xlarge-audit-l1-princeton)
- **Their code and our SDP agree at 0.5λ.** dolphindes' Newton iterative
  splitting to pixel level (audit/dolphindes_pixel_dual.py, the notebook
  recipe) gives the following:
  - Their notebook case (χ = 4 + 1e-4 i, L = 0.5λ, d = 0.1λ): LDOS
    1.5328753. The notebook prints 1.5328761. That is η 1.94569, against
    1.944885 from our IPM on my FDFD build of the same case
    (audit/princeton-nb). Theirs is 0.04% above ours, as it must be.
  - The Fig. 2a setup at 0.5λ: η 1.655647, against our certified 1.6530915
    (0.15% above).
- **At 1λ their code gives 4.5955.** The pixel-level dual of dolphindes for
  χ = 5 + 1e-4 i, d = 0.2λ, L = 1λ is η = 4.595511. That is 0.5% above our
  4.5733, which is again the right side: their Newton stop is looser, and our
  IPM primal (4.573286) pins the SDP value from below.
- **Our reading of the figure is not off.** I calibrated the axes from the
  tick marks: 10^0 at y = 1485.5, 420 px per decade, and 303 px per λ. The
  dashed curve is a polyline with vertices at L = 1, 1.25, 1.5 and 2. Line
  fits on both sides of the L = 1 vertex give 4.35 to 4.39. The 0.5λ value is
  about 1.68. η = 4.57 would sit 8 px above the drawn vertex, against a
  reading error of about 2 px. Files: audit/fig2a_measure.py,
  audit/fig2a_trace.py and audit/fig2a_readout.txt.
- **What could make the figure low.** GCD can only reach values at or
  above the pixel dual, provided every evaluated multiplier keeps Z(φ)
  positive semidefinite. The paper reports no such check. At Im χ 1e-4 and
  1λ, Z is nearly singular (tr X* about 1.2e6), so an evaluation at a
  slightly indefinite Z would report a value that is too low. A different
  unstated setting for that point (a different d or χ, or another grid)
  would also explain it. We cannot tell these apart from the paper.
- **Earlier statements to correct.** docs/l1-ldos-route.md calls the gap
  "1.7σ" against 4.4 ± 0.1 and suspects geometry or figure reading. Neither
  is the cause. The geometry matches, and the figure reads 4.37 ± 0.03.
  docs/g4-ldos-anchor.md's 0.5λ anchor (1.663 to 1.67) stands, and so does
  its 0.6% agreement.

Spend: c8a.8xlarge, slot audit, 34 min, $0.98.

## Follow-up 2: why the Fig. 2a 1λ point sits at 4.37

Question: Fig. 2a of arXiv 2504.10469 plots about 4.37 at 1λ (χ = 5 + 1e-4 i,
d = 0.2λ, λ/40). The certified pixel-level optimum for that setup is
4.5733051, and dolphindes gives 4.5955. Which of three explanations holds: a
numerical slip in GCD, a different setting for that one point, or something in
the published code?

**Verdict: no stated setting and no public code reproduces the point. The
code that made the figure is not public, so a slip in that code and a
one-point setting change remain open.** The public GCD cannot report 4.37 at
the stated setup. A curve-wide change of d, Re χ or Im χ fits the 1λ and 0.5λ
points poorly. A change to the 1λ point alone, such as a design square one
pixel short, fits both. The page's claim stands. The 1λ
point is not a valid ceiling for the setup the paper states. Confidence 0.9.
Falsifier: a released script or data file for Fig. 2a that produces 4.37
under the stated setup.

**Correction, 2026-11-10: the 0.9 is too strong.** What is established is narrower: on
our reconstruction of the setup, 4.37 is below the relaxation optimum, which lies in
[4.5729808, 4.5733051] (docs/matched-1l-bracket.md). The paper does not define d. Our
instance puts the source 8 cells from the nearest pixel centre, which is 7.5 cells
(0.1875λ) from the design's edge. The table below shows one cell of distance moving the
optimum about 15%, so half a cell is worth about 7%, the size of the gap. The paper's
Fig. 5 also gives 864 to 1,052 at 4λ where Fig. 2a gives about 1,300, so its figures do
not share one setting. An instance difference is the leading explanation (0.5); a figure
or convergence issue on their side is at 0.3. Only the authors' script decides it
(docs/review-2026-11-10-publication-assessment.md, section 3.4).

- **The figure predates dolphindes' GCD.** arXiv lists one version of the
  paper, submitted 14 Apr 2025. On that date, github.com/physical-design-bounds/dolphindes
  had 9 commits and only a BFGS optimizer. It had no QCQP limits code and no
  LDOS example. Its first GCD commit is ec2d8a6 (13 Jun 2025). No branch holds
  a Fig. 2a script or data. The verlan notebooks use a 3λ, χ = 4 example. The
  journal version (Opt. Express 34, 7337, 2026) was not checked, because
  Optica serves a bot challenge to scripted downloads. Confidence 0.95.
  Falsifier: a pre-April-2025 release of the GCD code somewhere else.
- **Later fixes do not touch this setup.** PR #55 ("gcd_bug_fixes", 30 Jul
  2026) changes how GCD normalizes its new constraint. PR #51 fixes the
  Hessian of the PSD-boundary penalty. Both affect convergence. Neither can
  move a bound below the pixel dual. The December 2025 "area scaling" commits
  are for the polar grid.
- **Explanation 1, a numerical slip in the public GCD: ruled out for the
  public code.** audit/princeton_gcd_psd.py runs dolphindes 759ef85 GCD with
  the LDOS_gcd notebook settings: 10 constraints, 50 iterations, gcd_tol 1e-2,
  Hilbert–Schmidt metric, dense QCQP. Every dual evaluation gets an
  independent fp64 Cholesky of Z, plus an exact smallest eigenvalue at each new
  low, at each value below 4.5733, and at every 10th evaluation.
  - At 1λ (pod): 4646 evaluations, 960 eigen-checked. Cholesky never failed
    and no eigenvalue was negative. The smallest λ_min/λ_max was 1.1e-8. The
    lowest reported value was η = 25.22. The run stopped at the iteration cap
    with η = 25.26, more than 5× the pixel optimum. Its gcd.log prints raw
    LDOS; η = value / 0.787831.
  - At 0.5λ: 1031 evaluations, no indefinite Z. The final η is 1.6842 on the
    desktop and 1.6855 on the pod, against 1.687 read from the figure. The
    stated setup reproduces the figure at 0.5λ. The endpoint moves 0.1% with
    BLAS rounding.
  - So the public GCD with notebook settings lands far above 4.57 at 1λ. The
    paper says its GCD ran "until the dual bound converged". That run used
    other settings or other code, and that code is the only place a slip could
    have happened. Confidence that the public GCD cannot produce 4.37: 0.9.
    Falsifier: a run of the public code that reports a value below 4.5733.
- **Explanation 2, a different setting for that one point: no single knob
  fits.** Each instance below was rebuilt with audit/ldos_spec_knobs.py
  (ln R = -30) and solved with ipm/ldos_ipm.py at λ/40 unless stated. The
  table gives the pixel-level SDP optimum, which is the lowest value a GCD
  could reach.

  | Change from the stated setup | η (pixel SDP) |
  |---|---|
  | none | 4.5733 |
  | d = 7 cells (0.175λ) | 5.3798 |
  | d = 9 cells (0.225λ) | 3.9739 |
  | d = 10 cells (0.25λ) | 3.5187 |
  | Im χ = 1e-3 | 4.4582 |
  | Re χ = 4 | 3.1317 |
  | L = 39 cells (0.975λ) | 4.0675 |
  | λ/20 grid | about 5.9 (not converged; primal 5.88) |

  - Im χ = 1e-3 is ruled out: its optimum, 4.458, sits above 4.37.
  - A coarser grid and a closer dipole raise η, so both are ruled out.
  - d = 9 or 10 cells, Re χ = 4, and a 39-cell design all sit below 4.37. A
    GCD that stopped 7–40% above the optimum could print 4.37 for any of them.
    Princeton's 2λ and 3λ points sit 14% above ours, so a 7% overshoot is
    possible.
  - Applied to the whole curve, each of these changes also lowers the 0.5λ
    optimum: 1.5822 for d = 9 cells, 1.5383 for Re χ = 4, and 1.6193 for a
    design one cell short (19 cells). The stated setup reproduces the
    figure's 0.5λ point (GCD 1.684 against 1.687, from an optimum of 1.6531).
    Matching 1.687 from 1.58 or 1.54 would need GCD to sit 7–10% above the
    optimum at 0.5λ, where it sits 2% above at the stated setup. So a curve-wide
    d or Re χ change fits poorly. A change to the 1λ point alone fits both
    points. A design side truncated to 39 cells is one way to get that, for
    example int() of a float L slightly below 1. This is a guess with
    confidence 0.2. Nothing in the paper or the repo supports it.
  - Im χ = 1e-3 barely moves 0.5λ (1.6525), which leaves it ruled out by its
    1λ optimum alone.
  - Not tested: a finer grid (λ/60 is n = 3600, about 11× the cost). The PML
    was already shown not to matter.
- **Explanation 3, notebooks and history: nothing for Fig. 2a.** The figure
  in the arXiv source (figures/scaling.pdf) is a 5400×1800 raster inside an
  Illustrator file, so it carries no exact curve data.
- **Runs.** runs/20261102T235201Z-desktop-princeton-1l (desktop GCD checks,
  controls, the 0.5λ knob solves). runs/20261103T001722Z-c8a.16xlarge-princeton-1l-gcd-L1-hs (full
  1λ GCD). runs/20261103T002922Z-c8a.16xlarge-princeton-1l-*-x1e5 (knob
  sweep). runs/20261103T001722Z-c8a.16xlarge-princeton-1l-d9 (d = 9 cells).
  The other first-pass runs used the default IPM start and stalled near a
  relative gap of 0.1. Their README.txt files say so. The 1λ knob instances
  converge only from large starting scales (--x0 1e5 --s0 1e3).

Spend: c8a.16xlarge, slot princeton, 30 min, $1.76.

### Journal version checked (2026-11-03)

The Optics Express version (vol. 34, no. 5, pp. 7337–7350, 9 Mar 2026,
doi 10.1364/OE.585505) has the same Fig. 2a and the same caption setup (d =
0.2λ, χ = 5 + 1e-4 i). Read from a 600 dpi render of page 6 with
`audit/fig2a_measure_journal.py` (tick-calibrated, 244.5 px per decade): the
local dual bound reads 4.33 to 4.36 at 1λ and 1.68 at 0.5λ, matching the
arXiv reading (4.35 to 4.39, 1.687). The journal did not correct the 1λ
point, so the Follow-up 2 verdict stands. The PDF itself is not in the repo.
