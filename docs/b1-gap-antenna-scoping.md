# B1 scoping: a ceiling for GaP nanoantenna decay rates

Date: 2026-11-09. Scoping pass for step B1 in `docs/3d-plan.md`. Instance specs come from
`docs/lit-review/2026-11-05-antenna-instances.md`. New code: `research/3d/b1_disk.py`.
Pod spend: $19.10 across three AWS pods in slot `b1` (Spend, at the end).

## Answers

1. **First target: Mignuzzi's 440 nm disk.** The 708 design is that disk with material cut
   away, so the disk cylinder (440 nm across, 50 nm thick) contains it exactly. The figure of
   merit is the vacuum-normalized total LDOS at one frequency. The background is vacuum. The
   dipole sits at the centre at mid-height. All four match our builder with no simplification.
2. **Loss: lossless, χ = 9.** Both papers model GaP as lossless with ε ≈ 10. Aspnes and
   Studna tabulate k = 0.000 near 640–700 nm. A ceiling holds only at the χ it was computed
   for, so the lossless number is the headline. A lossy run answers a different question (a
   real film).
3. **The builder takes the instance today.** The disk region, a source inside it and a keep-out
   were about 200 lines on top of `x2.green_problem`. The 8 nm slit is the problem. Containing
   it needs voxels of 8 nm or less: 17,199 voxels and 51,597 complex unknowns. That is ten times
   past what the dense route has run.
4. **Certified ceiling on a region that contains the 708 device: 3,736.14.** At h = 8 nm the
   mirror-symmetric region holds Mignuzzi's perforated disk, slit included (section 6). Its
   per-component ceiling certifies at **3,736.14** on all eight blocks. Mignuzzi's 708 is 19%
   of that number, but the two values come from different models: 708 from their FDTD mesh, the
   ceiling from our 8 nm voxel grid. So the ratio is not yet a statement about headroom
   (review of 2026-11-10, `docs/review-2026-11-10-publication-assessment.md`, section 3.7).
   Three things are missing:
   - a voxel version of their device scored on our grid;
   - the ceiling refined in h at a fixed emitter-to-material distance (each grid so far uses
     its own smallest keep-out, so h and the keep-out change together);
   - a measure of how loose the per-component relaxation is at χ = 9.
   - The best design scored on this grid so far is the plain split disk with an 8 nm slit:
     162.19.
   - Earlier ceilings on coarser grids, which do not contain the device, are below. On a model
     with 16.7 nm voxels, the
   per-component ceiling certifies at **51.76, 209.74 and 723.50** when material is kept at
   least 35.4, 20.4 and 11.8 nm from the dipole. The 708 design keeps material only 4 nm away,
   so none of these bound it. They do say that in this model, reaching 708 needs material
   closer than 20.4 nm to the dipole.
   - An earlier ESTIMATE of 8,000–11,000 at a 4 nm gap is **withdrawn** (section 5). It held the
     grid fixed, and the symmetric runs show grid refinement pulling the ceiling down about as
     fast as a smaller keep-out pushes it up.
5. **The mirror split is built and certified** (section 5). It splits the instance into eight
   blocks, solves and certifies each, and matches the unsplit solver to 7e-12 on the same
   region. On the symmetric region it certifies **850.24** at h = 25 nm and **789.89** at
   h = 16.7 nm. The h = 8 nm run gave answer 4's 3,736.14 for $15.49.

## 1. Which instance

| Candidate | Region contains the device? | Figure of merit | Background | Source | Verdict |
|---|---|---|---|---|---|
| Mignuzzi 708, 440 nm disk | Yes, exactly: the design is the disk minus a double hole | Total LDOS / vacuum, single frequency | Vacuum | Centre, mid-height | **First target** |
| Mignuzzi ~800, 530 nm iterated design | Unknown: the starting region is not stated, only the final 530 nm width (figure label) | Same | Vacuum | Same | Second; region is a guess |
| Mignuzzi Fig. 4, 1 × 1 µm slab | Yes for every design there | Radiated power of circular dipoles, quadrupoles, three dipoles | Not stated | Not a point dipole | Mismatched figure of merit |
| Vidal 2024, 660 × 510 nm bowtie | Only if the region covers the largest fabricated part, 765 × 590 nm (SI Table S1) | Measured: brightness. Simulated: LDOS read off a colorbar, normalization not stated | Uniform n = 1.41 | Centre of the gap | Not a first target |

- **The 708 wavelength.** Fig. 3b puts the perforated disk's peak near 640 nm (read off the
  figure). A single-frequency ceiling at λ bounds every design at λ, so the comparison runs at
  640 nm. The disk is then 0.69λ across and 0.078λ thick.
- **Dipole orientation.** In-plane, across the slit, from the arrow in Fig. 3a. The text does
  not say. We use x.
- **Why not Vidal first.** Their headline is brightness, E ≈ γPF / (1 − η0 + η0P) with η0 =
  0.08 (SI Eq. 5). As P grows, E tends to γF/η0 = 12.5 γF. At their simulated P ≈ 15 (30 nm
  gap), E = 7.1 γF. So an infinite Purcell factor raises brightness by at most 1.77×. The
  measured 63–93× is set by the excitation enhancement F and the collection factor γ. An LDOS
  ceiling cannot bound it. A Vidal point needs a ceiling on F at 635 nm as well.
- **A useful property of Vidal's instance.** A uniform background of index nb maps exactly to
  vacuum at wavelength λ/nb with χ' = ε/nb² − 1. For GaP in n = 1.41 that is χ' ≈ 4.0. Our
  per-voxel bounds are tight at χ = 5 (`research/3d/README.md`: 0.03–6% above designs). So the
  Vidal design LDOS is the instance where a tight ceiling is most likely. It needs the
  normalization of their Fig. 1 confirmed first.

## 2. Loss

| Source | Wavelength | n | k | χ = ε − 1 |
|---|---|---:|---:|---|
| Aspnes & Studna 1983, bulk (refractiveindex.info `Aspnes.yml`) | 619.9 / 652.5 / 688.8 / 729.3 nm | 3.334 / 3.295 / 3.262 / 3.234 | 0.000 at all four | 9.96 + < 0.0033i at 640 nm (interpolated) |
| Jellison 1992, bulk (`Jellison.yml`) | 640 / 700 nm | 3.310 / 3.257 | −0.001 / 0.000 (noise) | 9.96 / 9.61 |
| Khmelevskaia 2021, epitaxial film on sapphire (`Khmelevskaia.yml`) | 640 / 700 nm | 3.319 / 3.251 | 0.00369 / 0 | 10.01 + 0.0245i / 9.57 |
| Mignuzzi 2019, Vidal 2024 | — | ε ≈ 10 | lossless by assumption | 9 |

- **Choice: χ = 9, lossless.** The comparison is with Mignuzzi's computed 708, which used ε ≈ 10
  and no loss. The ceiling must use the same material. A ceiling is computed at one χ. It does
  not bound designs at another χ, so a lossy run cannot stand in for the lossless one.
- **Real GaP has ε ≈ 11 at 640 nm.** Aspnes gives n = 3.31, so χ ≈ 9.96. The papers' ε ≈ 10
  understates it by 10%. For an atlas row about real devices, run χ = 10 as a second number.
- **What loss does.** Khmelevskaia's film gives Im χ = 0.025 at 640 nm and zero at 700 nm.
  Loss of that size turns the total LDOS into total minus absorbed. In 2D it cut the ceilings
  16–33× at 2–3λ (`docs/design-floors.md`: 205 and 687 at Im χ = 1e-4 against 12.7 and 20.7 at
  1e-2). At 0.7λ the effect should be smaller, because radiation dominates. This is untested.
- **Bandwidth averaging.** Mignuzzi's numbers are single-frequency peaks of a Q ≈ 10 mode. A
  bandwidth-averaged ceiling (Chao et al. 2209.08668) is finite even without loss, but it needs
  a complex-frequency builder (B2's gap). It also changes the figure of merit. It would compare
  with their curve averaged over the same band, which needs their design re-simulated.

## 3. The builder, voxel counts and code gaps

`research/3d/b1_disk.py` builds the instance:

- The region is every Yee voxel whose cell meets the disk. So the voxel union contains the disk.
  The layer count is odd, and its total thickness is at least 50 nm, so the dipole is at the
  mid-plane of both the region and the device.
- The dipole sits on the Ex edge of the centre voxel. That voxel is always removed, because the
  dipole sits in air. A keep-out of d nm removes every voxel with a component closer than d.
  Larger keep-outs are subsets of one G0 build.
- Each keep-out saves an x2-format problem, so `voxel_ipm.py`, `global_dual.py` and `x6.py`
  run on it unchanged.
- Before saving, it checks the dense model against independent FDFD solves on the full disk,
  on the disk split by a one-voxel slit through the dipole, and on a random design.

**The nearest material is h/√2 from the dipole.** Removing the source voxel leaves the Ey
edges of the neighbouring voxels at (−h/2, ±h/2) from the dipole. So the grid sets the smallest
keep-out.

Voxel counts. The layer count is the smallest odd number whose thickness covers 25 nm on each
side of the dipole. "Nearest" is the nearest material to the dipole.

| Region | λ used | λ/32: h, layers, voxels, nearest | λ/48: h, layers, voxels, nearest |
|---|---|---|---|
| Mignuzzi disk 440 nm | 640 nm | 20.0 nm, 3, 1,287, 14.1 nm | 13.3 nm, 5, 4,585, 9.4 nm |
| Mignuzzi disk 440 nm | 700 nm | 21.9 nm, 3, 1,071, 15.5 nm | 14.6 nm, 5, 3,885, 10.3 nm |
| Iterated design, 530 nm disk | 705 nm | 22.0 nm, 3, 1,527, 15.6 nm | 14.7 nm, 5, 5,465, 10.4 nm |
| Iterated design, 530 nm square | 705 nm | 22.0 nm, 3, 2,028 | 14.7 nm, 5, 7,220 |
| Fig. 4 slab, 1 × 1 µm | 700 nm | 21.9 nm, 3, 6,627 | 14.6 nm, 5, 24,500 |
| Vidal 660 × 510 nm, n = 1.41 | 461 nm in the medium | 14.4 nm, 5, 8,695 | 9.6 nm, 7, 26,950 |
| Vidal 765 × 590 nm (largest part) | 461 nm in the medium | 14.4 nm, 5, 11,550 | 9.6 nm, 7, 35,721 |
| Mignuzzi disk, slit contained | 640 nm | λ/80 (h = 8 nm): 7 layers, 17,199 voxels, 51,597 complex unknowns | — |

The run in section 4 sits between these two columns: λ/38.4 (h = 16.7 nm, three layers of
exactly 50 nm), 1,778 voxels. Its costs, measured on a c8a.8xlarge:

| Step | Size | Wall | Peak memory |
|---|---|---|---|
| G0 build (MKL PARDISO, 16 threads) | 793k FDFD unknowns, 5,335 right-hand sides | 679 s (factor 84 s, solves 591 s) | 25 GB |
| Per-component IPM, 10 threads | 5,208–5,334 complex unknowns | 2,476–2,913 s, 71–84 iterations | 10 GB |
| `certify dense-ldos` | same | not timed separately; inside the wall times above | — |

**Code gaps.**

- **The slit.** No grid at λ/48 or coarser contains Mignuzzi's device. Its material is 4 nm
  from the dipole, and those grids keep it 9–16 nm away. Containing it on a uniform grid takes
  h ≤ 8 nm. A dense per-component IPM at 51,597 unknowns has a 103k × 103k Schur matrix (85 GB),
  and the G0 build is a 3.1M-unknown FDFD factorization with 51,597 right-hand sides.
- **Mirror symmetry is the way in (now built, section 5).** The disk and the x dipole are
  symmetric under the three axis mirrors. The per-component constraints do not depend on how Yee edges are grouped into
  voxels (`research/3d/x2.py` docstring). So if the region is chosen per component, mirror-
  symmetric about the dipole, the dual can take symmetric multipliers and the problem splits
  into eight blocks of about 6,500 unknowns. That is the size run here. Missing: the per-component
  region, a G0 build from one orbit's columns, a block IPM, and a block mode in the certifier.
  A4 needs the same split, so this work serves both.
- **The global dual for lossless material.** `global_dual.py` returns no bound at χ = 9. Its
  start point assumes the anti-Hermitian part of U = χ⁻¹ − G0 is negative definite. With no
  loss that part is −Asym(G0), whose largest eigenvalue sits at +1.6e-9 (zero within roundoff).
  The global constraint inside `voxel_ipm.py` works: 364.5 on the coarse model.
- **`research/3d/select.py` shadows the standard library `select` module.** Any script in
  `research/3d/` that imports `subprocess` fails under the desktop's Python 3.14. The pod's
  3.12 is unaffected. `b1_disk.py` works around it.
- **Uniform background.** Vidal's n = 1.41 needs only a rescaled wavelength and χ' (above), so no
  code. Neither paper's simulated instance has a substrate.
- **Wavelength sweep.** The ceiling at each λ is a separate G0 build. A 640–705 nm sweep is a
  loop over builds.

## 4. The numbers

Predictions, written before each run:

- P1. The full disk on the coarse model scores 1–3, since Mignuzzi report "never larger than
  ∼ 2" for the full disk.
- P2. The coarse per-component ceiling is finite and lands between 5 and 300.
- P3. At the coarse model's 35 nm keep-out the ceiling falls below 708.
- P4. On the finer model, the ceiling at the same 35 nm keep-out lands within a factor of 2 of
  the coarse value.
- P5. With the keep-out at the finer grid's minimum (11.8 nm), the ceiling lands in 300–3,000,
  and above 708. The guess was a power law between d⁻¹ and d⁻² from the 35 nm value.

### Fine model: h = 16.7 nm, three layers, λ = 640 nm

1,778 voxels at the smallest keep-out, χ = 9, x dipole. FDFD box 75 × 75 × 47 with 0.25λ
margin and 12 PML cells. Vacuum LDOS on this grid is 1.0034 × the continuum value. Build:
`runs/20261109T140235Z-b1-g2-640`. Ceilings: `runs/20261109T1420{50,53,55}Z-b1-g2-640-comp-ko{0,20,35}`.

| Nearest material | Voxels | Per-component ceiling (certified) | Raw dual | Certifier δ |
|---:|---:|---:|---:|---:|
| 11.8 nm | 1,778 | **723.4999** | 723.4962 | 1.2e-8 |
| 20.4 nm | 1,770 | **209.7386** | 209.7354 | 1.7e-10 |
| 35.4 nm | 1,736 | **51.7632** | 51.7625 | 1.3e-11 |

Designs on the same model, at the 11.8 nm keep-out (dense and FDFD agree to 1.2e-14 or better):

| Design | LDOS enhancement |
|---|---:|
| Full disk minus the source voxel (a 16.7 nm air cell around the dipole) | 7.047 |
| Disk split by a 16.7 nm slit through the dipole, across it | 79.138 |
| Random half fill | 5.927 |

- The ceiling grows as d^-2.25 between 11.8 and 20.4 nm and as d^-2.55 between 20.4 and 35.4 nm.
- The best floor here is the plain split disk, 79.1. No optimizer ran on this model. The
  primal has rank 5, so the relaxation is not tight at 11.8 nm. The true optimum is somewhere
  in 79–723.
- The plain split disk scales as w^-1.85 in slit width w (10.33 at 50 nm on the coarse model, 79.1
  at 16.7 nm). Extended to 8 nm that is about 310. **ESTIMATE**, given for scale only: it puts
  Mignuzzi's shaped double hole about 2.3× above a straight slit of the same width.

### Coarse model: h = 50 nm, one layer, λ = 640 nm

76 voxels (the disk's 77 minus the source voxel), nearest material 35.4 nm. FDFD box 43 × 43 ×
31. Runs: `runs/20261109T135131Z-b1-g1-640` (build), `runs/20261109T135157Z-b1-g1-640-bounds`
(ceilings), `runs/20261109T140320Z-b1-g1-640-x6` (designs).

| Quantity | Value | Status |
|---|---:|---|
| Full disk minus the source voxel | 1.8129 | Dense and FDFD agree to 7e-16 |
| Disk split by a 50 nm slit through the dipole | 10.330 | Dense and FDFD agree to 7e-16 |
| Best binary design, 16 starts (`x6.py`) | 86.116 | FDFD re-score agrees to 1.3e-15 |
| Ceiling, full 3×3 voxel constraints | 141.01 | Uncertified |
| Ceiling, per component | 198.19 | Certified |
| Ceiling, one global constraint | 364.50 | Uncertified |

**The coarse model is grid-dominated.** At the same 35.4 nm keep-out and the same 50 nm
thickness, refining h from 50 to 16.7 nm cut the certified ceiling from 198.19 to 51.76. The
coarse design floor (86.1) also sits above the fine ceiling, so the two models describe
different physics. Only the fine model's numbers belong in a comparison.

### Against the published numbers

| Published | Value | Placement |
|---|---:|---|
| Mignuzzi perforated disk (computed) | 708 | 19% of the certified 3,736.14 on the h = 8 nm symmetric region, whose outline contains it (section 6). The two numbers come from different grids, so the ratio is not a headroom figure yet (answer 4). Coarser grids cannot contain the device: its material is 4 nm from the dipole |
| Mignuzzi iterated design (computed) | ~800 | Region not stated; same gap problem |
| Vidal fluorescence (measured) | 63–93× | Brightness, not LDOS. An LDOS ceiling bounds it only through a factor of at most 1.77 |

## Claim ledger

| # | Claim | Confidence | Falsifier | Rung | Verdict |
|---|---|---:|---|---|---|
| B1-1 | The dense model is exact with the source inside the region | 0.9 | Dense LDOS off an FDFD forward solve by more than 1e-12 on any design | 3 | **Confirmed**: 2e-16 to 2e-15 (coarse, four designs), 3e-15 to 1.2e-14 (fine, three designs) |
| B1-2 | The coarse full disk scores 1–3 (Mignuzzi: "never larger than ∼ 2") | 0.7 | Outside 1–3 | 3 | **Confirmed**: 1.81. On the fine grid the same design scores 7.05, because the removed source voxel becomes a small air cell inside the dielectric. That design differs from Mignuzzi's full disk |
| B1-3 | The coarse per-component ceiling is finite and lands in 5–300 | 0.6 | A failed solve, or a value outside 5–300 | 3 | **Confirmed**: 198.19 certified |
| B1-4 | With material kept 35 nm away, no design in the disk beats 708 | 0.5 | A ceiling above 708 at a 35 nm keep-out | 3 | **Confirmed on both models**: 198.19 (coarse) and 51.76 (fine), certified |
| B1-5 | The fine ceiling at 35 nm lands within 2× of the coarse one | 0.5 | A ratio above 2 | 3 | **Refuted**: 3.83×. The coarse grid overshoots |
| B1-6 | The fine ceiling at 11.8 nm lands in 300–3,000 and above 708 | 0.55 | Below 708 or outside the range | 3 | **Confirmed**: 723.50 certified, 2% above 708 |
| B1-7 | In the discrete model with 16.7 nm voxels, 708 needs material closer than 20.4 nm to the dipole | Certified for that model | — | 3 | **Holds**: 209.74 certified. Whether it transfers to the continuum or to Mignuzzi's FDTD is open (confidence 0.7). The refinement trend lowers ceilings, which helps it |
| B1-8 | The ceiling at a 4 nm gap is 8,000–11,000 | 0.4 → withdrawn | A certified ceiling at 4 nm outside that range | 3 | **Withdrawn**: it extrapolated in keep-out at fixed h. The symmetric runs (B1-14) show the ceiling at each grid's smallest keep-out flat between h = 25 and 16.7 nm, so h cannot be held fixed |
| B1-12 | Orbit-constant multipliers lose nothing, and the eight-block IPM reproduces the unsplit IPM | 0.85 | Block and unsplit duals differing by more than 1e-8 relative on the same region | 3 | **Confirmed**: 850.0169890246 against 850.0169890188 (7e-12) on 2,238 components; iterates agree to 7 digits at every step |
| B1-13 | `certify dense-ldos` certifies each block unchanged with the uniform identity direction | 0.6 | No phase θ with λ_min(F_ν) > 0 on every block | 3 | **Refuted** at h = 25 nm: the z-even blocks need θ > 0 and the z-odd ones θ < 0, because Asym(G0) has a zero eigenvalue at χ = 9. Fixed with per-row weights (`normalization.w_rows`) taken from an interior dual iterate |
| B1-14 | The certified ceiling at each grid's smallest keep-out keeps rising as h shrinks | 0.6 | A refinement step where it falls | 3 | **Refuted**: 850.24 (h = 25 nm, 17.7 nm) then 789.89 (h = 16.7 nm, 11.8 nm), both on the symmetric region |
| B1-15 | The h = 8 nm ceiling, which contains the 708 device, lands in 600–3,000 | 0.5 | A certified value outside that range | 3 | **Refuted**: 3,736.14 certified, 25% above the top of the range. The flat trend of B1-14 did not continue: going from 11.8 to 5.7 nm nearest material raised the ceiling 4.7× |
| B1-16 | The first h = 8 nm IPM stalled because the objective is 900× larger than at h = 25 nm (max \|g\|/(4ρ_vac) = 8.0e6 against 8.7e3; ρ_vac carries scale²) | 0.75 | V1 with its objective multiplied by 1,000 still taking normal steps | 3 | **Confirmed**: V1 × 1,000 stalled after 4 iterations like h = 8 nm; V1 ÷ 10 and ÷ 1,000 reached 850.0170. `sym_ipm.py` now solves with max \|C\| scaled to 1e3 and scales y back |
| B1-9 | Vidal's measured brightness cannot be bounded by an LDOS ceiling alone | 0.9 | Their Eq. 5 failing to saturate in P | 0 (algebra on their SI) | **Confirmed**: E ≤ γF/η0, at most 1.77× above E at P = 15 |
| B1-10 | `global_dual.py` fails at zero loss because Asym(U) is singular | 0.8 | Asym(U) clearly negative definite on the coarse model | 0 (the run's own output) | **Confirmed**: largest eigenvalue +1.6e-9 |
| B1-11 | A headroom atlas of measured devices against certified per-device ceilings is new | 0.6 (inherited) | A published paper placing measured LDOS against per-device certified bounds | 0 | Not tested. B1's measured device (Vidal) gives brightness, so the B1 row will hold computed designs. This weakens the "measured" half for B1 |

## 5. The mirror split

Code: `research/3d/b1_sym.py` (instance), `research/3d/sym_ipm.py` (block IPM and certificate),
and per-row identity weights in `certify dense-ldos` (`normalization.w_rows`).

**How it works.**

- **Symmetric box.** The ldos3d box drops half node −½ on each axis behind its PEC wall. It is
  therefore off by one half node about any centre. `b1_sym.py` also drops half node n − ½. That
  node sits deep in the PML: its E unknowns are removed and the forward difference into it is
  zeroed. The box is even along x, where the dipole's Ex sits on a half node, and odd along y
  and z. The operator then commutes with all seven mirrors to 3e-17.
- **Per-component region.** A component is in the region when its h-cube meets the disk, it
  lies strictly inside the slab, and it is not the source. Per-component constraints do not
  depend on any voxel grouping, so the region needs none, and this rule is mirror-symmetric.
- **Blocks.** For each irrep ε of the mirror group and each compatible orbit there is one
  adapted unit vector. G0 is block diagonal in that basis, and
  G_ε[:, O] = √|O| U_εᵀ G0[:, j0(O)]. So the FDFD solve needs one column per orbit, about N/8.
  The dipole field lies in ε0 = (odd in x, even in y, even in z).
- **Dual.** The SDP is invariant under the group, so orbit-constant multipliers lose nothing.
  With them, the dual matrix splits into eight blocks of the dense-ldos form. The primal
  constraint of an orbit sums over the blocks that hold it. The Schur matrix has
  2 n_orbits + 1 rows.
- **Certificate.** Each block goes through `certify dense-ldos`. Every block uses the same
  multiplier per orbit and the same κ. The certifier proves λ_min(F_ν,ε) > 0 and F_ε(y'_ε) ⪰ 0.
  With y* = max y'_ε, Weyl's inequality makes every block PSD at y*. So the certified bound is
  the largest per-block value.
- **Identity direction.** The uniform direction failed at χ = 9 (B1-13). F_ν now takes
  orbit-constant weights from a dual-feasible interior iterate of the solver. There
  S = Herm(diag γ K) + t e_s e_sᵀ − C ≻ 0, and C has no P block, so the P block of F_ν is
  positive definite. The final iterate is useless for this, because complementarity makes its
  P block singular. The certifier change is about 40 lines: an optional per-row (w_re, w_im) in place
  of the uniform pair, in the same error model, with a unit test that the uniform rows
  reproduce the old coefficients bit for bit.

**Checks.**

| Check | h = 25 nm (V1) | h = 16.7 nm (V2) | h = 8 nm |
|---|---|---|---|
| Components, orbits, block sizes | 2,238; 373; 196–373 | 6,002; 941; 573–941 | 54,546; 7,607; 6,059–7,607 |
| Operator commutes with the mirrors | 3e-17 | 3e-17 | 3e-18 |
| Source field in ε0; blocks complex-symmetric | 7e-15; 6e-15 | 1.4e-14; 1.4e-14 | 6e-14; 6e-14 |
| Symmetric designs, ε0 block against FDFD | 1e-15 to 1.4e-14 (four designs) | 3e-15 to 1.2e-14 (three designs) | not run (block scores only) |
| Full G0 (every column solved) against the block reconstruction | 6.5e-15 | not run | not run |
| Block IPM against unsplit dense IPM, same region | 850.0169890246 vs 850.0169890188 | not run | not run |
| **Certified, all eight blocks** | **850.2383** (raw 850.0170) | **789.8882** (raw 789.8850) | **3,736.1421** (raw 3,736.1421, δ = 0) |

Runs: `runs/20261109T153653Z-b1-sym-v1`, `runs/20261109T155508Z-b1-sym-v1-cert` (V1 certificate),
`runs/20261109T154011Z-b1-sym-v1-ipm` (dense check), `runs/20261109T155738Z-b1-sym-v2`,
`runs/20261109T160300Z-b1-sym-v2-cert`. The first V2 attempt
(`runs/20261109T154909Z-b1-sym-v2`) was OOM-killed when the design check held two
factorizations at once; the builder now frees the first one.

**Against the voxel route.** V2's 789.89 sits 9.2% above the voxel route's 723.50 on the same
grid. The regions differ: the symmetric rule keeps 6,002 components against 5,334. It adds a
fourth Ez plane, out to ±33 nm, and keeps the components 11.8 nm from the dipole that the
voxel rule dropped on one side only.

**The ceiling at each grid's smallest keep-out barely moves.** It is 850.24 at h = 25 nm
(nearest material 17.7 nm) and 789.89 at h = 16.7 nm (11.8 nm). Refining the grid lowers the
ceiling at a fixed keep-out; at 35 nm it fell 3.8× from h = 50 to 16.7 nm. A smaller keep-out
raises it. Between these two grids the effects nearly cancel. So the earlier extrapolation to
4 nm at fixed h (B1-8) is withdrawn. The h = 8 nm run (section 6) broke the trend: 3,736.14 at
5.7 nm nearest material.

## 6. The h = 8 nm run: a ceiling on the 708 device

At h = 8 nm the symmetric region contains Mignuzzi's device. The excluded source cell is the
8 nm cube around the dipole, and the slit keeps material out of it anyway. The nearest kept
component is 5.66 nm from the dipole. The region has 54,546 components, 7,607 orbits and blocks
of 6,059–7,607 rows. The FDFD box is 122 × 123 × 75 (3.34M unknowns). Vacuum LDOS on this grid
is 1.0008 × the continuum value.

**Result: 3,736.1421, certified on all eight blocks.** Every block certifies with δ = 0 and
d between 1.0e-3 and 2.9e-2. The identity direction comes from the first dual-feasible iterate
(λ_min of its P block 1.0e-3, κ = 3.2).

- **Tightness of the solve.** The solver stopped at the 22:15 UTC deadline after 55 iterations,
  with a relative gap of 9.7e-4. Its primal sits at 3,729.02 with residual 1.5e-13. So finishing
  the solve would lower the ceiling by at most 0.2%.
- **Floors on this grid.** These are ε0-block scores of symmetric designs; at V1 and V2 the same
  scoring matched FDFD to 1e-14. The split disk with an 8 nm slit scores 162.19. The full region
  scores 4.52 and a random half fill 2.96. No optimizer ran here, so the true optimum lies
  somewhere in 162–3,736. The earlier straight-slit ESTIMATE of about 310 at 8 nm (section 4)
  overshot this by 1.9×.
- **Against the trend.** The ceiling at each grid's smallest keep-out was flat from h = 25 to
  16.7 nm (850, 790). Going to h = 8 nm raised it 4.7× (B1-15 refuted). The nearest material
  moved from 11.8 to 5.7 nm. Between those two grids the keep-out effect won.

**Run as built.** One r8a.8xlarge (32 vCPU, 247 GB, $2.56/h), 16:21–22:22 UTC, $15.49.

| Step | Wall | Notes |
|---|---|---|
| G0 build, 7,608 right-hand sides | 93 min | Factor 16 min, solves 77 min (0.61 s per column). The build reports a 192 GB peak; the pod's used memory reached 241 GB of 247. The extrapolation from V1 and V2 said 185 GB |
| First block IPM | 17 min | Stalled after 4 iterations with steps near 2.5e-6 (B1-16) |
| Block IPM, objective rescaled | 3 h 56 min | 55 iterations at 245–345 s each; dual feasible from iteration 4 |
| Direction search and eight certificates | 4 min | 149 s for the direction, 8–13 s per block certificate |

Runs: `runs/20261109T162329Z-b1-sym-h8` (build), `runs/20261109T165134Z-b1-sym-h8-ipm` (the
stall), `runs/20261109T182006Z-b1-sym-h8-ipm2` (the solve), `runs/20261109T221652Z-b1-sym-h8-cert`
(the certificate, from the solve's saved y). The objective-scale tests are
`runs/20261109T1815{59,602,604}Z-b1-v1-cscale-*`. The 7 GB of block G matrices and the instance
npz were not pulled. Each block's spec.json records the SHA-256 of its G, and the build command
in `config.json` regenerates them.

**A faster solver for later: the block IPM on a GPU.** Each IPM iteration at h = 8 nm is about
1e14 floating-point operations of dense complex linear algebra on eight blocks of 6,000–7,600.
The 32-core pod took 245–345 s per iteration on that. An H100 should take 5–10 s, turning the
4 h solve into 10–20 minutes (rough estimate, not measured). `ipm/ldos_ipm_gpu.py` already runs
the dense IPM on CuPy. The block version would reuse its backend with one block on the GPU at a
time. The G0 build stays on CPU: its factorization needs about 200 GB, more than one GPU holds.
The certifier is CPU code, and it took 4 minutes here.

## Spend

| Item | Hours | USD |
|---|---:|---:|
| AWS c8a.8xlarge, slot `b1`, 13:48–15:14 UTC (scoping) | 1.43 | 2.49 |
| AWS c8a.8xlarge, slot `b1`, 15:34–16:13 UTC (mirror split) | 0.65 | 1.12 |
| AWS r8a.8xlarge, slot `b1`, 16:21–22:22 UTC (h = 8 nm) | 6.02 | 15.49 |
| **Total** | | **19.10** |

Ledger lines in `ledger.jsonl`. No Runpod use. The h = 8 nm pod was shut down over SSH,
because the AWS SSO session had expired. It terminates on shutdown, and SSH was refused right
after. The ledger line bills to that shutdown time. A later `down` run, after an AWS login,
deleted the key pair and security group and wrote no second ledger line.
