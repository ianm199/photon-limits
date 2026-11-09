# B1 scoping: a ceiling for GaP nanoantenna decay rates

Date: 2026-11-09. Scoping pass for step B1 in `docs/3d-plan.md`. Instance specs come from
`docs/lit-review/2026-11-05-antenna-instances.md`. New code: `research/3d/b1_disk.py`.
Pod spend: $2.49 (one c8a.8xlarge for 1.43 h, slot `b1`).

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
4. **Certified ceilings, not yet on the device.** On a model with 16.7 nm voxels, the
   per-component ceiling certifies at **51.76, 209.74 and 723.50** when material is kept at
   least 35.4, 20.4 and 11.8 nm from the dipole. The 708 design keeps material only 4 nm away,
   so none of these bound it. They do say that in this model, reaching 708 needs material
   closer than 20.4 nm to the dipole.
   - **ESTIMATE:** the ceiling at Mignuzzi's 4 nm gap is 8,000–11,000. It comes from the d^-2.3
     to d^-2.5 trend between the three certified points, extended threefold. That puts 708 at
     about 1/10 of the ceiling. The grid moved the ceiling 3.8× between h = 50 and 16.7 nm, so
     treat this as an order of magnitude.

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
- **Mirror symmetry is the way in.** The disk and the x dipole are symmetric under the three
  axis mirrors. The per-component constraints do not depend on how Yee edges are grouped into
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
| Mignuzzi perforated disk (computed) | 708 | Not boundable yet: material 4 nm from the dipole. Needs material closer than 20.4 nm in our fine model (certified 209.74 at 20.4 nm). ESTIMATE ceiling at 4 nm: 8,000–11,000 |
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
| B1-8 | The ceiling at a 4 nm gap is 8,000–11,000 | 0.4 | A certified ceiling at 4 nm outside that range | — | **ESTIMATE**, extrapolated threefold from three points on one grid |
| B1-9 | Vidal's measured brightness cannot be bounded by an LDOS ceiling alone | 0.9 | Their Eq. 5 failing to saturate in P | 0 (algebra on their SI) | **Confirmed**: E ≤ γF/η0, at most 1.77× above E at P = 15 |
| B1-10 | `global_dual.py` fails at zero loss because Asym(U) is singular | 0.8 | Asym(U) clearly negative definite on the coarse model | 0 (the run's own output) | **Confirmed**: largest eigenvalue +1.6e-9 |
| B1-11 | A headroom atlas of measured devices against certified per-device ceilings is new | 0.6 (inherited) | A published paper placing measured LDOS against per-device certified bounds | 0 | Not tested. B1's measured device (Vidal) gives brightness, so the B1 row will hold computed designs. This weakens the "measured" half for B1 |

## Next step to a certified B1 number

The cheapest number that bounds the 708 device itself is a per-component ceiling at h ≤ 8 nm
with the eight-way mirror split.

1. **Code (no spend).** A per-component region chosen mirror-symmetric about the dipole, a G0
   build from one orbit's columns, an IPM over the eight symmetry blocks, and a block mode in
   `certify dense-ldos`. Check the split first at h = 16.7 nm against the certified 723.4999.
   The symmetric region differs slightly from the voxel region, so expect agreement within a
   few percent, not to the digit.
2. **G0 at h = 8 nm.** About 3.1M FDFD unknowns and about 6,500 right-hand sides. Scaling the
   measured 793k build by fill (~N^1.33) gives a 150 GB factorization and about 90 minutes. That
   needs an r8a.16xlarge (512 GB, $5.11/h): **about $8**.
3. **Block IPM and certificate.** Eight blocks the size of today's runs, about 80 iterations:
   about 3 h on a c8a.8xlarge: **about $5**.

Total about **$13** of AWS CPU (confidence 0.4 on the build cost; the fill exponent is a guess).
No GPU is needed. Add an h = 12.5 nm run at the 20.4 nm keep-out to test the grid trend
(about $2 more).

A cheaper interim result is available now: section 4's certified curve already says that 708
needs material closer than 20.4 nm on this model.

## Spend

| Item | Hours | USD |
|---|---:|---:|
| AWS c8a.8xlarge, slot `b1`, 13:48–15:14 UTC | 1.43 | 2.49 |

Ledger line in `ledger.jsonl`. No Runpod use.
