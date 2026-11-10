# 3D: from the theory frontier to applications

Plan written 2026-11-05, restructured the same evening. Budget at the start: $238.92 of $300
spent. Results so far: `research/3d/README.md`. Literature: `docs/lit-review/2026-11-05-3d-bounds.md`.

## Roadmap

Phase A establishes the theory state of the art for 3D bounds. Phase B carries that machinery
into devices people build. Each Phase B step reuses Phase A pieces, so the order matters.

### Phase A: theory state of the art

| Step | Goal | Status |
|---|---|---|
| A0 | A verified 3D builder, the three voxel constraint sets measured, the 2D solvers and certifier carried over, a structured full 3×3 IPM | Done. Certified up to 512 voxels; full 3×3 within 0.03–6% of real designs at χ = 5 |
| A1 | Reproduce a published 3D bound: 2008.08168 Fig. 2(b), a ball with χ = 10 + 0.01i, dipole at d = 0.1λ, global and 8-shell constraints, radiated-power objective | Done in a spherical-wave basis: global 4.961 (R = 0.2λ) and 63.33 (0.3λ), 8 shells 20.8; matches the paper and the authors' code. The Yee voxel grid overshoots at χ = 10 |
| A2 | Beat it: a bound on the same ball below their 8-shell value, with our design floor beside it | In progress: zones local in radius and polar angle with pointwise 3×3 weights give about 16 (shells 19.2, paper 20); stable under l_max and radial refinement so far. The source-term fix moved it 0.13–0.18% (15.834 for 4 bands, 15.815 for 8). **Both are now certified in bounded arithmetic on the l ≤ 24, 16-cell model** (15.834058 and 15.815266; `research/3d/zone_certify.py`, reviewed by Codex). A claim about the ball still needs the continuum argument (independent review, `docs/review-2026-11-06-a2-continuum.html`). The pointwise high-frequency test passes with margin. Fixed multipliers transfer cheaply in l_max (+0.02). Radial doublings cost +1.77, +0.27 and +0.07: the 32-cell multipliers, moved along the anchor by a growing backoff, certify 16.121, 16.402 and 16.472 on 32, 64 and 128 cells. Next: a complement (Schur) argument for the radial and angular tails, started from a fine base. Physical design floor: 4.0 from an axisymmetric design optimized for its worst value over f ± 1% (BOR FDFD band minimum 4.007, grid-validated). Meep puts pixelated-mask resonances 0.5–0.9% below BOR after extrapolation, inside that band; a ±2% design at 3.04 holds directly in both solvers. The 6.98 point design is unconfirmed: its 0.9%-wide resonance is narrower than the solver disagreement. The exact layered sphere reaches 3.70. Gap to the zone bound: 4.0×. Bound side (Nov 7): the 16.49 multiplier certifies 16.366016 on 32 cells at l_max 128 on an H100 (16.422843 at backoff 2e-6); at backoff 2e-6 its radial limit is about 16.504 at l_max 24 (float, h² to 512 cells), and the Schur coupling holds at θ_rel 0.41. What remains is the weighted complement enclosure (docs/derivation-2026-11-07-weighted-complement.md). The 3.4 zone mask failed the residual test and is withdrawn |
| A3 | Make A2 publishable: grid refinement, and traced vs per-component vs full 3×3 on the published instance | After A2 |
| A4 | Scale to the 1λ cube (8,000 voxels): symmetric voxels, the order-8 split, a structured certificate, one GPU run | After A3 |
| A5 | High-index tightness: constraints beyond the per-voxel block, where χ = 12 is loose by about 2× | Research, open-ended |

- **What counts as the state of the art.** Published 3D bounds at wavelength scale use one or
  two global constraints or up to 10 spherical shells (2008.08168, 2102.10175). The only
  per-voxel 3D bound has 9 voxels (Lee, 2608.08492). After A2 the claim is concrete: on the
  published instance, our certified per-voxel bound is lower than the published shell bound.
  After A4 it adds scale. After A3 it adds the first measurement of voxel constraint sets,
  which answers the Miller–Monticone tutorial's open question for 3D.
- **A1 and A2 size.** The 2008.08168 ball at R/λ = 0.5 is about 2,100 voxels at λ/16
  (6,400 complex unknowns). Global and shell constraints are a few rows, so A1 is a dense
  solve dominated by n³ products: minutes per iteration on CPU. The per-component set in A2
  has 6,400 rows and is cheap. The full 3×3 set has about 19,000 rows: a 12 GB Schur matrix,
  which needs a 128 GB CPU instance.
- **Coverage gaps.** Morrison et al., PR Applied 26, 034051 (2026), is now read (author copy): its
  SDPs seed designs on a 2D effective-index slice and give no 3D bound. Chao's 2023 thesis and
  the untitled manuscript in preparation cited as ref. [21] of 2610.42003 remain unread. Novelty
  confidence for a computed 3D polar-band bound is 0.65 (`docs/review-2026-11-06-a2-continuum.html`).
- **Device atlas novelty.** Multiport work already compares bounds with measured programmable
  microwave systems (2602.14152, 2608.30729). Novelty rests on certified volumetric LDOS ceilings,
  not on putting a measured device beside a bound.

### Phase B: applications

| Step | Device | Figure of merit to match | Needs from Phase A | Extra work |
|---|---|---|---|---|
| B1 | GaP nanoantennas for single emitters (Mignuzzi 2019: 708 decay-rate enhancement; Vidal 2024: 63–93× measured fluorescence) | Radiated power, single frequency | A1's radiated-power objective; A2's sizes | A source inside or beside a thin region, with a keep-out; instance specs in `docs/lit-review/2026-11-05-antenna-instances.md`. Scoped 2026-11-09 (`docs/b1-gap-antenna-scoping.md`): certified 723.50 / 209.74 / 51.76 on the 440 nm disk at 11.8 / 20.4 / 35.4 nm keep-outs; the eight-block mirror split certifies 789.89 at h = 16.7 nm and **3,736.14 at h = 8 nm, on a region that contains the 708 device** (708 is 19% of it, but 708 comes from another group's mesh, so the ratio compares two models and is not a headroom figure yet; best design scored on that grid 162.19) |
| B2 | Topology-optimized silicon membrane cavities (Albrechtsen 2022: Purcell ≈ 6,000 over a 2 nm band) | LDOS averaged over a bandwidth | A4's scale and symmetry; A5 matters, because silicon is the loose case | The source in an air gap inside the region; a complex-frequency builder; a slab region of about 4,800 voxels |
| B3 | Integrated silicon photonics on SOI (mode converters, demultiplexers) | Transmission | A4 and beyond | A substrate Green function, a transmission objective, 10⁴–10⁵ voxels |

- **The application sentence.** Each B step ends in one line a device engineer can use: "no
  structure of this material within this footprint can beat X, and the best published
  device reaches Y."
- **The deliverable: a headroom atlas.** One page that places published devices against
  certified ceilings for their own material and footprint, each with the fraction of the
  maximum it reaches, our own best design as a reference floor, and the grid series behind
  each ceiling. Published comparisons put theory-side designs against bounds on theory-side
  instances (2008.08168, 2504.10469, Yao et al. 2005.05374). Measured devices against
  certified per-device ceilings is likely new (confidence 0.6). The prior-art check is in
  `docs/lit-review/2026-11-05-devices-vs-bounds.md`.
- **What makes a point fair.**
  - Our design region contains the device's.
  - The figure of merit matches theirs: total or radiated, and single-frequency or averaged over
    their bandwidth.
  - The background matches: vacuum, a uniform medium, or a substrate.
  - Measured brightness is not LDOS. Measured points carry their collection and excitation
    factors, or are plotted as design values only.
- **A fair comparison.** Our design region must contain theirs. A ceiling over a smaller
  region does not bound a bigger device.

## Experiments done (A0)

| # | Question | Result |
|---|---|---|
| X1 | Does the 3D Yee FDFD builder give the right LDOS? | Vacuum LDOS converges as h², reciprocity to 1e-15, Mie agreement consistent at χ = 5. The Mie test was weak: staircasing moves the reference by more than the target error (C5 in the ledger) |
| X2 | How much do full 3×3 constraints tighten over per-component and traced? | 11–34% of the excess on 27-voxel cubes; per-component sits 6–28% above the best design at χ = 5, full 3×3 within 0.03–6% |
| X3 | Do the 2D IPM and certifier take 3D per-component instances? | Yes, unchanged (`--gop dense`) |
| X4 | How do cost and margin grow? | Voxel IPM: 4 s (27 voxels) to 255 s (512 voxels) for full 3×3; certificate corrections stay below 1e-3 at χ = 5 |
| X6 | How far below the ceiling is a 3D inverse design? | 0.03% (27 voxels) to 5.8% (125) at χ = 5; 2.1–2.5× at χ = 12, where the relaxation is loose (primal rank) |

## Gate to any GPU run

Every GPU run, at any size, first needs this from cloud CPU:

1. **Correctness at that size.** The instance agrees with a known answer (exactness, a
   published anchor where one exists), and the certificate path works on it.
2. **Measured performance.** A per-iteration time measured on CPU, extrapolated to the target,
   with `predicted_s` and a dollar estimate written down before launch.
3. **A timing probe of 15 minutes or less** on the GPU with the real instance, iterate-matched
   against the CPU run. The long run launches only if the probe matches the prediction; a run
   past 2× its prediction is stopped and diagnosed.

AWS CPU pods are shut down when their work ends, not left to the TTL.

## Gate to the 1λ GPU run (A4)

On top of the gate above, the 1λ cube runs on one GPU once all of these hold:

1. A2 passes on CPU, so the per-voxel bound is anchored to a published instance.
2. The voxel definition is mirror-symmetric, so the order-8 split applies (Capek et al.
   2006.00829 on spurious duality gaps: the dual value stays valid).
3. The certifier reads the structured problem directly. SDPA text would be about 660 GB at 1λ.
   That work goes on its own certifier branch; merging is Ian's call.
4. A fitted cost puts the run near $10 on one H100.

## Cost

- **Phase A on cloud CPU:** a few dollars per step; A2's full 3×3 set needs a 128 GB instance
  for about an hour.
- **The 1λ GPU run:** priced from the fit before launch.
- **Cap (2026-11-07):** Ian approved going a little past $300 on AWS CPU. Runpod GPU runs are
  funded separately and still pass the GPU gate above. The ledger still records every dollar.
