# 3D experiments

Plan and end goal: `docs/3d-plan.md`. Code: `builder/ldos3d.py` (Yee FDFD),
`builder/mie_ldos.py` (exact sphere reference), `research/3d/x*.py` (experiments).

## Loop

All runs go to the `x3d` AWS CPU pod (c8a.8xlarge, 32 vCPU, 61 GB), never the
desktop. `research/3d/loop.sh run LABEL CMD...` pushes the code, runs, and pulls
`runs/<stamp>-x3d-LABEL/`. Every case appends one record to the run's `trace.jsonl`
as it finishes. `loop-log.jsonl` times every push, run and pull, for the loop audits.

## Results so far

Certified brackets on the 3×3×3 voxel cube (0.25λ, h = λ/12, z-dipole 2 cells above the top
face). Ceilings are certified; floors are binary designs from X6 re-scored by an independent
FDFD solve (agreement 1e-15). Margin 0.5λ unless noted.

| χ | Traced | Per component | Full 3×3 | Best design (X6) | Gap, full to design |
|---|---:|---:|---:|---:|---:|
| 5 + 0.1i | 2.19183 | 2.08415 | 1.96086 | 1.96030 | 0.03% |
| 12 + 0.1i | 4.6722* | 3.7266* | 2.7985* | 2.45798 | 13.9% |
| 5 + 0.01i | 2.1936* | 2.0864* | 1.9627* | | |

Larger cubes, same grid and dipole distance (h = λ/12, dc = 2), margin 0.5λ:

| Lc | χ | Per component | Full 3×3 | Best design (X6) | Gap, full to design |
|---|---|---:|---:|---:|---:|
| 4 | 5 + 0.1i | 2.32383 | 2.05472 | 2.03560 | 0.94% |
| 4 | 12 + 0.1i | 12.3672 | 6.77411 | 3.15484 | 115% |
| 5 | 5 + 0.1i | 2.72935 | 2.25982 | 2.13684 | 5.8% |
| 5 | 12 + 0.1i | 35.0904 | 20.1812 | 8.08488 | 150% |

**At χ = 12 the gap is mostly the relaxation, not the optimizer (confidence 0.8).**
- 64 starts at Lc = 4 reach 3.2002, 1.4% above the 16-start floor; the top five starts
  all sit at 3.15–3.20 (`runs/20261105T195230Z-x3d-x6-L4-64`).
- The primal X of the full 3×3 relaxation is far from rank 1 exactly where the gap is
  large (`research/3d/voxel_ipm.py`, `runs/20261105T195457Z-x3d-xrank`):

| Instance | Gap to best design | λ₂/λ₁ of X | Eigenvalues above 1e-3 λ₁ |
|---|---:|---:|---:|
| Lc 3, χ 5 | 0.03% | 0.006 | 2 |
| Lc 4, χ 5 | 0.94% | 0.094 | 5 |
| Lc 5, χ 5 | 5.8% | 0.118 | 9 |
| Lc 3, χ 12 | 13.9% | 0.246 | 8 |
| Lc 4, χ 12 | 112% | 0.488 | 11 |
| Lc 5, χ 12 | about 150% | 0.459 | 11 |

So a tighter 3D bound at high index needs constraints beyond the per-voxel block.

**Grid refinement of one instance** (`refine.sh`): a 0.25λ cube with the z-dipole Lc cells
above it, h = λ/(4 Lc). Ceilings certified; floors from X6, re-scored by FDFD to 1e-15.

| h | χ = 5: per comp | full 3×3 | design | gap | χ = 12: per comp | full 3×3 | design | gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| λ/12 | 1.27872 | 1.24973 | 1.24941 | 0.03% | 1.49987 | 1.37128 | 1.34451 | 2.0% |
| λ/16 | 1.20633 | 1.18131 | 1.18095 | 0.03% | 1.35011 | 1.27305 | 1.25532 | 1.4% |
| λ/20 | 1.18524 | 1.16176 | 1.16039 | 0.12% | 1.27926 | 1.22100 | 1.21271 | 0.7% |
| λ/24 | 1.16529 | 1.14340 | | | 1.24926 | 1.20030 | | |

- Ceilings and floors move together, so the grid dependence is in the discretized physics; the
  bound stays tight at every grid.
- **Confound.** The dipole sits on an Ez point, so its height above the voxel layer's top is
  0.25λ − h/2 and drifts with h. By the near-field d⁻³ law that explains about half of the
  χ = 5 drop from λ/20 to λ/24. The next refinement holds the physical height fixed.

**Cost** (32-core pod, pinned 12 threads): per-component dense IPM 5–83 s from Lc = 3 to 6.
Full 3×3 through `sdpa_ipm`: 16, 36, 48, 659 s, about m^3.4 per iteration, which projects to
2 h at Lc = 8. G build at Lc = 6, λ/24 (534k FDFD unknowns, 648 right-hand sides): 52 s factor,
53 s solves, 16 GB peak. Scaling the full set past Lc = 6 needs the 3×3 voxel constraints
inside the structured dense IPM.

Sources: `runs/20261105T192336Z-x3d-refine-35`, `runs/20261105T192338Z-x3d-refine-46`,
`runs/20261105T193005Z-x3d-x6-refine`, `runs/20261105T192829Z-x3d-x6p-L45`,
`runs/20261105T193002Z-x3d-L4-chi12-full`.

Sources: `runs/20261105T191025Z-x3d-x3-L4`, `runs/20261105T191207Z-x3d-x3-L5`,
`runs/20261105T191211Z-x3d-x6-L45`.

\* margin 0.25λ (`runs/20261105T1840Z-x3d-x2-sweep`); the margin moves the χ = 5 values by 1.5e-5.
Sources: `runs/20261105T185040Z-x3d-x2-L3-t1`, `runs/20261105T185436Z-x3d-x6-L3`.

**512 voxels (Lc = 8, h = λ/12, dc = 2, margin 0.5λ)**, `runs/20261105T195712Z-x3d-scale-L8`:
χ = 5 + 0.1i certified per component 8.13673 and full 3×3 **6.08525** (raw dual 6.08465,
R = 220). The voxel IPM took 255 s, 56 iterations, on 16 cores; the G build took 144 s and
6 GB. λ₂/λ₁ of X is 0.24, so this instance should show a real gap to the best design.

**512 voxels, design floor and χ = 12.** Best design at χ = 5: 4.2539 (16 starts, spread
4.107–4.254), against the 6.08525 ceiling: a 43% gap. The gap at χ = 5 grows with size: 0.03%,
0.9%, 5.8%, 43% for 27, 64, 125, 512 voxels. χ = 12 certified: per component 92.498, full 3×3
54.486. Sources: `runs/20261105T205203Z-x3d-x6-L8`, `runs/20261105T195712Z-x3d-scale-L8`.

## Phase A: the 2008.08168 ball

`research/3d/ball.py` builds a voxelized ball with the dipole d above its surface (radial: an
Ez node; tangential: an Ex node). `voxel_ipm.py` adds the global and shell constraint sets
(sums of per-component constraints over all voxels, or over radial bins of voxel centroids) and
the radiated-power objective (total minus absorption, `--objective radiative`). X6 takes the same
objective.

Checks on a small ball (R = 0.15λ, d = 0.1λ, λ/16, 57 voxels, χ = 10 + 0.01i,
`runs/20261105T210350Z-x3d-ball-smoke`, `runs/*-x3d-ball-sets`):
- Total and radiated enhancement of random designs match independent FDFD solves to 1e-15. The
  FDFD side computes radiated power from the field's absorption, so the absorption weight is
  checked independently.
- The ordering holds: global 4.889 ≥ shells 4.851 ≥ per component 3.835 (certified 3.83510)
  ≥ full 3×3 3.238 (total). Radiated sits just below total for each set.
- Radiated-power bracket: full 3×3 ceiling 3.2354, best design 3.2088 (FDFD re-score to 2e-15).

The paper's shells are 0.02R thick, thinner than a voxel at λ/16, so on our grid the shell set
is the paper's shells as the grid resolves them. The global set reproduces cleanly.

**A1, first result: the global bound does not reproduce yet.** On the published ball (R = 0.5λ,
d = 0.1λ, χ = 10 + 0.01i, λ/16, 2,153 voxels, tangential dipole), our global radiated-power
bound is 1,061.5. 2008.08168 Fig. 2(b) reads about 220, so we sit 0.68 decades above, against
±0.1 decade of figure-reading error. Both ball builds pass exactness to 1e-15 and the voxel
volume matches the ball to 0.4% (`runs/20261105T211017Z-x3d-a1-R05-tangential`). The A1 IPMs
were slow (45 s per iteration at n ≈ 6,460 on 16 cores) and were stopped to diagnose first.

| Candidate cause | Confidence | Test |
|---|---:|---|
| Grid near-field error: the dipole is 1.6 cells from the surface, and χ = 10 has 4.8 cells per material wavelength at λ/16 | 0.35 | Global bound against grid spacing on a smaller ball |
| A different instance (d convention, orientation) | 0.35 | Radial run; the paper's text (subagent reading the LaTeX) |
| A misread figure | 0.2 | The paper's text and data |
| A bug in our global constraint | 0.1 | `global_dual.py`: the same bound from its two-multiplier dual, independent of the IPM |

**A1 diagnosis so far.**
- The paper's global curve uses the same two constraints we do: global real and reactive
  power on the one dipole's field (`docs/lit-review/2026-11-05-2008.08168-formulation.md`). So
  the gap is not a formulation difference. The paper gives no dipole orientation, basis or
  convergence study.
- Our global solve at R = 0.5λ ended rank 1. So on our grid a polarization field meets both
  constraints and reaches 1,061: our discretized problem genuinely allows more than 220.
- An independent two-multiplier dual (`global_dual.py`, Nelder–Mead) stalled at 3,390, a valid
  but loose bound: the minimum sits where Q turns semidefinite. Not conclusive either way.
- The paper's global curve at Re χ = 10, Im χ = 1e-2, d = 0.1λ reads 1.0, 3.1, 4.9, 24, 62, 124,
  200 at R/λ = 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50. Our radial smoke-test ball at R = 0.15λ
  (λ/16) gives 4.87, 1.6× theirs; at R = 0.5λ we are 5× theirs (tangential). If our R = 0.2λ
  grid series converges near 4.9, the gap grows with size, which points at their basis
  truncation at large R.

- **The voxel rule near the dipole dominates.** With the strict rule (a voxel joins the ball only
  if all three of its components lie within R), the same ball has 1,937 voxels (volume ratio
  0.90) and its global bound is at most 279.4 (two-multiplier dual, a valid upper bound;
  `runs/20261105T222426Z-x3d-a1-inside`). The centroid rule gave 1,061. Dropping the outer 10% of
  volume cut the bound at least 3.8×: the surface voxels nearest the dipole set the value through
  the d⁻³ near field, and the centroid rule put material closer than 0.1λ. The paper reads 200.
- **R = 0.2λ, centroid rule:** global 17.99 (λ/12), 13.60 (λ/16) against the paper's 4.9.
  `ballrule.sh` runs the strict rule on the same grids; the two rules bracket the ball from
  outside and inside and should meet as h shrinks.
- **Fix:** `fast_direction` used ARPACK on small dense matrices, which spun for 15 minutes at
  n = 406. It now uses a dense eigensolver below n = 3,000.

- **A1 reproduced at R = 0.2λ.** Global radiated-power bound, tangential, χ = 10 + 0.01i,
  d = 0.1λ (`runs/20261105T225028Z-x3d-ballgrid-R02b`, `runs/20261105T225031Z-x3d-ballrule-R02`):

| Grid | Centroid rule (material slightly outside R) | Strict rule (inside R) |
|---|---:|---:|
| λ/12 | 17.99 | 9.26 |
| λ/16 | 13.60 | 4.00 |
| λ/20 | 6.38 | 5.57 |
| λ/24 | 7.77 | 5.13 |

  The paper reads 4.9 (4.4–5.4). The strict rule at λ/24 sits 5% above it, inside the reading
  band; the two rules close in as the grid refines, with staircase wobble. The 5× gap at R = 0.5λ
  and λ/16 came from the surface voxels nearest the dipole.
- **First A2 signal at R = 0.2λ.** Per-component radiated-power bound, centroid rule: 6.55
  (λ/16), 4.12 (λ/20), 4.60 (λ/24). The paper's best value there is 4.9 (global and shell
  coincide at R = 0.2λ). Within discretization noise; the real test is R = 0.3λ, where the paper
  reads 62 (global) and 20 (8 shells). `a2.sh` runs it with both rules at λ/20 and λ/24.

- **A2 at R = 0.3λ, partial** (`runs/20261105T225946Z-x3d-a2-R03-inside`,
  `runs/20261105T225949Z-x3d-a2-R03-centroid`). Radiated-power bounds, tangential, χ = 10 + 0.01i:

| Bound | Strict λ/20 | Strict λ/24 | Centroid λ/20 | Centroid λ/24 | Paper |
|---|---:|---:|---:|---:|---:|
| Global | 85.1 | 99.6 | 109.7 | 170.9 | 62 |
| Per component | 13.4 | 13.0 | 18.2 | 21.3 | 20 (8 shells) |
| Per component, total LDOS, certified (tight margin) | 15.31 (raw 15.3) | | 21.61 (raw 21.6) | | |

  - **The voxel grid is the wrong instance at χ = 10.** The continuum global bound is 63.33
    (spherical waves, below), so the Yee grid at λ/20–24 overshoots it by 1.4–2.7×, and grid
    per-voxel numbers bound the grid problem, not the ball. The λ/24 per-component values (13.0,
    21.3) are recorded for the series only.
  - The 57% certificate correction was the certifier's default margin (`--margin file`). With
    `--margin tight` the certificates equal the raw duals (`runs/20261106T052455Z-x3d-cert-tight`,
    predicted by the certificates review, `docs/lit-review/2026-11-06-certificates-and-convergence.md`).
  - The first λ/24 attempt stalled in setup: `fast_direction` sent n > 3000 to ARPACK, which never
    converged. Setup now uses a dense eigensolver at every size and prints one line per call (68 s
    and 103 s at n = 4,159 and 4,681).

### A2 in the continuum: spherical-wave bounds (`sphere_bound.py`, `sphere_zones.py`)

The ball in a vector spherical-wave basis with piecewise-constant radial cells: no voxels, G0
block diagonal in (l, m, M/N). Checks: the filled ball's total and radiated LDOS match Mie (0.1% at
128 cells), Asym G is rank one per block, and the expansion of the incident field matches the
dyadic Green's function pointwise (2.5e-4 at l_max 40). Tangential dipole, d = 0.1λ, χ = 10 + 0.01i,
radiated power:

| Constraints | R = 0.2λ | R = 0.3λ | Paper |
|---|---:|---:|---:|
| Global | 4.961 | 63.33 | 4.9 / 62 |
| 8 shells (paper's radii) | | 20.82 | 20 |
| One shell per radial cell (128 cells) | | 19.21 | |
| Radial cell × 4 polar bands, identity weight (l_max 16, 16 cells) | | 18.40 (shells 18.91 at that size) | |
| … 11 pole-refined bands, identity weight | | 16.35 | |
| … 4 bands, r̂r̂/θ̂θ̂/φ̂φ̂ weights | | 15.82 | |
| … the same at l_max 24, 32 cells, 16 radial zones | | 16.14 (shells 19.18) | |
| … 8 bands (the 4 bands plus pole cuts at 7°, 14°, 21°, 30°), r̂r̂/θ̂θ̂/φ̂φ̂, l_max 24 | | 15.843 | |
| … 4 bands, r̂r̂/θ̂θ̂/φ̂φ̂, l_max 24, corrected zone sources: **certified on the l ≤ 24, 16-cell model** | | **15.83406** (shells 18.94) | |
| … 8 bands, r̂r̂/θ̂θ̂/φ̂φ̂, l_max 24, corrected zone sources: **certified on the same model** | | **15.81527** | |
| Greedy axisymmetric zone union, 11 bands (not a physical design: residual about 1) | | 3.38 at l_max 16; 2.97 at l_max 48 | |
| Best layered sphere (exact multilayer Mie) | 1.363 (the filled ball) | 3.700 | |
| Best axisymmetric point design at f = 1 (BOR FDFD, resonance pinned to 0.03% below f = 1 by a six-grid spectrum series; C18b) | 2.198 | 6.99 as built; **7.00** scaled by 0.99965 | |
| **Best axisymmetric design robust to a ±1% frequency error (BOR band minimum)** | | **4.007** | |
| Axisymmetric design robust to ±2%, confirmed at f = 1 by Meep | | 3.044 | |

  - **The layered floor** (`research/3d/layered_design.py`, `runs/20261106T1812*-x3d-layered-R03-s*`).
    A radial-only pattern does not mix harmonics, so its multilayer Mie coefficients are exact,
    and every value is the radiated power of a buildable structure. Gates: the homogeneous ball
    matches `mie_coefficients` to 2e-16; with real χ, total equals radiated power to 4e-16 on a
    random layered mask; nmax 50 → 80 changes nothing. In the l ≤ 24 zone model the same mask has a
    residual of 7e-14 and reads 3.6785 against the exact 3.6789 at 64 cells. Greedy flips refined
    16 → 1024 cells: two seeds with 600 starts each reach 3.700481519 at 512 cells, unchanged at
    1024. With 12 starts the search stops at 3.60, so the search is start-sensitive and 3.70 is
    the best found, not a proven optimum. The design is a vacuum core to 0.108λ and χ shells over
    0.108–0.188λ, 0.206–0.225λ and 0.244–0.300λ. At R = 0.2λ the filled ball is the best layered
    design found (1.363), against the global bound 4.96.
  - **The gap at R = 0.3λ is 4.0×**: the certified zone bound 15.83 (finite model) against the
    band-robust axisymmetric floor 4.0 below. It would be 2.3× against the 6.98 point design,
    whose resonance frequency the two solvers do not yet agree on. Non-axisymmetric designs
    could sit higher.
  - **The axisymmetric floor** (`research/3d/bor_design.py`, written by an Opus subagent; run
    with `research/3d/bor_loop.sh` on slot bor).
    - **Method.** A body-of-revolution FDFD solve in (ρ, z) for m = ±1, with a PML and anisotropic
      subpixel averaging at the ball surface. Topology optimization uses adjoint gradients, a
      filter and projection, and continuation to a binary mask on λ/200 design pixels clipped
      to the ball. Each m carries half of the x-dipole's power by the y → −y mirror, and an
      m = −1 solve reproduces m = +1 to 7e-15.
    - **Gates.**
      - Vacuum power matches the analytic value to 5e-6 at λ/800.
      - The homogeneous ball converges at first order to Mie: 0.60% high at λ/800, and the
        extrapolation lands within 0.13%.
      - The 3.70 layered sphere reads 1.7% low at λ/800 and extrapolates to −0.10%.
      - The adjoint gradient matches finite differences to 1.3e-8.
      - PML and domain changes move the result by 6e-6.
    - **Result.** R = 0.3λ: η_rad = 6.9568, 6.9775, 6.9816, 6.9822 at λ/400, 600, 800 and 1000,
      extrapolating to 6.985–6.990. Source work minus absorption equals the outgoing flux on
      two boxes to 7e-8. The reported floor is the finest-grid value, **6.982**
      (`runs/20261106T224453Z-bor-val-R03-refine`, picture `design.png`). R = 0.2λ: **2.198**
      (`runs/20261106T223657Z-bor-val-R02-half`), against 1.363 for the best layered design.
    - **The design** is mostly material (56%). It has a hollow central cavity, an air funnel
      opening toward the dipole, ring grooves near the equator and an undercut on the lower
      surface.
    - **Caveats.**
      - The surface treatment converges at first order. The value depends on the outer skin:
        an earlier mask with every surface-touching design pixel removed drops from 6.95 to
        2.87.
      - Starts from the layered sphere and the full ball reach 6.95–6.99. Random starts stop
        near 4.3, so the search is local.
      - **A 15-run search** (`runs/20261106T2317*-bor-s2-*`) found the same family:
        - perturbed restarts of the best mask: 6.958–6.975 on the λ/400 grid
        - layered and full starts with filters of 1 to 3 pixels: 6.89–6.976
        - a random start with a 3-pixel filter: 4.32

        The best, a layered start with a 3-pixel filter, validates at 6.976, 6.993, 6.996 and
        6.996 (λ/400 to λ/1000), with energy balance to 7e-8. Its conservative value is
        **6.9956** (`runs/20261106T235904Z-bor-val-s2-lay-f3`). A perturbed restart gives 6.990.
        This axisymmetric optimum looks stable near 7.0.
      - **Independent Meep check: consistent, not confirmed to 0.5%** (`research/3d/meep_eta.py`;
        `runs/*-meep-*`, cylindrical FDTD with m = 1, PML 1λ).
        - Gates: vacuum source work is within 2e-5. The homogeneous ball reads −0.48% at
          res 200. The layered 3.70 extrapolates to +0.19%.
        - The 6.982 mask has one resonance with Q ≈ 80. Meep places it at f₀ = 0.939, 0.971
          and 0.982 (res 200, 400, 600). That extrapolates to about 1.006–1.013, with a peak of
          about 6.9 ± 0.2. So η at exactly f = 1 is off-resonance in Meep and does not
          converge at feasible resolution.
        - **Consequence.** The floor rides a Q ≈ 80 resonance. A 0.3% error in its frequency
          would cut η(1) to about 5.6. The BOR series is flat at λ/800–λ/1000, which is what a
          resonance sliding along the top of its peak would look like. So the flat series does
          not show the frequency is right to 0.1%.
        - **BOR spectrum of the 6.996 mask** at λ/400 (`runs/20261107T043936Z-bor-spectrum-f3`).
          Relative frequency f is the same mask with every length scaled by f.

          | f | 0.98 | 0.99 | 0.995 | 1.000 | 1.005 | 1.01 | 1.02 |
          |---|---|---|---|---|---|---|---|
          | η_rad | 1.31 | 2.70 | 4.67 | 6.98 | 4.14 | 1.71 | 0.67 |

          The peak sits at f = 1 in BOR, with a full width near 0.9%. A 0.5% frequency error
          costs 35–40% of η, and a 1% error costs 60–75%.
      - **Band-robust designs.** `bor_design.py opt --freqs` maximizes a soft minimum of η over
        several f and keeps binary masks by the hard minimum. Six runs at λ/200 pixels
        (`runs/20261107T0440*-bor-band*`), each validated by the grid series λ/400–λ/1000 at
        five to nine frequencies across its band, with energy balance to 1e-6
        (`runs/20261107T06134*-bor-val-band*`). The worst conservative value over the band:

        | Band | Best start | Worst in band | At f = 1 | 6.996 mask, worst in band (λ/400) |
        |---|---|---|---|---|
        | ±0.5% | layered | **4.979** | 6.247 | 4.14 |
        | ±1% | layered | **4.007** | 5.241 | 1.71 |
        | ±2% | layered | **3.044** | 3.552 | 0.67 |

        - Starting from the 6.996 mask did no better than starting from the layered sphere
          (5.21 and 4.00 against 5.22 and 4.13 on the design grid).
        - The grid series moves the resonance down in f as the grid refines. Values rise at
          the low band edge and fall at the high one, and the high edge sets each minimum.
        - The ±2% design is nearly flat: 3.04 to 3.55 across the band.
      - **Meep on the band designs: same peak heights, resonances about 1.5% lower**
        (`runs/20261107T0621*-bor-meep-b*`, f from 0.92 to 1.08 in 0.25% steps).

        | Design | BOR peak | Meep res 300 | Meep res 600 |
        |---|---|---|---|
        | ±1% | 5.24 near f = 1.00 | 5.37 at 0.983 | 5.32 at 0.985 |
        | ±2% | 3.55 near f = 1.00 | 3.92 at 0.995 | 3.89 at 0.998 |

        In Meep the ±2% design's upper edge collapses: 0.78 at f = 1.02, where BOR reads 3.04.
        So the band floors hold only if the BOR frequency is right.
      - **Both solvers get the layered sphere's spectrum right**
        (`runs/20261107T070236Z-bor-bor-lay-spec`, `runs/20261107T070223Z-bor-meep-lay-spec`).
        The exact solution peaks at f = 1.000 with 3.700. BOR peaks there too and converges
        from above in f: at f = 1.005 it reads 3.16 at λ/400 and 2.94 at λ/800, against 2.71
        exact. Meep peaks at f = 1.000 with 3.66 at res 300 and 600. So the 1.5% shift appears
        only with pixelated masks. At res 600 one λ/200 design pixel spans 3 Meep cells; the
        BOR grid aligns its edges exactly.
      - **Meep at res 800 moves toward BOR** (`runs/20261107T074334Z-bor-meep-b10-r800`, 4
        cells per pixel). On the ±1% design the peak sits at f = 0.983, 0.985 and 0.9875 at
        res 300, 600 and 800, with height 5.37, 5.32 and 5.31. The aligned pair 600 and 800
        extrapolates to 0.991 (second order) or 0.995 (first order). Meep's η at exactly
        f = 1 rises 2.05, 2.53, 3.03 and extrapolates to 3.7–4.5.
      - **What the floor is now.**
        - η_rad(1) ≥ 3.04 holds in both solvers. It is the ±2% design's BOR band minimum, and
          Meep reads 3.77 at f = 1 (res 600) and at least 3.39 across 0.98–1.00.
        - η_rad(1) ≥ 4.0 holds if BOR's resonance frequencies are within 1% of the truth. BOR
          converges from above in f, and Meep from below to within 0.5–0.9%. Meep's own
          f = 1 extrapolation, 3.7–4.5, straddles it.
        - The exact layered sphere's 3.70 needs no solver.
        - The 6.98 point design is unconfirmed. Its peak height agrees in both solvers, but
          its frequency is uncertain by more than its 0.9% linewidth.
      - An independent solver that represents the curved surface exactly has not checked it.
      - **The point design's frequency is pinned (slot floor, 7–8 Nov; C18b, C18c).** Full write-up
        and floor table: `docs/design-floors.md`, "The 3D ball (A2)".
        - BOR spectra of the 6.996 mask on six grids, λ/400 to λ/1400, at eight or nine
          frequencies over 0.992–1.008 (`runs/20261107T231730Z-floor-spec-f3-a`,
          `runs/20261107T233224Z-floor-spec-f3-s7`). A Lorentzian plus a linear background,
          fitted over 0.992–1.006 (`floor_peaks.py`), puts the peak at 1.00028, 1.00005, 0.99995,
          0.99989, 0.99985 and 0.99982. The h and h² extrapolations give 0.99965–0.99975.
        - Gate: the same procedure on the layered sphere (λ/400–λ/800) gives 1.00006–1.00009,
          against 1.00012 for the exact spectrum in the same window
          (`runs/20261107T231505Z-floor-gate-lay-a`, `floor_gate.py`).
        - η_rad(1) is 6.976, 6.993, 6.996, 6.996, 6.995, 6.995 from λ/400 to λ/1400 and
          extrapolates to 6.97–6.99. The mask scaled by 0.99965 about the ball center (`validate
          --shrink`, dipole still at 0.4λ) peaks at 1.00004–1.00016 and reads 7.000 on λ/1200
          (`runs/20261107T233905Z-floor-shrink-f3`).
        - The Meep shift was a bug in `meep_eta.py`. Meep reads a grid point on the shared face of
          two touching Blocks as outside both, so faces between neighbouring vacuum pixels became
          material. `--pad` grows each Block by 1e-7λ. The 6.996 mask then peaks at 1.0014–1.0017 at res
          400 and 1.0006–1.0008 at res 800, extrapolating to 0.9998 at first order
          (`runs/20261107T232337Z-floor-meep-cur-r400`, `runs/20261107T235315Z-floor-meep-cur-r800p`), and the ±1% band design at
          1.003 with a minimum of 4.01 over 0.99–1.01 (`runs/20261107T234226Z-floor-meep-b10-r400p`).
        - Cross-check with no curved surface: the inner staircase of the same mask (λ/400 squares
          wholly inside the ball, `--stair 2`). BOR puts its peak at 1.0042–1.0045
          (`runs/20261107T233934Z-floor-stair2-f3`). Meep with one material function (`--matfunc`)
          puts it at 1.0043–1.0047 (`runs/20261107T235256Z-floor-meep-st2-mf-r400`). With touching
          Blocks Meep had put it at 0.9997, below its own curved value, which less material cannot do.
        - Heights differ, with Meep higher: 7.51 against 6.99 at f = 1 on the curved mask (res 800),
          and 5.69 against 5.05 on the staircase (res 400). The floors use BOR's values, which pass the exact Mie and layered gates.

  - **The zone rows are l_max 16 estimates, not yet bounds on the ball.** The l ≤ l_max model
    restricts P, so its dual value can rise as l_max grows; at l_max 16 the polar resolution is
    about 11°, coarser than the 4° bands (audit 3, `research/3d/audit-3-2026-11-06.md`).
  - **l_max convergence so far holds the angular gain.** Re-optimized from the previous l_max's
    multipliers: 4 bands with r̂r̂/θ̂θ̂/φ̂φ̂ weights read 15.818 (l_max 16), 15.855 (24), 15.864 (32,
    near converged); 7 pole bands with the identity weight read 16.65 (16) and 16.69 (24). Shells at
    the same 16 cells: 18.94. The saved l_max 16 multipliers alone are infeasible at higher l_max
    by about 2e-6 relative (they sit on the wall), so the transfer needs the re-optimization.
  - **Radial basis refinement holds the gain.** 32 cells with 16 radial zones read 16.14 against
    shells 19.18 at the same basis (`runs/20261106T065330Z-x3d-zones-conv2`).
  - **Finer angular zones add little once the weights are pointwise.** Adding pole cuts to the 4
    bands moves 15.855 to 15.843 (`runs/20261106T075948Z-x3d-zones-union`). On 7 pole bands,
    the r̂θ̂ weights move 16.681 to 16.675 (`runs/20261106T070610Z-x3d-zones-chain2`).
  - **The SQP solver fails from a cold start on large sets.** One radial zone per cell at 32 cells
    stalled at 16.290 with a 4e-9 trust region after 114 iterations
    (`runs/20261106T083457Z-x3d-zones-rz32`, killed). Its constraints contain the 16-zone set,
    whose value is 16.14, so the optimum is at most 16.14. Every SQP value is a valid dual value;
    none is known to be optimal.
  - Solver optimality is not needed for validity. Weak duality makes any multiplier set with a
    positive-definite dual matrix a bound on the model, so optimality only sets tightness. The
    exact-barrier IPM passes finite-difference checks but does not center (16.557 where SQP
    reaches 15.818; `codex-zone-solver-2026-11-06.md`); it is deferred.
  - **Independent review, 6 Nov** (`docs/review-2026-11-06-a2-continuum.html`, Codex GPT-6 Astra).
    Its corrections, each checked against the code:
    - **The zone source term is wrong.** `block` truncates E at l_max (`sphere_zones.py:191-197`)
      and the constraints apply the band weights to that truncated E (line 315). A physical
      constraint needs S†A_z E_physical; the missing piece S†A_z(I − SS†)E is nonzero because
      bands mix l. It vanishes for global and shell weights, so the anchors stand.
      **Fixed and measured** (`runs/20261106T1730*-x3d-srcfix-*`): the zone sources now come from
      an incident-field expansion to l = 64. The tail changes them by 0.19% (4 bands) and 0.30%
      (8 bands); l = 96 changes them by 1e-8 more. Re-optimized, 4 bands read 15.834 (was 15.855)
      and 8 bands 15.815 (was 15.843). Gates: zone sources summed over all zones equal the
      truncated E to 2e-15, and `--source-lmax 24` reproduces 15.85542605768 exactly.
    - **The old multipliers alone are useless under the corrected source.** Evaluated without
      re-optimizing, the saved 4-band set reads 2,503 and the 8-band set 18,417 or infeasible.
      The dual matrix's smallest eigenvalue at those points is about 3e-17. A 0.2% change in the
      linear term then lands on a near-null direction, and r†Q⁻¹r blows up. A verified incumbent
      therefore needs a point backed off the wall, with its value stated at that margin.
    - **3.38 is not a physical design.** `sphere_design.py` solves P = χΠ_W(E + GP) with a
      compressed indicator; Π_W² ≠ Π_W in a truncated basis, so P need not satisfy the material
      equation. `--check-trace` on the saved mask (`runs/20261106T173106Z-x3d-srcfix-design`):

      | Basis (l_max × cells) | η | \|residual\| | Filled ball vs Mie | Filled ball residual |
      |---|---:|---:|---:|---:|
      | 16 × 16 | 3.372 | 1.00 | 7.1% | 5e-15 |
      | 24 × 32 | 3.369 | 0.91 | 1.7% | 2e-15 |
      | 32 × 32 | 3.181 | 0.87 | 1.7% | 4e-15 |
      | 48 × 64 | 2.967 | 0.57 | 0.43% | 1e-14 |

      The residual is P†(UP − E)/P†UP and is zero for a physical solution. The filled ball passes
      it to 1e-14 and converges to Mie, so the test works; the mask fails it at every basis, and
      its score falls with refinement. The source correction moves η by 0.1%. There is no
      validated design floor yet. Layered spheres (radial-only masks) are diagonal in l, so their
      indicator is exact and they give a physical floor at once.
    - **Floating-point Cholesky is not a certificate** for the near-singular matrices at the
      optimum. **Resolved for the finite model** by `research/3d/zone_certify.py` (C16 below).
    - **Restriction runs the wrong way for a proof.** Restricting P lowers the optimized dual for
      a fixed constraint family, so refinement can raise it. "The paper truncates too" holds as a
      numerical match only: the authors' Arnoldi/Taylor radial basis truncates differently.
    - **`sym` is complete only among φ-independent weights.** φ-dependent weights (cos 2φ, coupling
      m to m ± 2) are valid and untried.
    - Plan reordered: source fix and design check, then a verified incumbent, then the continuum
      complement, then a matched convergence and ablation series, then the d sweep with cutoffs
      refined at each d.
  - **Bounded-arithmetic certificate on the finite model** (`research/3d/zone_certify.py`;
    `runs/20261106T212434Z-x3d-cert4-b4`, `runs/20261106T212436Z-x3d-cert4-b8`). The check
    assembles each block's dual matrix Q_m in float with an entrywise bound on its distance from
    the exact Q_m. It uses a float Cholesky factor of Q_m − sI only as a witness: the residual,
    recomputed with a rounding bound, proves λ_min(Q_m) > 0. It then bounds r†Q⁻¹r through an
    identity that holds for any trial vector, and finishes in exact rational arithmetic, rounding
    up. At the solver's own multipliers, every block sits about 3e-11 of its norm past what the
    rounding bound can resolve, so the point is refused. Moving 1e-10 of the norm along the
    passive anchor (l2 += t/γ on the diagonal weights, which adds tI to every Q_m) certifies:
    - 4 bands: **15.834058023491333** (decimal rounded up; float value 15.834057998851186)
    - 8 bands: **15.815265831277824** (float value 15.815265803525918)

    Runs with other thread counts differ in the 15th digit, because the BLAS summation order
    changes; each run's value is a valid bound.

    The backoff costs 1.3e-6 and the rounding terms 2.5e-8. Gates:
    - A self-test at l_max 3 against 60-digit arithmetic certifies 6e-12 above the exact value,
      also 1e-8 from the wall. It refuses a point outside, and corrupted witnesses only weaken
      the bound. It fails the process on any miss (`runs/20261106T212428Z-x3d-cert-selftest3`).
    - `sphere_zones.py --eval-lam` on the certified multipliers matches the checker's float value
      to 1e-15 (`runs/20261106T19525*-x3d-cert-xcheck-*`).
    - A Codex review (`docs/review-2026-11-06-zone-certify.md`) found no underbound in either
      production run. It gave counterexamples for out-of-range inputs, for a decimal printed below
      the binary bound, and for denormals-as-zero arithmetic. The checker now refuses inputs
      outside [2^-1022, 2^500], probes the arithmetic (round to nearest, gradual underflow in
      NumPy and multithreaded OpenBLAS), refuses any non-finite intermediate, and emits the bound
      as a hex float and an upward-rounded decimal. Re-run with those fixes, both values agree to
      the 15th digit. The instance is rebuilt from the solver's own routines and recorded by
      per-array hashes; the solver does not save its arrays, so the two are tied by the 1e-15
      float agreement above.

    The certificate covers the stored l ≤ 24, 16-cell model. It is not yet a bound on the ball.
  - **First continuum tests** (`research/3d/zone_symbol.py`, `research/3d/xfer_jobs.sh`).
    - **Pointwise high-frequency test: passes.** At high spatial frequency a polarization inside
      one zone sees the symbol χ⁻¹I + q̂q̂ᵀ, and the zone dual acts as βI − Herm[Λ1(χ⁻¹I + q̂q̂ᵀ)]
      − Asym[Λ2(χ⁻¹I + q̂q̂ᵀ)]. Over 20,000 directions in every zone, its smallest eigenvalue is
      +0.0022 (4 bands) and +0.0022 (8 bands), about 7β. Sampling cannot prove positivity, and
      the test does not cover zone interfaces.
    - **Transfer of fixed multipliers to a finer basis**, same physical zones (16 radial, 4 bands).
      Each row certifies the base multipliers on the larger model after the smallest anchor
      backoff that passes; "miss" is the float λ_min estimate at zero backoff, relative to the
      block norm:

      | Base (certified) | Target | Miss | Certifying backoff | Certified bound | Cost |
      |---|---|---:|---:|---:|---:|
      | 16 cells, l_max 24: 15.834 | l_max 32 | 1.5e-6 | 5e-7 | 15.859 | +0.025 |
      | 16 cells: 15.834 | 32 cells | 3.7e-5 (m = 1) | 4.5e-5 | 17.601 | +1.77 |
      | 32 cells, re-optimized: 16.121 | l_max 32 | 6.2e-7 | 1e-6 | 16.141 | +0.020 |
      | 32 cells: 16.121 | 64 cells | 1.4e-5 | 1e-5 | 16.387 | +0.27 |
      | the 64-cell point above (9.5e-6 backoff: 16.402) | 128 cells | 1.9e-6 | 3e-6 more | 16.472 | +0.07 |

      Followed from the 32-cell base, the 32-cell multipliers moved along the anchor certify
      16.121, 16.402 and 16.472 on 32, 64 and 128 cells. Each step adds backoff, so these are
      three different multiplier points, not one fixed multiplier evaluated on finer bases
      (correction from the Codex derivation below; `runs/20261106T2158*-x3d-xfer-n32-to-n64-edge`,
      `runs/20261106T2*-x3d-xfer-n64-to-n128*`). Just past the threshold the value itself blows
      up (17.02 at 1.4e-6, 16.56 at 1.8e-6, 16.49 at 2.3e-6), so the best backoff sits a little
      beyond it. Matched per-cell shells read 18.94, 19.18 and 19.26 at 16, 32 and 64 cells.

      **Continuum complement derivation** (Codex, `docs/derivation-2026-11-06-continuum-complement.md`).
      - **Theorem.** Split Q on S ⊕ S⊥ as [[A, B], [B†, C]]. Suppose bounded arithmetic proves
        A ⪰ μI, C ⪰ cI and BB† ⪯ ϑcA with ϑ < 1. Then D_∞(λ) ≤ d_S + ρ²/(4c(1 − ϑ)) at the same
        λ, where ρ bounds the omitted part of the residual r − Qx.
      - **The margin c on the omitted modes.** Write G = −N + K, with N the electrostatic
        (gradient) projection, 0 ⪯ N ⪯ I, and K Hilbert–Schmidt. A comparison function τ(r)
        and completing the square reduce c to three pieces: a pointwise scalar test, a compact
        commutator [N, √τ] and a compact K. Every constant has an explicit formula.
      - **Interfaces.** A positive pointwise symbol on both sides of a zone interface does not
        prevent a negative direction. The derivation gives a flat-interface counterexample, so
        the symbol test above is necessary only. The comparison-function route covers
        interfaces.
      - **Status.** At the 16.49 point, an uncertified scalar check of the pointwise test
        finds c₀ ≈ 0.002. The crude commutator-tail bound decays only like 1/J, and at that
        margin it needs auxiliary angular orders near 1,000. The predicted remaining
        correction of 0.04–0.10 is heuristic. Nothing here is evaluated with enclosures yet.
      - **Commutator probe** (`research/3d/commutator_probe.py`; `runs/*-bor-probe-commutator2`).
        J_a and N both preserve l, so J_a splits into one radial operator per l. A Galerkin
        probe on 1,280 cells with the derivation's τ seed confirms the conventions:
        eig(N_l) ∈ [0, 1], and N − N² peaks at l(l+1)/(2l+1)². It finds λ_min(J_a) = −0.0081
        (l = 1), −0.0063 (16), −0.0042 (32), −0.0025 (64), −0.0014 (128) and −0.0007 (256).
        That is about 0.18/l above l ≈ 32, 8× below the crude bound and at the same rate.
        - For l ≤ 24, removing the kept 128-cell modes leaves only −7e-6 to −4e-5, far
          inside c₀ ≈ 0.002. The bad directions are smooth in r and lie in S.
        - For l > 24 every mode is omitted. The term exceeds c₀ until l ≈ 90.
        - So the derivation's construction with this τ cannot certify a base at l_max 24. The
          options are a τ that trades pointwise margin for a smaller a′, keeping the
          positive square term the derivation drops, or a base near l_max 90. The last one
          puts each block near 10⁴ and is GPU work. Galerkin compression is exploration, not
          an enclosure.
      - **The three options, measured** (`runs/20261107T044829Z-bor-probe-margin`,
        `-044909Z-bor-probe-taufamily`, `-045013Z-bor-probe-complement`). None closes the gap
        at l_max 24.
        - A flatter τ. λ_min J_a scales linearly with the variation of τ. But by (10) the
          pointwise margin c₀ is best when τ follows the multiplier's own |V| profile, and it
          falls fast as τ flattens: 0.0021, −0.022, −0.047, −0.069 at half, quarter and tenth
          variation. The largest c₀ for any continuous radial τ is 0.00212. The flattest τ
          that keeps c₀ = 0.002 still leaves c₀ − |λ_min J(25)| = −0.0019.
        - The positive square term a(N − N²)a can be kept. It is rank one per l and gains
          at most 1.4e-4.
        - A larger base. With the flattest τ at c₀ = 0.002, |J(l)| falls below c₀ at
          l ≈ 60 and below c₀/2 at l ≈ 128. The base cells must also leave a small
          complement for l ≤ L. That residue is up to −1.6e-3 at 16 cells, −9e-4 at 32 and
          −5e-4 at 64. So 32 cells at L ≈ 128 leaves a margin near 1e-3. The blocks then reach
          12,320 per m, about 13× the dense work of today's certificate.
        - Next on this route: re-check the 128-cell multiplier's feasibility on a 32-cell base,
          then price L = 128 against the GPU gate.
      - **The 128-cell multiplier on a 32-cell base, and the Schur split measured** (2026-11-07).
        - The 16.489803 multiplier certifies on 32 cells at l_max 48 at zero backoff: 16.361208,
          margin 8.2e-6 of the block norm (`runs/20261107T174736Z-x3d-cert-n32-l48-lam1649`). At
          l_max 24 the same multiplier gives 16.3483 on 32 cells, so l 24 → 48 adds 0.013.
        - The l_max 64 instance overflowed: y_l(kr) passes 1e308 in the innermost cell by l ≈ 56.
          `sphere_bound.blocks_scaled` forms every Bessel product as exp(log scale) times O(1)
          factors for l > 40. It matches the direct blocks to 7e-14 at l = 20 to 48. The l ≤ 24,
          128-cell instance is bit-identical to the certified one. `zone_certify --stream` builds
          one m block at a time and gives the same hash and bounds as the stored path. The l_max
          128 blocks (12,320 at m = 0) build in about 5 s each (`runs/20261107T175641Z-x3d-check-scaled`).
        - `research/3d/schur_probe.py` splits the 128-cell, l_max 24 model into the 32-cell
          subspace S and its complement (`runs/20261107T174734Z-x3d-schur-n128-lam1649`).
          λ_min(C) is 0.0023 to 0.0026 on every m, near the pointwise margin c₀. The theorem's
          scalar coupling ratio θ = λ_max(B^H A^-1 B)/λ_min(C) is 21 to 30, so its hypothesis
          θ < 1 fails. Yet λ_min(C − B^H A^-1 B) stays at λ_min(C) on every m except m = 1
          (0.00149).
        - On m = 1 the exact Schur term is 0.141: 16.348 on S, 16.490 on 128 cells. The bound
          ‖s‖²/λ_min(Schur) gives 2.75, 19× loose. The residual sits where the Schur complement
          is large. A weighted version of the theorem is the next derivation
          (`docs/derivation-2026-11-07-weighted-complement.md`).
        - The angular ladder on 32 cells at this multiplier: 16.3483 (l_max 24, float),
          16.361208 (48) and 16.363379 (64, `runs/20261107T175831Z-x3d-cert-n32-l64-stream`), all
          certified at zero backoff except the first. Each step adds less.
        - **The radial ladder at zero backoff does not converge.** On m = 1 the value runs 16.348,
          16.407, 16.490 and 16.605 on 32, 64, 128 and 256 cells. The steps grow: 0.058, 0.083,
          0.115. λ_min falls 3.4e-5, 9.2e-6, 3.1e-6, 1.5e-6, with ratios shrinking toward 2
          (`runs/20261107T181804Z-x3d-schur-n256-m1`). This refutes my prediction that the step
          would fall below 0.083. The point sits on a PSD wall that moves with radial refinement.
        - **A backoff of 3e-6 makes it converge** (`runs/20261107T18260*-x3d-schur-n*-backoff`,
          m = 1 only). Values, 128 → 256 cells:

          | Backoff | 128 cells | 256 cells | Step | λ_min, 128 → 256 |
          |---|---:|---:|---:|---|
          | 0 | 16.4898 | 16.6048 | +0.115 | 3.1e-6 → 1.5e-6 |
          | 3e-6 | 16.5077 | 16.5166 | +0.0089 | 1.19e-5 → 1.03e-5 |
          | 1e-5 | 16.7284 | 16.7324 | +0.0039 | 3.2e-5 → 3.0e-5 |
          | 3e-5 | 17.5937 | 17.5967 | +0.0030 | 8.6e-5 → 8.5e-5 |

          The backoff costs 0.018 on 128 cells and is already below the zero-backoff value on
          256. θ_rel = λ_max(C^-1/2 B^H A^-1 B C^-1/2) holds at 0.40–0.41 on both models, so
          C − B^H A^-1 B ⪰ 0.59 C there: the direct Schur theorem's coupling has room and
          refinement does not erode it. Float exploration on m = 1; the other blocks need
          positivity only.
        - More backoffs and finer models (`runs/20261107T184843Z-x3d-lean-n384-m1`,
          `runs/20261107T190301Z-x3d-lean-backoff-scan`; lean mode, m = 1, D including 1):

          | Backoff | 128 cells | 256 | 384 |
          |---|---:|---:|---:|
          | 1e-6 | 16.4721 | 16.4974 | 16.5040 |
          | 2e-6 | 16.4855 | 16.4986 | 16.5016 |
          | 3e-6 | 16.5077 | 16.5166 | 16.5185 |

          The steps fall about as h² at 2e-6 and 3e-6, with λ_min settling (7.1e-6 and 1.0e-5
          on 384 cells). An h² extrapolation puts the radial limit near 16.505 at 2e-6, the
          best of the three. A 512-cell run on CPU segfaulted inside LAPACK at n = 36,864; on the H100 (lean `--gpu`: L U formed block by block in l, Cholesky plus subspace iteration for λ_min, `runs/20261107T2015Z-H100-lean-n512`) it gives 16.502632 at 2e-6 (λ_min 7.04e-6) and 16.519181 at 3e-6 (9.96e-6). The 2e-6 steps run 0.0131, 0.0030, 0.0011, the h² ratio (0.36 against 0.35 predicted). Richardson puts the radial limit at 16.504 (2e-6) and 16.520 (3e-6).
      - **The certifier on an H100** (Runpod, `--device gpu`; written by Codex, reviewed by an
        Opus agent, `runs/20261107T1925Z-H100-*`).
        - Gate: cuBLAS pedantic FP64 with readback; directed-up modulus kernel; identity,
          subnormal, round-to-nearest and wide-exponent (2^±250 within every row) DGEMM, GEMV and
          DOT probes against the γ bound at n = 12,320. All pass. The CPU path is bit-identical
          to the pre-session code at the same thread count (15.834058023491323 at 8 threads; the
          Nov 6 run's …314 came from that pod's BLAS threading).
        - CPU against GPU: 16.363378848199915 and …964 at l_max 64; 15.488146541871942 and …930
          on the self-test instance. One certification point (all 65 blocks of the l8/n32 self-test instance) takes 21 s on the GPU against 403 s on 16 CPU threads.
        - **32 cells at l_max 128, the 16.49 multiplier: certified 16.366016 at zero backoff and
          16.422843 at backoff 2e-6.** 193 s of GPU time per point; 1,244 s in all, mostly CPU
          block construction (predicted 1,000 s).
        - The angular ladder on 32 cells: 16.3483, 16.3612, 16.3634, 16.3652, 16.3660 at l_max 24,
          48, 64, 96, 128. Steps per unit l fall roughly as l^-2.7.
        - What the finite evidence says about this multiplier at backoff 2e-6 (float, not a
          continuum proof): about 16.42 on the 32-cell, l_max 128 base, a radial limit near 16.505
          at l_max 24, and an angular tail near 0.002 beyond l_max 128. The continuum value is
          plausibly 16.5–16.6. The certificate still needs the weighted complement enclosure
          (`docs/derivation-2026-11-07-weighted-complement.md`).
      - **The weighted Schur test** (derivation (13)–(15); `schur_probe.py --tau`;
        `runs/20261107T20362*-x3d-schur-tau-*`; 128 fine cells, l_max 24, m = 0, 1, 2). With
        W_E the compressed multiplication by the cell averages of τ, κ* = λ_min(Σ, W_E) and the
        m = 1 correction is Δ_τ = s^H W_E^-1 s / (2κ*):

        | Base | Backoff | Exact Schur term | Δ_τ, seed τ | Δ_τ, flattest τ at c₀ 0.002 |
        |---|---|---:|---:|---:|
        | 32 cells | 0 | 0.141 | 1.52 | 1.67 |
        | 64 cells | 0 | 0.083 | 0.51 | 0.50 |
        | 32 cells | 2e-6 | 0.080 | 0.81 | 0.87 |
        | 64 cells | 2e-6 | 0.030 | 0.31 | 0.28 |

        - A scalar τ weight is 6–12× loose against the exact term, above the derivation's lower
          limits (0.52 and 0.20 at zero backoff). κ* stays near 0.066–0.068 on m = 0 and 2, so the
          weighted lower bound is positive on every block tested.
        - Budget at 64 cells and backoff 2e-6, all float: base about 16.456; exact continuum
          correction about 0.048 (16.504 − 16.456); at the measured 9.5× looseness, about 0.46.
          That totals about 16.92, inside the derivation's 17 target with almost no room. A
          weight that keeps angular or polarization structure is the lever.
        - 64 cells at l_max 128 means blocks of 24,640: 9.7 GB per complex matrix. The
          certifier's present array plan needs about 155 GB, so it needs the structured assembly
          (the performance review's finding 3) before it fits one GPU.

      The 32-cell base is a 12-iteration SQP re-optimization with corrected sources
      (`runs/20261106T212633Z-x3d-opt32-short`), certified at 16.121196 on its own model
      (`runs/20261106T213854Z-x3d-cert-n32`); a longer run reached 16.1206. Angular refinement
      is cheap. Radial refinement is the hard direction. The miss falls 3.7e-5, 1.4e-5, 1.9e-6
      over three doublings, and the cost falls +1.77, +0.27, +0.07. The m = 1 block is the one
      that fails. These are finite tests: they suggest a complement argument has room, and they
      prove nothing about the continuum. A geometric tail would add about 0.03 beyond 128 cells,
      but nothing yet justifies assuming geometric decay.

    - **Overnight 2026-11-07/08** (plan `docs/overnight-2026-11-07.md`).
      - **The SQP optimum was not the optimum** (C20). `zone_opt.py` (Codex) is a log-barrier
        Newton method with exact structured derivatives, started exactly on the central path
        through an affine homotopy. On the C16 model (l_max 24, 16 cells, 4 bands, diag, source
        l_max 64, instance sha 0aef1284…) it converges in 92 iterations, and its point certifies
        **14.936625** (`runs/20261108T001245Z-x3d-zo16-fixed`), against the SQP's certified
        15.834058 on the same instance: 5.7% lower. On l_max 8 the Newton point certifies
        14.674711 against the SQP's 15.718659 (`runs/20261107T232544Z-x3d-zo-check-cert*`).
        The first version without the centered start stalled at 15.894 after 250 iterations.
        Every value above 15 on this ball since 6 Nov rests on SQP multipliers, so the
        refinement ladders must be redone.
      - **With the continuum principal symbol imposed (E34)** (C21). `zone_opt.py --symbol-margin 1e-6`
        adds three exact 2×2 LMI barriers per band and zone (equivalent to positivity in every
        direction; smooth ramps covered by convexity) and verifies the saved point in exact
        rationals. `continuum_certify.py --symbol-probe` finds no negative witness on these points,
        refuses zo64 (−0.003669) and accepts the SQP points (+0.002197). Certified, l_max 24,
        source l_max 64: 4 sharp bands **14.945395** (16 cells), **15.181342** (32), **15.248861**
        (64), **15.266431** (128; steps 0.236, 0.068, 0.018, h², Richardson about 15.272); 10 bands with 10° caps (edges 0 10 30 … 170 180, EPS 0.04, tied caps) **12.650231**, **12.870314**, **12.936678**, **12.954397** on 16, 32, 64, 128 cells (steps 0.220, 0.066, 0.018, h²; Richardson about 12.960; 128 cells in 378 s on one H100).
        E34 costs 0.009, 0.004, 0.003 on four bands and 0.212 on the capped layout at 16 cells
        (12.437844 without it, `runs/20261108T004105Z-x3d-bands-caps8`).
        The SQP points also satisfy E34 and certify 15.834058 (16 cells) and 16.121196 (32), so the
        optimizer gain is real within the E34 class. An Opus review found no refutation; its falsifiers pass: zone-source truncation (source l_max 64 vs 96) moves the capped l_max 8 value by 5e-10, and the symbol search finds no negative witness on any saved E34 point (`runs/20261108T021157Z-x3d-review-checks`). E34 is necessary, not sufficient: none of
        these points is proved feasible on the ball (`runs/20261108T0118*-x3d-e34-*`,
        `runs/20261108-H100-e34-*`).
      - **Angular steps, capped E34 layout, 32 cells:** 12.870314 (l_max 24), 13.054900 (48), 13.087373
        (64, certified on the H100; its run directory was lost when the pod reached its TTL before the
        sync, so only the value read over ssh survives). l_max 48 at 64 cells certified 13.124766 (also
        lost). Steps fit roughly 1/l^2. E34 layouts at l_max 48, 16 cells, certified: 12 bands
        12.679623, 16 bands 12.284350, 24 bands 12.036915 (`runs/20261108T0205*-x3d-e34L-*`); 24 bands
        also has the smallest angular step (+0.086 from l_max 24).
      - **Second necessary condition: radial interfaces** (Codex, `continuum_certify.py --interface-probe`,
        exact rationals). The capped E34 arrays fail it (n64: trial Rayleigh quotient −3.458e-5), so they
        are not continuum-feasible; the class may be, after re-optimization with the 19 exported cuts
        (`runs/20261108-ob2-e34-interface/caps-family-cuts.json`, `research/3d/zone_opt_with_interface_cuts.py`).
        The SQP multipliers (+0.0023) and the 4-band sharp E34 points (+7.3e-5 at 32 and 128 cells)
        pass. So the strongest point passing every known necessary condition is the 4-band E34 ladder,
        **15.266431** at 128 cells (l_max 24). The multi-band values below bound their finite models only.
        The 24-band arrays are untested (the probe refused their band-edge input).
        **The cutting-plane repair works for the capped layout:** `interface_cut_loop.py` (Codex) at 16 cells,
        l_max 24 stops after 2 rounds and 24 cuts with no interface witness and exact E34; the point certifies
        **12.650528** on the finite model, 0.0003 above the uncut optimum (`runs/20261108T055143Z-x3d-loop-caps`). So at 16 cells the
        capped multi-band class passes both known necessary conditions, 15% below the 4-band E34 point.
        With cuts carried up the ladder (H100, `runs/20261108-H100-cut-caps-*`), every rung passes both conditions
        and certifies 12.870512 / 12.936829 / **12.954534** at 32 / 64 / 128 cells (l_max 24; steps 0.220, 0.066,
        0.018, Richardson about 12.960) and 13.055077 at l_max 48, 32 cells. The cuts cost under 0.0003 per rung.
        The 24-band loop stopped at its 3-round limit with 18 cuts and witnesses remaining (finite certificate
        11.951246, `runs/20261108T055146Z-x3d-loop-eq24`): not yet feasible.
      - **Best E34 point so far:** 24 equal bands (7.5°, EPS 0.03, tied end bands), l_max 48, certified
        12.036915 / 12.252236 / **12.317555** on 16 / 32 / 64 cells (`runs/20261108-H100-e34-eq24-l48-n{32,64}`).
        Radial steps 0.215, 0.065 (ratio 0.30); a geometric tail puts the l_max 48 radial limit near 12.34,
        and a 1/l² angular tail adds about 0.03 (float estimates). These bound the finite models; the
        published 8-shell value is 20.8 and the validated single-frequency design is 7.0.
        At l_max 96, 32 cells it certifies **12.293893** (`runs/20261108-H100-e34-eq24-l96-n32`): the angular
        step 48 → 96 is +0.042, about half of 24 → 48, so the angular tail looks closer to 1/l than 1/l²;
        a geometric fit leaves about +0.04, and with the radial correction this class sits near 12.4 with
        both truncations removed (float estimate, not a bound on the ball).
      - **Scope of everything below in this list:** these optima violate the continuum principal-symbol
        condition (E34), so they certify the finite models and nothing about the ball (C20).
        Re-optimization with E34 as a constraint is the next step.
      - **The re-optimized radial ladder** (l_max 24, 4 bands, diag, 16 radial zones; each rung
        optimized on its own model, no backoff growth; H100 for 32–128 cells,
        `runs/20261108-H100-zo{32,64,128}-gpu`): certified 14.936625, 15.177499, 15.245759,
        15.263497 on 16, 32, 64, 128 cells. The steps are 0.241, 0.068, 0.018 (ratios 0.28, 0.26,
        h²), and Richardson puts the radial limit near 15.269 (float). The 128-cell value is
        7.4% below the SQP multiplier's 16.49 on the same grid. The 32-cell point re-certified on
        CPU gives 15.177499 on the SQP run's instance hash; the H100 builds the same model with a
        different instance hash (likely CPU-dependent float bits in the build: a streamed desktop
        certificate hashes like the stored one), and its certificate differs by 5e-7. A 128-cell optimization took 176 iterations and 930 s on one H100.
      - **Polar caps are a strong lever** (16 cells, l_max 24, certified;
        `runs/20261108T00315*-x3d-cap*`, `runs/20261108T0023*-x3d-polar-*`). Band smoothing alone
        changes little (EPS 0.1: 14.920441). Tying θθ = φφ over the whole 45° end bands costs
        +0.95 (15.868932). Six bands with 10° polar caps (edges 0 10 45 90 135 170 180, EPS 0.04)
        certify **13.800343** untied and **13.838855** with tied caps: 7.5% below four bands, and
        the ties cost 0.28%. 5° caps are worse (14.440691, tied 14.551235).
      - **The structured certifier** (Codex; U block-diagonal in l, L cell-diagonal, tiled
        residual): the CPU path is bit-identical to the old code at 8 threads on the l24/n32
        (0x1.0592cc42130e9p+4) and l24/n128 (0x1.07d63bd19ee3dp+4) certificates
        (`runs/20261107T2311*-x3d-gate-*`). An Opus review found no underbound for well-formed
        instances; its shape-check finding is fixed. On an H100 the arithmetic probes pass at
        n = 24,640 and 37,376 (planned peaks 38.7 and 77.0 GB), and CPU and GPU certify the
        l8/n32 comparison at 15.488146541871942 and 15.488146533874936. At 64 cells × l_max 128
        the GPU work is 13–21 s per block, but the CPU-side block build makes each block about
        60 s of wall time; the run was stopped after 20 blocks (all certified) because the
        multiplier was superseded.
      - **The weighted complement** (`schur_probe.py --tensor --rank`). The tensor weight
        w = F_τ per (band, component), with cell minima at the cell ends (F_τ is concave in τ),
        is 9.5× loose on the 32 → 64 split and **5.2×** on 64 → 128 (backoff 0). The oracle rank
        of a finite correction reaching 2× is about 80 and 300 with a 32-cell base, and 23 with
        a 64-cell base: the base must be fine, and then the correction is small.
      - **Angular tails need smooth, pole-isotropic bands.** The coupling-column tail beyond
        order J falls only as J^-1/2 with sharp bands (δ = 2.57, 1.77, 1.23 at J = 64, 128, 256;
        `runs/20261107T231644Z-x3d-encl-tails`), which no feasible J closes. Smooth band edges
        (`--band-smooth`) alone leave a pole tail where θθ ≠ φφ in the end bands. Both together
        take the dual-field energy beyond J = 256 from 2.6e-8 to 1.7e-15 at EPS 0.1, l_max 24
        (`runs/20261107T235728Z-x3d-band-tails`). The bound cost of that multiplier class is
        not yet measured.
      - **The continuum chain** (`continuum_certify.py`, `docs/derivation-2026-11-08-enclosures.md`)
        is a partial build. Obligation 2 (the continuum comparison) is unfinished; Codex's
        latest confidence that obligation 2 closes, after a sharper compact estimate, is 0.30.
  - A "full" 3×3 run gave 13.45 and is withdrawn: weights mixing φ̂ with r̂ or θ̂ flip sign between
    the m = 1 and m = −1 blocks, and only m ≥ 0 was built. The mirror symmetry of the x dipole
    zeroes their optimal multipliers, so `--weights sym` (r̂r̂, θ̂θ̂, φ̂φ̂, r̂θ̂ ±) is the complete
    φ-independent set.

  - Two independent codes agree on the global bound: ours and the authors' own
    (github.com/PengningChao/emdb-sphere, 63.3326 at its tightest tolerance;
    `docs/lit-review/2026-11-06-spherical-wave-global-bound.md`). A Codex derivation (63.3314 at
    128 cells, l_max 32) shares our G, source and normalization, so it checks the algebra only.
    The paper's text describes a radial dipole; the authors' shipped example and our match are
    tangential. l_max 24 → 32 moves it 0.005,
    so truncation (H1) is refuted and the voxel gap is grid error near the dipole.
  - Scalar radial shells saturate: one constraint per thin shell gives 19.21, 8% under the
    8-shell value. That does not exhaust radial locality: shells with tensor weights are untried.
    Polar bands (zone = radial cell × θ band, any pointwise 3×3 weight) keep m. The general theory
    already allows such weights (2102.10175, Eq. 11); we found no computed 3D polar-band bound
    (confidence 0.65 after the independent review, down from 0.75).
  - The zone dual's optimum sits on the PSD wall of the excited m = 1 block (a dark mode), so
    plain Newton stalls; SQP with first-order eigenvalue walls (Clarabel QP) stops short of the
    optimum (C20: 5.7% short on the C16 model), and a centered log-barrier Newton method
    (`zone_opt.py`) converges. Every
    accepted iterate passed floating-point Cholesky on all m blocks: candidate dual values on the
    l ≤ l_max model, not yet verified.

## Selective 3×3 rows

`research/3d/select.py` starts from the per-component set. After each solve it scores every
voxel by how much the relaxed X breaks its six off-diagonal constraints (zero for any real
design), gives the worst voxels their full 3×3 block, and solves again. A random choice of voxels
at the same counts is the control. The table gives the share of the full set's tightening
captured (per-component bound minus selective bound, over per-component minus full; raw duals;
`runs/20261105T221625Z-x3d-select-L45`, `runs/20261105T221627Z-x3d-select-L8`).

| Voxels with 3×3 rows | 64, χ 5 | 64, χ 12 | 125, χ 5 | 125, χ 12 | 512, χ 5 |
|---|---:|---:|---:|---:|---:|
| 5% (by violation) | 34% | 51% | 42% | 45% | 51% |
| 10% | 63% | 62% | 52% | 58% | 66% |
| 20% | 71% | 68% | 64% | 70% | 77% |
| 40% | 87% | 84% | 82% | 84% | |
| 40% at random | 66% | 72% | 67% | | |

- Ranking by violation beats random at every size.
- The tightening has a long tail: about 70% from 20% of voxels, 85% from 40%.
- Cost: 20% of voxels means 1.4× the per-component rows, so about 2× its Schur memory and
  2.7× its factorization work; the full set is 9× and 27×.
- At 1λ (8,000 voxels at λ/20): per-component is m ≈ 48k (18 GB); 20% selective is about 67k
  (36 GB) and 40% about 86k (59 GB). Both fit one 80 GB H100 without the symmetry split, at
  roughly 70–85% of the full set's tightening. That gives A4 a route that does not depend on a
  symmetric voxel definition.

## The full 3×3 set in the structured IPM

`research/3d/voxel_ipm.py` runs ipm/ldos_ipm.py with constraint i as an index pair (a, b):
row b of K conjugated at index a. Every Schur term is the per-component term gathered at
those pairs, so the iteration is unchanged and the Schur matrix is (2·9V + 1)². It writes y
in X2's SDPA order, so `certify --sdpa` checks it with no certifier change.

- Lc = 3, λ/12, χ = 5: certified 1.249725318 vs `sdpa_ipm` 1.249725321, 7.4 s vs 16 s.
- Lc = 5, λ/12: 17.6 s vs 37.6 s.
- The per-component set reproduces the dense IPM.

## Loop audits

An Opus subagent audits the loop after each experiment round.

**Audit 1 (18:47 UTC).** Findings and what changed:

- **Thread oversubscription.** `THREADS` was expanded on the pod, so every job ran 32 threads
  on 32 cores. The ladder, the X2 sweep and CSDP all overlapped. Fixed: threads expand on the
  desktop, `CORES` pins each job with taskset, and every record carries its thread count.
- **Redundant factorizations.** The ladder factored the same vacuum operator once per (χ,
  orientation). Fixed: one vacuum factorization per resolution.
- **Dead reference cases.** The χ = 12 Mie reference was on a resonance, and 6 of the 10
  queued cases used it. Those runs were killed. New rule: every sphere record carries
  `mie_jitter_rel_excess`, which is how far Mie moves for a radius error of h/2 relative to
  the excess. A case where that exceeds the target error cannot test the solver.
- **Wrong comparison.** Γ/Γ0 hides errors when the excess is small. Records now compare the
  excess (Γ/Γ0 − 1). The test uses a gap of 0.25λ and resolutions where a/h and gap/h are
  integers, so the sphere's offset from the grid is the same at every resolution.
- **Traceability.** The code hash covered only part of the code and was computed at log
  time. Fixed: each run directory holds `code.tar.gz` (the exact pushed sources), its sha256,
  the command, threads, cores, `predicted_s` and `exit_code`. `loop.sh status` reports live
  runs against their predictions.
- **Saved state.** X2 saves G0, E_i and g_src as `.npz`, so new constraint sets and the X6
  inverse design run offline. X2 build records add the solve residual and PARDISO's
  perturbed-pivot count.
- **Open from the audit.**
  - The same instance hashes differently on reruns, because PARDISO results depend on the
    thread count. Cache by the saved `.npz`.
  - X2's tightening mixes two effects. The full set excludes anisotropic designs, so part of
    the gain comes from a smaller design space. X6 gives a design floor for each design space.

**Audit 2 (19:20 UTC).** Audit 1's pinning, caching, snapshot and prediction fixes landed.
What it found, and what changed:

- **C5 had no valid test.** The jitter field was recorded but never used to pick cases. C5's
  verdict is withdrawn above.
- **Jobs ran from `/workspace/b`, which every push rewrites.** Each job now runs from its own
  extraction of `code.tar.gz` under `/workspace/jobs`.
- **Failures exited 0, and killed runs looked live.** `x3.py` exits 1 on any error.
  `loop.sh kill LABEL` marks a run killed.
- **`pull` copied every SDPA and G file.** Full-set SDPA files grow as N^2.04 and would reach
  GB at Lc = 8. Pulls now skip `*.dat-s`, `*.G.c128` and `csdp.sol`.
- **G was rebuilt for every run.** `x2.py --problem NPZ` loads a saved problem and skips the
  FDFD exactness check, which has passed at 1e-15 every time and cost 30–40% of x2's time.
- **The G build kept the full FDFD solution block** (FDFD unknowns × 3V), which would reach
  950 GB at 1λ. It now solves in column batches and keeps only the design and source rows.
  Build records now carry factor time, solve time, fill and peak memory.
- **The 4-thread vs 1-thread CSDP test also changed the margin.** CSDP time does not depend
  on threads (41 vs 46 s). Only the Clarabel run cleanly shows that margin 0.5 removes the
  Asym(G) negativity.
- **The bound had never been grid-refined.** `refine.sh` now fixes one physical instance (a
  0.25λ cube, dipole 0.25λ above it) and runs Lc = 3–6 at h = λ/(4 Lc).
- **Open from audit 2:**
  - The χ = 12 certificate correction is 0.13–0.2% (R up to 2e6); use ε > 0 there.
  - Run the other 7 Yee voxel groupings at Lc = 3 to measure how much the 3×3 tightening
    depends on the grouping.
  - The χ = 12 design floor has several local optima; it needs more starts and pair flips.
  - X6 runs its starts serially; run them as parallel single-thread processes.
  - Projection to 1λ: neither constraint set fits an 80 GB H100 without the symmetry split
    (per-component about 135 GB peak, by the 2D 4λ run; full 3×3 Schur 166 GB).

**Incident (20:33 UTC).** The Lc = 8 build sat silent for 33 minutes at load 73 on 32 cores.
Nine orphaned X6 processes were pinned to its cores, each at 99% CPU. Eight were pool workers;
one was the sequential X6 job that `loop.sh kill` reported killed at 19:27. `kill` matched on
command-line text that the processes did not contain. Fixes:
- Background jobs start under `setsid` and record their process group in `pgid`.
- At exit, a job stops every process left in its group.
- `kill` stops the whole group.
Tested on a two-process job: group recorded, exit 0, group empty afterwards. The 3-minute
stall rule from HANDOFF would have caught this 30 minutes earlier. `loop.sh status` shows the
quiet time, but nothing watched it while I waited on exit codes.

**Incident (21:17 UTC).** Two A1 ball builds (2,145 voxels, 625k FDFD unknowns each) launched
in parallel; the kernel killed one (exit 137). One build peaks at 33 GB on the 61 GB pod: the
factorization plus 256-column solution batches. The radial build now waits for the tangential
one, and the G build prints one progress line per batch. Rule: estimate peak memory before
launching parallel jobs; two builds of this size need a 128 GB instance.

## Open decisions

- **Yee grid or a collocated volume-integral (DDA) grid for the dense route.** On the Yee
  grid the three components of a voxel sit at different points, so any grouping into
  voxels breaks the cube's mirror symmetry. That blocks the order-8 symmetry reduction
  for the full 3×3 set, which at 1λ (m ≈ 144k real) likely needs it to fit one GPU. A
  collocated discretization with the free-space dyadic G puts all three components at the
  voxel center. It needs no PML and no 3D LU, and the 3×3 constraint is then exact and
  symmetric. Cost: a self-term model whose accuracy has to be measured, and a separate
  field form for any later sparse certificate. Decide after X2 and the 3D literature review.

## Claim ledger

Predictions are written before the run that tests them.

| # | Claim | Confidence | Falsifier | Verdict |
|---|---|---:|---|---|
| C1 | The Mie decay-rate formulas in `mie_ldos.py` have the right signs | 0.6 | The Mie excess Γ/Γ0 − 1 fails to approach the coupled-dipole excess (within 5% at r0/a = 10, a = 0.005λ) for either orientation | Confirmed for the electric terms: excess within 0.05% lossless, 0.7% lossy (`runs/20261105T1818Z-x3d-mie-check`). The magnetic b_n terms are too small at that size to be tested; the χ = 2 FDFD run tests them |
| C2 | The Yee vacuum LDOS converges to ω²/12π with O(h²) error, under 3% at λ/16 | 0.7 | Error above 3% at λ/16, or not shrinking about 4× from λ/16 to λ/32 | Confirmed: 5.2%, 3.56%, 1.97%, 1.25%, 0.86% at λ/10, 12, 16, 20, 24; successive ratios match (h₁/h₂)² within 2% (`runs/20261105T1831Z-x3d-ladder`) |
| C3 | The G0 block on the design is reciprocal and its anti-Hermitian part is PSD | 0.85 | ‖G − Gᵀ‖/‖G‖ above 1e-10, or a negative eigenvalue of (G − Gᴴ)/2i below −1e-10 × the largest | Reciprocity confirmed (1e-15). The PSD half is falsified as written. It tripped twice: −2.4e-10 (3³-cell block, λ/10) and −1.1e-9 (X2 3³ voxel cube, λ/12); ladder blocks at λ/12–24 sit within −8e-14. Likely roundoff on a near-singular PSD matrix (a small region has few radiating channels), confidence 0.7. Certificates use the stored G, so this cannot make a bound invalid |
| C4 | The native complex MKL PARDISO backend matches the pardiso real embedding | 0.9 | ρ differs by more than 1e-9 relative | Confirmed: identical to 1e-15, factor 2.4 s vs 5.6 s, peak 3.3 GB vs 8 GB at λ/10 (`runs/20261105T1830Z-x3d-r10-mkl`). scipy splu did not finish one factorization in 10 minutes |
| C5 | The staircased sphere's Purcell factor converges toward Mie, first order in h | 0.65 | Error not shrinking with h, or above 15% at λ/24 for χ = 5 + 0.1i | **No valid test yet** (audit 2). Every case so far has `mie_jitter_rel_excess` above C5's own 15% bar: the best is 0.19. So these runs cannot separate solver error from staircasing, and the earlier "consistent" verdict is withdrawn. Next: screen χ, a and gap with Mie alone (milliseconds) for jitter under 0.05 before any FDFD run. Data, for the record: χ = 5 + 0.1i at gap 0.25λ with a/h and gap/h integers (`runs/20261105T185031Z-x3d-x1-chi2`). The excess error runs −12.9, −10.9, −9.5, −3.1, −0.6% (radial) and −11, −4.2, −4.8, −3.5, −3.1% (tangential) from λ/12 to λ/32. At λ/32 the tangential reference jitter is 0.19, so that test is real. χ = 2 cannot test: its excess is so small that an h/2 radius error moves it by 1.1–3.5× (error stalls near −12%). Staircasing is first order, and the equal-volume radius removes only part of it. Earlier run, gap 0.1λ: at a = 0.25λ the reference sits on a Mie resonance: χ = 12 tangential reads 0.89, 2.93, 0.87 for a = 0.24, 0.25, 0.26λ, and staircasing moves the effective radius by about h/2. χ = 5 tangential error +24%, +11%, −5%, +2% from λ/12 to λ/24; radial oscillates (−4%, +20%, −10%, +7%). The test moves to χ = 2 + 0.1i, where Mie is flat in a |
| C6 | χ = 12 needs about twice the resolution of χ = 5 for the same error | 0.5 | The error ratio between them at equal h is under 1.3 or over 4 | Not testable at a = 0.25λ (resonance) |
| C7 | The X2 SDP objective and constraints are exact for binary voxel designs | 0.9 | SDP objective off the FDFD forward Purcell by more than 1e-12, or any constraint residual above 1e-12 | Confirmed: 5.5e-16 and 1e-16 at Lc = 3. An anisotropic design satisfies the per-component and traced sets and violates full 3×3 by 8.7%, as designed |
| C9 | `dense-ldos` certifies the 3D per-component set unchanged, and the 2D IPMs solve 3D instances unchanged | 0.7 | Certified values off CSDP's on the same instance by more than 1e-10, or the dense path rejects a y the SDPA path accepts | Confirmed at Lc = 3 (`runs/20261105T190946Z-x3d-x3-L3`). Dense IPM + `certify dense-ldos`: 2.084145564649 vs CSDP 2.084145564766, 3.3 s vs 12 s. `ipm/sdpa_ipm.py` on the full 3×3 SDPA file: 1.960859183814 vs CSDP 1.960859183501, 11.4 s vs 41 s. The IPM needs `--gop dense`; its default FFT operator assumes 2D Toeplitz structure |
| C8 | Full 3×3 voxel constraints tighten the bound by more than 1% of the excess (η − 1) over per-component | 0.5 | Tightening under 1% of the excess | Confirmed at Lc = 3, λ/12 (`runs/20261105T1840Z-x3d-x2-sweep`). χ = 5 + 0.1i: certified 2.1918 / 2.0841 / 1.9608 (traced / per component / full), 11.4% of the excess. χ = 12 + 0.1i: 4.6722 / 3.7266 / 2.7985, 34% of the excess. χ = 5 + 0.01i: 2.1936 / 2.0864 / 1.9627. Part of the gain is the smaller design space (see Audit 1) |
| C10 | The 2008.08168 R = 0.3λ global bound is about 62, and our voxel grid overshoots it (H2), rather than the paper truncating l (H1) | 0.5 → 0.97 | A converged spherical-wave global bound far above 62 | **Confirmed**: 63.33 three ways (ours, Codex, the authors' emdb-sphere code); l_max 24 → 32 moves it 0.005. Voxel global 85–171 is grid error |
| C11 | The 57% certificate inflation at Im χ = 0.01 is intrinsic to low loss | 0.5 | Certificates near the raw dual with a different margin setting | **Refuted**: `--margin tight` certifies 15.31 and 21.61 against raw 15.3 and 21.6; the default `file` margin caused it |
| C12 | Constraints local in polar angle tighten the finite-model bound well below radial shells at R = 0.3λ (a bound on the ball needs the continuum argument) | 0.6 | The angular gain shrinking toward zero as l_max or the radial basis is refined | **Holds so far**: 4 bands, r̂r̂/θ̂θ̂/φ̂φ̂ weights, 15.82 / 15.86 / 15.86 at l_max 16 / 24 / 32, 16.14 with a 32-cell radial basis (shells 19.18), and 15.843 with pole cuts added: about 16% below per-cell shells, 22% below the 8-shell 20.8. Values are SQP iterates in the l ≤ l_max model: candidate duals (floating-point Cholesky only), not a continuum certificate. With corrected zone sources (C13): 15.834 (4 bands) and 15.815 (8 bands) |
| C13 | The zone source term is consistent with the physical dipole field | implicit, never stated | S†A_z(I − SS†)E nonzero for band weights | **Refuted** by code reading (independent review, 6 Nov): constraints use the l ≤ l_max source; the band-mixed tail was missing. Fixed with a source expansion to l = 64; re-optimized values drop 0.13–0.18% (15.855 → 15.834, 15.843 → 15.815) |
| C14 | 3.38 is a design floor for the ball | 0.7 | A nonzero global residual for the compressed-mask solution | **Refuted as stated**: the compressed indicator is not idempotent, so the design need not satisfy the model's constraints. **Measured**: the mask's residual is 0.57–1.00 at every basis up to l_max 48 × 64 cells, against 1e-14 for the filled ball, and its score falls to 2.97. No validated design floor exists yet |
| C15 | A layered sphere reaches a radiated enhancement of 3.70 at R = 0.3λ | 0.9 | The exact recursion disagreeing with the homogeneous Mie code, energy conservation, or the zone model on the same mask | **Holds**: all three gates agree to 2e-16, 4e-16 and 1e-4 (64 cells). 3.700481519 from two seeds at 512 and 1024 cells. Best found, not proven optimal among layered designs |
| C16 | The 4- and 8-band zone duals are rigorous upper bounds on the l ≤ 24, 16-cell model | 0.85 | A gap in the checker's error analysis, a self-test case where the certified value falls below 60-digit arithmetic, or a float mismatch with the solver's own evaluation | **Holds**: 15.834058023491333 and 15.815265831277824 at an anchor backoff of 1e-10 of the block norm. The self-test bounds sit 6e-12 above 60-digit values and refuse an infeasible point. The solver's evaluation matches to 1e-15. A Codex review found no underbound in the production runs; its hardening items are fixed. Scope: the finite model only |
| C17 | Fixed zone multipliers can be lifted to finer radial bases at a cost that shrinks with each doubling | 0.6 | A doubling whose certifying backoff or cost stops shrinking, or a refinement where no backoff certifies | **Holds over three doublings** (finite tests only): misses 3.7e-5, 1.4e-5, 1.9e-6; costs +1.77 (16→32 cells), +0.27 (32→64), +0.07 (64→128). The 32-cell multipliers, moved along the anchor by a growing backoff, certify 16.121, 16.402, 16.472 on 32, 64, 128 cells (three multiplier points, not one). Angular refinement l_max 24 → 32 costs +0.02 |
| C19 | At backoff 3e-6 the 16.49 zone multiplier has a finite radial limit near 16.52–16.55 on the l ≤ 24 model; at zero backoff it does not | 0.6 | A 512-cell m = 1 step above 0.009 at backoff 3e-6, or λ_min(512) below half of λ_min(256) | **Holds to 512 cells** (float, m = 1): at 3e-6 the steps are 0.0089, 0.0019, 0.0007 and λ_min settles near 1.0e-5; at 2e-6 they are 0.0131, 0.0030, 0.0011 (h²), λ_min 7.0e-6, limit ≈ 16.504. θ_rel 0.41. At zero backoff the steps grow 0.058, 0.083, 0.115 |
| C20 | The SQP multipliers behind every A2 value since 6 Nov are short of the zone dual's optimum on their own models | 0.9 | A centered Newton point that zone_certify refuses, or one that certifies above the SQP value on the same instance hash | **Holds** (certified): on the C16 instance (sha 0aef1284…) the Newton point certifies 14.936625 against 15.834058; at l_max 8, 14.674711 against 15.718659; on the 32-cell instance (f68df6ea…) 15.177499 against 16.121196 (`runs/20261108T002119Z-x3d-zo32-gpu-cpucert`, optimized on an H100 in 69 s). Refinement ladders built on SQP multipliers are superseded, not invalid: they remain upper bounds on their models. **Scope correction (same night):** every Newton multiplier tested (zo16–zo128, smooth, polar caps) has a verified negative continuum principal symbol (E34 in docs/derivation-2026-11-08-enclosures.md; zo64 local Rayleigh quotient below −0.00367, 10° caps −0.060). These values bound their finite models only and are not evidence of a tighter bound on the ball. The SQP point stayed inside the symbol's positive set; the comparison that matters is between optima that both satisfy E34 |
| C21 | Within the continuum principal-symbol class (E34), the centered Newton optimum is tighter than the SQP point on the same finite model | 0.9 | An E34-constrained point that zone_certify refuses or that certifies above the SQP value on the same model, or a negative symbol witness on it from continuum_certify | **Holds** (certified; E34 verified in exact rationals and by an independent symbol search): 14.945395 vs 15.834058 (16 cells), 15.181342 vs 16.121196 (32 cells; re-certified on CPU at 15.181343 on the SQP instance f68df6ea, `runs/20261108T021154Z-x3d-e34n32-cpucert`); 10 bands with tied 10° caps certify 12.650231 (16 cells) and 12.954397 (128 cells). Finite models only: E34 is necessary for a bound on the ball, not sufficient. The capped arrays also fail a second necessary condition (radial interfaces); the 4-band sharp E34 points pass it |
| C18a | Revised from C18 (≥ 6.98 at 0.75 → 0.55): an axisymmetric χ = 10 structure in the ball reaches η_rad ≥ 4.0 at f = 1 | 0.65 | Meep at res ≥ 1000 settling more than 1% below BOR in resonance frequency, or a third solver doing so | **Holds on the band argument**: the ±1% band design's BOR minimum is 4.007 over five frequencies and a grid series. Meep's resonance converges upward to within 0.5–0.9% of BOR. A 3.04 floor (±2% design) holds directly in both solvers. The 6.98 point design is unconfirmed: its frequency is uncertain by more than its linewidth. Nov 8 (C18b, C18c): the Meep shift was a bug in meep_eta.py, not physics. With the fix, Meep at res 400 puts the ±1% design's peak at 1.003 (BOR 1.000) and reads at least 4.01 over 0.99–1.01. Confidence 0.65 → 0.8 |
| C18 | An axisymmetric χ = 10 structure in the R = 0.3λ ball reaches η_rad ≥ 6.98 | 0.75 → 0.55 → 0.3, superseded by C18a | An independent solver that represents the curved surface exactly reading more than 0.5% lower on the same mask | **Holds on the BOR FDFD gates**: grid series 6.957 → 6.982 (λ/400 to λ/1000), energy balance to 7e-8, and the Mie and layered gates extrapolate within 0.13% and 0.10%. Meep (independent FDTD) finds the same resonance, peak 6.9 ± 0.2, but cannot pin its frequency to the 0.1% that Q ≈ 80 requires, so η at exactly f = 1 is unconfirmed. Nov 8: **confirmed by C18b**. The resonance sits at 0.9996–0.9999 after a six-grid extrapolation, and η_rad(1) of this mask extrapolates to 6.95–6.99 (λ/400–λ/800, `runs/20261108T002217Z-floor-spec-c18`). The Meep frequency spread came from the touching-Block bug (C18c) |
| C18b | A single-frequency axisymmetric design in the R = 0.3λ ball reaches η_rad(1) ≥ 7.0 (the 6.996 mask scaled by 0.99965: 7.000; its λ/400-pixel refinement scaled by 0.9998: 7.028) | 0.8 | An independent solver at two or more resolutions placing the 6.996 mask's resonance more than 0.2% from 0.9997, or reading η_rad(1) of either scaled design more than 2% below BOR | **Holds on BOR**: peak at 1.00028 → 0.99982 over six grids (λ/400–λ/1400), extrapolated 0.99965–0.99975; the same fit recovers the exact layered-sphere peak to 6e-5. The scaled designs peak at 1.00004–1.00016 and 0.99993–1.00013 and read 7.000 (λ/1200) and 7.028 (λ/1200), both still rising with refinement. **Meep (independent, padded Blocks)**: the curved mask peaks at 1.0017 (res 400) and 1.0008 (res 800), first-order extrapolation 0.9998; on the inner staircase the two solvers agree on the peak to 0.03% at λ/400 (BOR 1.00512, Meep 1.00478 on the same samples). Open: Meep reads heights 8–20% higher (curved mask at res 800: 7.51 at f = 1 against BOR 6.99), so the floor takes the lower, BOR value |
| C18c | Meep's 0.5–3% low resonance on pixelated masks came from meep_eta.py building the mask from touching vacuum Blocks | 0.85 | Padded Blocks (or one material function) still placing a pixelated resonance more than 0.5% below BOR at res 400 | **Holds**: Meep reads a grid point on the shared face of two touching Blocks as outside both (probe: every one-cell-wide Block read as vacuum at its center, `runs/20261107T2322*-floor-geo-probe*`). Padding each Block by 1e-7λ moves the 6.996 mask's peak from below 0.98 to 1.0014–1.0017 and the ±1% design's from 0.985 to 1.003 (res 400). With touching Blocks Meep also put the staircase's peak below the curved mask's, which less material cannot do; one material function fixes that |
| C18d | Near the 6.996 family the axisymmetric single-frequency optimum is about 7.0; λ/400 pixels add under 1% | 0.6 | An axisymmetric search reaching above 7.1 at f = 1, validated by a grid series and a pinned resonance | **Holds so far**: from the 6.996 mask, λ/400 pixels gave 7.02 as built (7.03 retuned), a λ/600 optimization grid gave 6.987, a λ/400-pixel layered start gave 6.988 on λ/400, and a filled-ball start stalled at 0.55 (`runs/2026110[78]T*-floor-opt-*`). Only local searches; random starts stop near 4.3 |
