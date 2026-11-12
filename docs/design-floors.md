# Design floors for the LDOS emitter bounds

Each proven ceiling now has a floor under it: the best real binary design
found, a high-index material (index about 2.45, χ = 5 + i Im χ) or vacuum in
every pixel. The true optimum lies between the floor and the ceiling. Setup: arXiv 2504.10469 LDOS
problem, λ/40 grid, 40L × 40L pixels, dipole 8 cells from the centre of the nearest
design pixel (7.5 cells, 0.1875λ, from the design's left edge), geometry and
normalization of `builder/ldos.py`.

| Size | Im χ | Best binary η (floor) | Proven ceiling | Floor / ceiling | Designs scored |
|---|---|---:|---:|---:|---:|
| 1λ | 1e-2 | 3.5509 | 3.8101 | 0.932 | 8 |
| 1λ | 1e-4 | 3.8333 | 4.5733 | 0.838 | 7 |
| 2λ | 1e-2 | 10.503 | 12.693 | 0.827 | 52 |
| 2λ | 1e-4 | 114.655 (was 24.366) | 205.12 | 0.559 | see below |
| 3λ | 1e-2 | 17.036 | 20.695 | 0.823 | 52 |
| 3λ | 1e-4 | 606.778 (was 74.956) | 687.16 | 0.883 | see below |

The two low-loss rows at 2λ and 3λ come from the method of 2026-11-11 (next subsection and
`docs/low-loss-designs-2026-11-11.md`). Machine-readable: `site/data/design-floors.json` for the
original search, `site/data/low-loss-designs.json` for the 2026-11-11 low-loss designs. The 2λ and 3λ Im χ 1e-4 ceilings
are the certified 205.11629 and 687.16316 from `docs/l1-ldos-route.md`.

No design scored above its ceiling. The 1λ Im χ 1e-2 floor replaces the
earlier 3.4864 from `ipm/design_check.py`.

### Low loss, 2λ to 10λ, with the seeded fixing pipeline (2026-11-11)

Full account: `docs/low-loss-designs-2026-11-11.md`. Offset family, Im χ 1e-4, binary masks,
each re-scored by `builder/ldos_score.py`; the 2λ and 3λ values also by its dense form.

| Size | Best binary η | Ceiling | Floor / ceiling | Ascent ended at |
|---|---:|---:|---:|---|
| 2λ | 114.6547 | 205.116 (tight) | 0.559 | Codex's time budget |
| 3λ | 606.7778 | 687.163 (tight) | 0.883 | 1-opt/2-opt local optimum |
| 4λ | 995.0763 | 1,167.92 (fast GCD) | 0.852 | pod shutdown |
| 5λ | 1,225.7456 | 1,610.41 (fast GCD) | 0.761 | time limit |
| 6λ | 1,407.0551 | 2,019.84 (fast GCD) | 0.697 | time limit, 22,000-pixel subset |
| 7λ | 1,582.6640 | 2,395.20 (fast GCD) | 0.661 | local optimum in a 14,000-pixel subset |
| 10λ | 1,768.1878 | 3,376.67 (fast GCD) | 0.524 | local optimum in a 14,000-pixel subset |

Method: start from the bound's dual solution, optimize the grey density for thousands of
iterations with no filter, fix pixels a few at a time while re-optimizing the rest, then
climb with exact single and pair flips. The same pipeline from a uniform or noise start
reaches 26% to 47% of the ceiling. On a λ/120 grid the 2λ and 3λ masks keep 92% and 80% of
their value at a resonance shifted by 0.55% in frequency.

### 3λ to 10λ on the mirror-symmetric family (2026-11-10)

A lighter search on the mirror-symmetric instances (odd cell counts, source on the
axis), Im χ 1e-2. The ceilings are that family's own tight values, so this table does
not rank against the one above.

| Size | Cells | Best binary η (floor) | Proven ceiling | Floor / ceiling | Designs scored | Worst start |
|---|---:|---:|---:|---:|---:|---:|
| 3λ | 121 | 13.4808 | 20.7604 | 0.649 | 4 | 10.696 |
| 4λ | 161 | 21.4113 | 27.7478 | 0.772 | 6 | 13.660 |
| 5λ | 201 | 23.3235 | 33.2643 | 0.701 | 4 | 15.610 |
| 6λ | 241 | 28.2865 | 38.4289 | 0.736 | 4 | 14.618 |
| 7λ | 281 | 29.1651 | 43.0834 | 0.677 | 4 | 14.029 |
| 10λ | 401 | 31.1139 | 55.5499 | 0.560 | 3 | 14.526 |

- **These floors are low for the effort spent.** Each size had 3 to 6 single starts at
  60 iterations per stage and 300 flip evaluations, on spare CPU cores of a GPU pod. The
  offset-family search at 3λ scored 52 designs and reached 0.823. The 3λ row here
  reaches 0.649 from 4 designs. More starts would raise every row.
- **The spread between starts is a factor of 1.3 to 2.1.** A single start is not a floor
  worth quoting.
- **No design exceeds its ceiling.** All 25 were re-scored by `builder/ldos_score.py` with
  a fresh FDFD solve; the largest difference from the optimizer's value is 1.4e-12.
  Scores: `runs/20261110T190622Z-design-scores.jsonl`. Designs:
  `runs/20261110T190622Z-cpu-topopt*-L*/designs.jsonl`.
- This is the first test of the ceilings at 4λ and above.

## What the numbers say

- At Im χ 1e-2 the bounds are tight. Real designs reach 82 to 93% of the
  ceiling at every size.
- At Im χ 1e-4 the original search (filter, projection ramp, polish) left a gap of 8.4 at
  2λ and 9.2 at 3λ. The search was the weak part. The 2026-11-11 pipeline brings the
  gap to 1.79 at 2λ and 1.13 at 3λ, and gives the first designs at 4λ to 10λ, within 1.17
  to 1.91 of their fast GCD ceilings. Whether the remaining 2λ gap is search or
  relaxation is open.
- At 1λ the low-loss ceiling (4.57) sits well above every design (3.83). The
  1λ runs land within 1% of each other from every start, so the 1λ floor is
  probably near the best this method can find.

## Method

`builder/ldos_topopt.py` runs topology optimization on the full FDFD grid
(sparse LU per evaluation, adjoint gradient from one transposed solve).
Design variables pass through a conic density filter (radius 0 to 3 pixels)
and a tanh projection whose sharpness β doubles from 1 to 1024, one
L-BFGS-B stage per β. The result is thresholded at 0.5. A pixel-flip polish
then tries the flips with the largest predicted gain and keeps each only if
a fresh solve improves η. Starts are uniform 0.5, uniform random, or 0.5
plus 10% noise. One evaluation costs 0.035 s at 1λ, 0.075 s at 2λ and
0.13 s at 3λ on the desktop.

The gradient matches central finite differences to 1e-7 relative, and η
matches `ldos.forward_ldos` to 1e-15 on a random 12 × 12 design.

## Independent scoring

`builder/ldos_score.py` reads each saved mask string and re-solves from
scratch two ways:

- FDFD: a new sparse operator and `spsolve`, η = Im E_s / Im E0_s.
- Dense: the certifier's own G, E_i and g_src files under `instances/dense/`
  with the spec's scale and ρ_vac, E = (I − G D)⁻¹ E_i.

The two agree with each other and with the optimizer to 1e-13 at 1λ (all
designs) and 2λ (both best designs,
`runs/20261102T232500Z-desktop-floors-L2-dense-check`). The 3λ G file is not
on the desktop, so 3λ designs are FDFD-scored only. The scorer exits non-zero
if any design exceeds its ceiling.

## What did not help

- Rounding loses the most at low loss. At 3λ Im χ 1e-4 the best
  continuous design reached 109 and the best binary 75. The median binary was
  18. Round 2 (β to 1024 and 150 iterations per stage, from 128 and 80)
  raised the 3λ floor from 54 to 75; the two changes were not separated.
- Loss continuation (Im χ 1e-2 for β ≤ 4, then 1e-3 to β = 16) gave 20.4 at
  2λ and 70.0 at 3λ, below plain runs (24.4 and 75.0).
- A grey penalty from β = 32 on (a pixel left at 0.5 costs 0.3% of η) made
  every case worse: 9.65 at 2λ and 16.3 at 3λ (Im χ 1e-2), 19.8 and 61.6 at
  2λ and 3λ low loss. It pins the structure before the resonance is tuned.

- A start from the bound's own solution (2026-11-10, `research/lowerbound/bound_seed.py`,
  2λ, Im χ 1e-4, `runs/20261110T155715Z-desktop-bound-seed-L2-imchi4`). For the certified
  dual of bundle ldos-L2-imchi4-completion, the point that minimizes zᴴF(y)z on null(L)
  with s = 1 has η = 205.096 against the bound 205.116, so it is the relaxation's own
  field. Its density, ρ_j = Re(conj(χE_j) P_j)/|χE_j|² clipped to [0, 1], seeded three
  searches with radius 2 and 100 iterations per stage:

  | Variant | Continuous, β = 1024 | Thresholded | After flip polish |
  |---|---:|---:|---:|
  | Seed thresholded at 0.5 | | 1.02 | 3.67 |
  | Full continuation from the seed | 38.2 | 1.41 | 13.66 |
  | Continuation from β = 8 | 23.9 | 4.96 | 6.37 |

  None beats the 24.37 floor; the earlier 65 designs have a median of 12.2. The seed does
  help the continuous stage: 38.2 is above every earlier continuous design at 2λ (27). The
  loss is in rounding. At β = 1024 the design is 99.9% binary and scores 38.2, and its
  threshold scores 1.41. A frequency scan of the two polished masks puts their peaks at
  f = 0.9998 (η 15.95) and f = 0.99945 (η 20.06). So the resonance is about 0.05% wide,
  and a pixel is 2.5% of a wavelength. The polish stopped with no single flip left that
  helps. Tuning a resonance this narrow with λ/40 binary pixels is the open problem, and
  a better start does not solve it.

## Runs, time and cost

| Round | Where | Jobs | What | Wall |
|---|---|---:|---|---|
| 1λ | desktop | 2 | 3 to 4 starts, β to 128 | 75 s each |
| 1 | c8a.16xlarge | 40 | 2λ, 3λ; 2 starts, β to 128 | 6 min |
| 2 | c8a.16xlarge | 48 | all sizes; β to 1024, loss continuation on half the low-loss jobs | 16 min (one job hit its 960 s limit after its first start) |
| 3 | c8a.16xlarge | 64 | 2λ, 3λ; grey penalty 0.003 | 4 to 5 min |

One pod (slot `floors`, 27 min, $1.56), all rounds overlapped. Run
directories: `runs/20261102T225757Z-desktop-floors-*`,
`runs/20261102T230400Z-*-floors-*` (round 1),
`runs/20261102T230705Z-*-floors-*` (round 2, holds every best 2λ and 3λ
design), `runs/20261102T231610Z-*` and `runs/20261102T232327Z-*` (round 3).
Each job directory has `config.json`, `trace.jsonl`, `designs.jsonl` (masks)
and `designs.scores.jsonl`. Each best design took 20 s (1λ) to 410 s (3λ
low loss) for one start.

Reproduce:

```bash
BOUNDS_POD_SLOT=floors pod/bounds_pod.sh up c8a.16xlarge 40
BOUNDS_POD_SLOT=floors builder/topopt_pod.sh setup
JOBS="120:1e-4:0:32:2:150" LIMIT_S=960 BOUNDS_POD_SLOT=floors builder/topopt_pod.sh start
builder/env.sh python3 builder/design_floors.py runs/*floors* --ceilings builder/design_ceilings.json
```

## Confidence and falsifiers

- **Every floor is a real binary design's η (0.97).** Two scorers that share
  only `ldos.vacuum_operator` agree to 1e-13. Falsifier: a third solver
  (e.g. dolphindes's FDFD) disagreeing by more than 1e-6 on a saved mask.
- **The low-loss 2λ and 3λ gaps are mostly optimizer weakness, not bound
  looseness (0.5).** The 1e-2 cases reach 0.82 with the same optimizer, and
  the low-loss continuous designs rose from 20 to 27 at 2λ and from 91 to
  109 at 3λ when stages went from 80 to 150 iterations.
  Falsifier: a design method from the Princeton notebooks, or a bound-informed
  start, that also stalls below 30 at 2λ.

## The 3D ball (A2): axisymmetric floors at R = 0.3λ

Instance: arXiv 2008.08168 Fig. 2(b). A ball of radius 0.3λ, χ = 10 + 0.01i, a
tangential dipole 0.1λ outside it, radiated-power enhancement η_rad. Every
design is axisymmetric, a binary mask on λ/200 or λ/400 square pixels in
(ρ, z) clipped to the ball. `research/3d/bor_design.py` scores it with a
body-of-revolution FDFD solve. A "band minimum" is the worst η_rad over
f ± 1%, where f scales every length of the design and the dipole distance.
The certified bound on the finite model is 16.4–16.5 (`research/3d/README.md`).

| Design | η_rad at f = 1 | ±1% band minimum | Grid series at f = 1 (λ/400 → finest) | Run |
|---|---:|---:|---|---|
| Vacuum | 1 | 1 | exact | |
| Filled ball (exact Mie) | 0.554 | 0.480 | exact | |
| Best layered sphere (exact) | 3.700 | 1.634 | exact | `runs/20261106T181101Z-x3d-layered-R03-wide` |
| ±2% band design | 3.552 | 3.460 (±2%: **3.044**) | 3.541, 3.548, 3.550, 3.552 (λ/1000) | `runs/20261107T061346Z-bor-val-band20-lay` |
| **±1% band design** | 5.241 | **4.007** | 5.206, 5.228, 5.236, 5.241 (λ/1000) | `runs/20261107T061344Z-bor-val-band10-lay` |
| ±0.5% band design | 6.247 | (±0.5%: 4.979) | 6.214, 6.237, 6.244, 6.247 (λ/1000) | `runs/20261107T061342Z-bor-val-band05-lay` |
| 6.996 point design, as built | **6.99** | 1.71 (λ/400) | 6.976, 6.993, 6.996, 6.996, 6.995, 6.995 (λ/1400) | `runs/20261107T231730Z-floor-spec-f3-a`, `-233224Z-floor-spec-f3-s7` |
| 6.996 point design, scaled by 0.99965 | **7.00** | | 6.935, 6.975, 6.990, 6.996, 7.000 (λ/1200) | `runs/20261107T233905Z-floor-shrink-f3` |
| λ/400-pixel refinement of it, as built | 7.02 | | 6.999, 7.020, 7.018 (λ/1200) | `runs/20261108T000807Z-floor-spec-p400` |
| **λ/400-pixel refinement, scaled by 0.9998** | **7.03** | | 6.977, 7.022, 7.028 (λ/1200) | `runs/20261108T002748Z-floor-shrink-p400` |

Single-frequency designs (the kind published at R = 0.5λ) should be compared
with the η_rad at f = 1 column. The band minimum is the floor that survives a
1% error in the solver's resonance frequency.

### The point design's frequency is pinned

The 6.996 design rides one resonance with a half width of about 0.6%. Until
now its frequency was uncertain by more than that width. Two things settle it.

- **BOR spectra on six grids.** η_rad at eight or nine frequencies over
  0.992–1.008 on grids λ/400 to λ/1400. A Lorentzian plus a linear background,
  fitted over 0.992–1.006, puts the peak at 1.00028, 1.00005, 0.99995,
  0.99989, 0.99985 and 0.99982. The peak moves down at first order. The h and
  h² extrapolations land at 0.99965–0.99975. `research/3d/floor_peaks.py`
  does the fits; the result is `runs/20261107T233224Z-floor-spec-f3-s7/peaks.json`.
- **The fit-and-extrapolate procedure passes a gate.** On the exact layered
  sphere it gives 1.00006–1.00009 from λ/400–λ/800 grids, against 1.00012 for
  the exact spectrum in the same window. The peak height comes out 3.697–3.699
  against 3.696 (`runs/20261107T231505Z-floor-gate-lay-a`).

So the resonance sits 0.03% below f = 1, and the fits and extrapolations agree on its position to 0.01%. At f = 1 the design reads 6.995 on λ/1400 and extrapolates to
6.97–6.99. Scaling the mask by 0.99965 about the ball center (the dipole stays
at 0.4λ) moves the peak onto f = 1.00004–1.00016. That design reads 7.000 on
λ/1200 and is still rising.

### Why Meep disagreed

Meep read a grid point on the shared face of two touching Blocks as outside
both. `meep_eta.py` built each mask as a material sphere with vacuum Blocks
for the off pixels, so every face between two neighbouring off pixels became
material. The extra material pulled every pixelated resonance down by
1.5–3%. The layered sphere has no Blocks and was unaffected. `--pad` (on by
default) grows each Block by 1e-7λ and removes the fault.

- After the fix, Meep puts the 6.996 design's peak at 1.0014–1.0017 at res 400
  and 1.0006–1.0008 at res 800. The first-order extrapolation gives
  0.9998, against BOR's 0.99965–0.99975. Before the fix, the same check read
  0.971 at res 400 (`runs/20261107T232337Z-floor-meep-cur-r400`,
  `runs/20261107T235315Z-floor-meep-cur-r800p`).
- The ±1% band design peaks at 1.003 with 5.41, and its minimum over
  0.99–1.01 is 4.01. Unpadded at res 600 it peaked at 0.985.
- Touching Blocks also break Meep's subpixel averaging at the steps of a
  staircase. A material function fixes that (`--matfunc`).

The cleanest cross-check is a structure with no curved surface. The "inner
staircase" keeps only the λ/400 squares of the mask that lie wholly inside the
ball (`--stair 2`). It holds less material than the curved mask, so its
resonance must sit higher. BOR puts it at 1.0042–1.0045 on λ/400 and λ/800
grids. Meep with a material function puts it at 1.0043–1.0047 at res 400. The
two solvers share no code and agree on the peak frequency to 0.05%.

Peak heights still differ, with Meep higher. On the curved mask at res 800 Meep
reads 7.57 at the peak and 7.51 at f = 1, against 7.01 and 6.99 in BOR. On the
staircase at res 400 it reads 8.1 and 5.69, against 6.8 and 5.05. BOR's heights pass the exact Mie
and layered gates and its energy balance closes to 1e-7. The floors above
are BOR's values.

### Wider search

Three runs started from the 6.996 mask (`runs/20261107T2339*-floor-opt-*`).
λ/400 pixels raised it by 0.3–0.4%. The refined mask reads 7.02 at f = 1 as built. Its
resonance extrapolates to 0.99969–0.99990, and scaled by 0.9998 it reads 7.028 on λ/1200
(extrapolations 7.03–7.06). Optimizing on a
λ/600 grid did no better (6.987 on that grid), and a λ/400-pixel run from the
layered sphere landed in the same family (6.988 on λ/400, `runs/20261108T004332Z-floor-opt-p400-lay`). A start from the filled ball
stalled near its 0.55 and was stopped. The
axisymmetric single-frequency optimum found so far is 7.03. It is 0.43 of the
certified 16.4.
