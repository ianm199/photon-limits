# Design floors for the LDOS emitter bounds

Each proven ceiling now has a floor under it: the best real binary design
found, silicon (χ = 5 + i Im χ) or vacuum in every pixel. The true optimum
lies between the floor and the ceiling. Setup: arXiv 2504.10469 LDOS
problem, λ/40 grid, 40L × 40L pixels, dipole 8 cells from the left side of
the design, geometry and normalization of `builder/ldos.py`.

| Size | Im χ | Best binary η (floor) | Proven ceiling | Floor / ceiling | Designs scored |
|---|---|---:|---:|---:|---:|
| 1λ | 1e-2 | 3.5509 | 3.8101 | 0.932 | 8 |
| 1λ | 1e-4 | 3.8333 | 4.5733 | 0.838 | 7 |
| 2λ | 1e-2 | 10.503 | 12.693 | 0.827 | 52 |
| 2λ | 1e-4 | 24.366 | 219.87 | 0.111 | 64 |
| 3λ | 1e-2 | 17.036 | 20.695 | 0.823 | 52 |
| 3λ | 1e-4 | 74.956 | 699.75 | 0.107 | 63 |

Machine-readable: `site/data/design-floors.json`. The 2λ Im χ 1e-4 ceiling
is the certified 219.87 from `docs/l1-ldos-route.md`. A re-solve may lower it
to about 205, which would move that ratio to about 0.119.

No design scored above its ceiling. The 1λ Im χ 1e-2 floor replaces the
earlier 3.4864 from `ipm/design_check.py`.

## What the numbers say

- At Im χ 1e-2 the bounds are tight. Real designs reach 82 to 93% of the
  ceiling at every size.
- At Im χ 1e-4 the gap at 2λ and 3λ is a factor of about 9. This search
  cannot say whether the ceiling is loose or the designs are weak. The
  continuous (grey) designs found reach only 27 at 2λ and 110 at 3λ, so no
  optimizer run came within a factor of 6 of either ceiling, even with
  partial pixels allowed.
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
