# Low-loss designs: closing the gap to the ceilings

Started 2026-11-11. Goal: binary designs for the 2D LDOS emitter problem at Im χ 1e-4 that
come much closer to the certified ceilings than the current floors.

| Size | Cells | Ceiling (certified) | Best binary design | Share |
|---|---:|---:|---:|---:|
| 1λ | 40 | 4.5733051 | 3.8333 | 84% |
| 2λ | 80 | 205.11629 | 24.366 | 12% |
| 3λ | 120 | 687.16316 | 74.956 | 11% |

Problem definition: `builder/ldos.py` (docstring) and `builder/ldos_topopt.py` (class `Grid`).
2D TM, scalar Helmholtz, χ = 5 + 1e-4 i in material pixels and 0 elsewhere, grid λ/40, a
point source 8 cells left of the nearest pixel centre on row `L_cells // 2`, design square
`L_cells × L_cells` with `L_cells` even (the "offset" family). η = Im E_s / Im E0_s at fixed
ω = 2π. A design is a 0/1 mask in pixel order k = i·L_cells + j. Only binary masks count.

## What is known (docs/design-floors.md, "What did not help")

- Continuous designs reach only 27 at 2λ and 110 at 3λ; from the bound's own field as a
  start, 38 at 2λ. So the optimizer is far from the ceiling before any rounding.
- Thresholding a 99.9%-binary design at β = 1024 dropped it from 38.2 to 1.41. The flip
  polish brought it back to 13.7.
- A frequency scan of two polished masks put their peaks at f = 0.9998 (η 15.95) and
  f = 0.99945 (η 20.06). The resonance is about 0.05% wide. A pixel is 2.5% of λ.
- The polish (`flip_polish`) ranks flips by the first-order gradient and stops when no single
  flip helps.
- Loss continuation tied to the β schedule and a grey penalty both made things worse.

## Working hypotheses

1. The optimum is a high-Q cavity (Q of order 10³ to 10⁴; the absorption limit is about
   6/1e-4 = 6·10⁴) whose near field reaches the source. For a single mode,
   η ≈ Q |E(r_s)|² λ² / (π² ∫ ε|E|² dA). The ceiling's growth with size (4.6, 205, 687, 1168
   at 1λ to 4λ) fits a mirror that gains layers as the square grows.
2. The first-order flip predictor fails near a sharp resonance, because one flip moves the
   resonance by more than its width. The exact effect of a flip is a rank-one update and
   can be scored exactly.
3. Peak height (over frequency) and tuning are separable: shape the cavity for peak height,
   then tune the peak onto ω with flips of pixels in weak-field regions, whose frequency
   shifts are arbitrarily small.

## Outcome (2026-11-11)

Best binary designs, re-scored: 114.6547 at 2λ, 606.7778 at 3λ, 995.0763 at 4λ, 1,225.7456 at
5λ, 1,407.0551 at 6λ, 1,582.6640 at 7λ, 1,768.1878 at 10λ (56%, 88%, 85%, 76%, 70%, 66%, 52%
of their ceilings). The
method, the evidence, the negative results and the next experiments are in
`docs/low-loss-designs-2026-11-11.md`. The sections below are the brief the tracks started
from and are kept as written.

## Code, commands and runs (added 2026-11-11 for handoff)

### The pipeline in four commands

Run from `bounds/`. `L-cells` is 40 times the side in wavelengths. Sizes above 3λ go to a pod.

```bash
# 1. Seed: the density implied by a certified dual. One BLAS thread, absolute paths.
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 env/sparse.sh research/lowerbound/bound_seed.py \
    --spec /abs/SPEC.json --y /abs/y.npy --out /abs/SEEDDIR --variants ""
# 2 and 3. Grey optimization, then incremental fixing. One core.
pod/py.sh research/lowdesign/claude/fixopt.py --L-cells 120 --start SEEDDIR/seed_rho.npy \
    --grey-iter 5000 --shrink 0.75 --out RUN
# 4. Exact single and pair flips. Add --cand 14000 --refresh 600 above 4λ.
pod/py.sh research/lowdesign/claude/run_flip.py --designs RUN/designs.jsonl --L-cells 120 --out RUN/flip
# Score (a fresh solve; drop --no-dense at 2λ and 3λ to add the certifier-form score).
pod/py.sh builder/ldos_score.py RUN/flip/designs.jsonl --no-dense --ceiling 687.16316
```

Ceilings at Im χ 1e-4, offset family: 205.11629420071129 (2λ), 687.16316 (3λ), 1167.9246
(4λ), 1610.4144 (5λ), 2019.8431 (6λ), 2395.1990 (7λ), 3376.6701 (10λ). Where each spec and
dual lives: `bundles/<name>/blobs/` for 4λ to 7λ (bundles `ldos-L<k>-imchi4-gcd-lnR30`),
`runs/20261109T0435Z-h100-gcdlow-L10-lnR30-warm/certs/final-m1e-4/` for 10λ, and
`runs/20261110T155715Z-desktop-bound-seed-L2-imchi4/` for the 2λ seed.

### Files in `claude/`

| File | What it does |
|---|---|
| `exact.py` | `Geometry` (grid layout, fresh solves), `Exact` (the flip engine: `single()`, `best_pairs()`, `apply()`, `refresh()`, optional candidate subset), `peak()` (peak frequency and Q), `modes()` |
| `fixopt.py` | Grey L-BFGS-B on −log η, then incremental fixing. `--shrink` is the share of free pixels kept per stage, `--fix-iter` the iterations per stage, `--stop-free` rounds everything once that few pixels are free (it costs 8% to 17%; leave it at 0) |
| `run_flip.py` | Best single flip while one helps, then the best pair, until neither helps. `--cand N` keeps the N most sensitive pixels, `--flat F` stops when 200 moves gain less than F, `--seconds` and `--max-moves` cap it. The final value is a fresh solve |
| `summarize.py` | Table of every run under a stamp: grey, after fixing, after flips, share of ceiling |
| `gridcheck.py` | Scores a mask on a grid k times finer at its own resonance |
| `pmlcheck.py` | Scores a mask on the operator with another boundary grading (the fast-GCD ceilings use ln R = −30) |
| `render.py` | Masks to PNG images |
| `test_exact.py` | Checks the flip engine against fresh solves |
| `ils.py` | Kick-and-climb restarts around a local optimum. Negative result |
| `peakopt.py`, `tune.py` | Density optimization that tracks the resonance peak (negative result) and a frequency-walk tuner (written, not used) |
| `pod_fix.sh`, `pod_peak.sh` | Pod drivers: one job per line of a jobs file |
| `session-2026-11-11/` | The exact one-off scripts and job lists this session ran, kept as a record. They hold hard-coded run stamps |

### Running on a pod

```bash
BOUNDS_POD_SLOT=lowdesign CAP_USD=<ledger + budget> pod/bounds_pod.sh up c8a.4xlarge <ttl-min>
BOUNDS_POD_SLOT=lowdesign builder/topopt_pod.sh setup          # venv with numpy and scipy, builder/ pushed
tar -czf /tmp/ld.tgz research/lowdesign/claude/{exact,fixopt,run_flip}.py
BOUNDS_POD_SLOT=lowdesign pod/bounds_pod.sh push /tmp/ld.tgz SEED.npy JOB.sh   # lands in /workspace/in/
BOUNDS_POD_SLOT=lowdesign pod/bounds_pod.sh ssh 'cd /workspace/src && tar xzf ../in/ld.tgz && cd /workspace && setsid nohup bash in/JOB.sh > in/JOB.log 2>&1 < /dev/null &'
BOUNDS_POD_SLOT=lowdesign pod/bounds_pod.sh pull               # pod runs into runs/
BOUNDS_POD_SLOT=lowdesign pod/bounds_pod.sh down               # always; it writes the ledger line
```

On the pod the interpreter is `/workspace/venv/bin/python -I` and the code is under
`/workspace/src/`. `session-2026-11-11/pod_L10.sh` is a complete job script to copy from.
Memory per flip job with `--cand 14000` at 10λ is about 7 GB. Measured solve times on c8a:
0.25 s at 3λ, 0.35 s at 4λ, 0.5 s at 5λ, 0.7 s at 6λ, 1.0 s at 7λ, 1.6 s at 10λ.

### Runs

All under `runs/`. The best design at each size is the last row of the file named.

| Size | Value | File |
|---|---:|---|
| 2λ | 114.6547 | `20261111T190035Z-desktop-lowdesign-codex4-final-validation/designs.jsonl` (best row by `eta_polished`) |
| 2λ, pipeline only | 101.7050 | `20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L2/seed-g8000-s97/flip/designs.jsonl` |
| 3λ | 606.7778 | `20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L3/seed-g5000-s75/flip/designs.jsonl` |
| 4λ | 995.0763 | `20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L4/seedc-g4000-s95/flip/designs.jsonl` |
| 5λ | 1,225.7456 | `20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L5/seed-g3000-s75/flip2/designs.jsonl` |
| 6λ | 1,407.0551 | `20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L6/seed-g3000-s75/flip2/designs.jsonl` |
| 7λ | 1,582.6640 | `20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L7/seed-g2500-s75/flip/designs.jsonl` |
| 10λ | 1,768.1878 | `20261111T195850Z-c8a.4xlarge-lowdesign-claude-fix-L10/seed-g2500-s75/flip/designs.jsonl` |

Other run families from 2026-11-11:
`*-desktop-lowdesign-claude-seed-L{3..7,10}` (seeds),
`20261111T154147Z-c8a.16xlarge-lowdesign-claude-{ils-L2,peak-L2,peak-L3,flip-L2-codexfine}` (negatives and the first flip test),
`*-desktop-lowdesign-claude-gridcheck-L{2,3}` (λ/120 scoring),
`*-desktop-lowdesign-claude-pmlcheck*` (boundary-grading check),
`20261111T194759Z-desktop-lowdesign-claude-stopfree-L3` (the early-stop test),
`*-desktop-lowdesign-codex{,2,3,4}-*` (Codex's runs; each track's REPORT.md indexes its own).
Each `designs.jsonl` row carries the mask as a string of 0 and 1 in pixel order k = i·L + j,
with i along the axis away from the emitter. `designs.scores.jsonl` beside it is the
independent score.

## Tracks

| Track | Owner | Directory | What |
|---|---|---|---|
| A | Claude | `research/lowdesign/claude/` | Binary-stage methods on existing masks: exact single-flip scoring (Sherman–Morrison with the diagonal of A⁻¹), peak-tracking polish, a final tuning step, loss annealing on binary masks |
| B | Codex | `research/lowdesign/codex/` | Structured high-Q seeds (Bragg onions, rod-lattice defect cavities, discs and rings), parameter sweeps scored by peak height and by η at f = 1, then refinement of the best seeds |
| C | research agent | `docs/lit-review/2026-11-11-low-loss-designs.md` | What the Princeton paper's designs reach and how; binarization of high-Q designs in the literature |
| D | Codex | `research/lowdesign/codex2/` | Cross-field review (`REVIEW.md`), long grey optimization and incremental fixing: binary 65.30 at 2λ |
| E | Codex | `research/lowdesign/codex3/` | Release and re-fix cycles with a phase-constrained objective plus exact flips: 73.92 → 81.89 at 2λ |
| F | Codex | `research/lowdesign/codex4/` | The same cycles, guided pixel selection and crossover on the pipeline's 101.7 design: 114.65 at 2λ |

## Rules for every track

- Score every reported design with a fresh solve: `builder/ldos_score.py DESIGNS.jsonl
  --ceiling C`. A design above its ceiling is a bug in the design code or the scorer.
- Report η at f = 1 on the binary mask. A peak at another frequency is a diagnostic only.
- `designs.jsonl` rows keep the fields `ldos_topopt.py` writes (`L_cells`, `imchi`, `mask`,
  `eta_polished`), plus `method` and free-form `params`.
- Run directories: `runs/<UTC stamp>-desktop-lowdesign-<owner>-<name>/` with `config.json`
  (command, parameters, predicted seconds) and `designs.jsonl`.
- Desktop limits (the machine is shared): at most 4 single-threaded processes per track
  (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`), sizes up to 3λ (120 cells), under 6 GB of
  memory per track, `nice -n 10`. Larger sweeps go on an AWS CPU pod that Claude launches;
  hand Claude the exact command list.
- No pods, no spending, no git commits, no edits outside your track's directory and your own
  run directories. Do not touch `docs/results-register.md`, `HANDOFF.md`, `certifier/`,
  `builder/`, `bundles/`.
- State a confidence and a falsifier before claiming a mechanism. Report negative results.

## Python

`pod/py.sh` needs the nix daemon. Inside a sandbox, call the interpreter directly:
`/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3` (numpy 2.5.3,
scipy 1.18.1). One η evaluation costs 0.075 s at 2λ and 0.13 s at 3λ.
A nix garbage collection can remove that path (it did on 2026-11-11). Running
`pod/py.sh -c "import numpy"` outside the sandbox rebuilds it at the same path.

## Existing masks

`runs/20261102T23*-c8a.16xlarge-floors-L{2,3}-imchi4/` (topology optimization rounds) and
`runs/20261110T155715Z-desktop-bound-seed-L2-imchi4/` (bound-seeded, with `seed_rho.npy`).
