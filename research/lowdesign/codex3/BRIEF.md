# Brief for Codex (third session): Track E, improve the incumbent at 2λ

Read `research/lowdesign/README.md` (problem, rules, limits, interpreter), then
`research/lowdesign/codex2/REPORT.md` (your earlier session: long grey run plus incremental
fixing gave binary 65.2997 at 2λ) and `research/lowdesign/claude/exact.py`,
`run_flip.py` and `tune.py` (Claude's exact flip engine). You own
`research/lowdesign/codex3/` and run directories
`runs/<UTC stamp>-desktop-lowdesign-codex3-<name>/`. Do not edit anything else. No pods, no
spending, no git commits. You may import `research/lowdesign/claude/exact.py` and
`research/lowdesign/codex2/experiment.py` read-only, or copy what you need into your
directory.

## State of play at 2λ (80 cells, ceiling 205.11629, Im χ 1e-4)

| Design | η at f = 1 | Q | Where |
|---|---:|---:|---|
| Old floor | 24.366 | 1,675 | `runs/20261102T23*floors-L2-imchi4/*/designs.jsonl` |
| Old floor after exact 1-opt/2-opt ascent | 38.189 (local optimum, 4,076 moves) | 3,720 | `runs/20261111T154147Z-desktop-lowdesign-claude-flip-L2-best/designs.jsonl` |
| Your fixing result | 65.2997 | 7,784 | `runs/20261111T155632Z-desktop-lowdesign-codex2-repair-fine/designs.jsonl` |
| Fixing result after exact ascent, still running | 73.921 at 2,100 moves | 8,413 | `runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-flip-L2-codexfine/mask-latest.txt` |
| Best grey | 71.866 | | `runs/20261111T160115Z-desktop-lowdesign-codex2-grey-release/best_grey.npy` |

Facts about the exact engine: with G = A⁻¹ on design × design (one LU plus N solves, about
12 s at 2λ), every single flip is scored exactly in O(1) and every pair in O(1); a full pair
scan takes 2 to 3 s; an accepted move is a rank-k update of G. It agrees with fresh solves
to 1e-11. The binary 73.9 already exceeds the best grey 71.9, so the grey optimizer is now
the weaker part.

The absorption limit is Q ≈ 6·10⁴ and the incumbent has Q ≈ 8,400, so radiation still
dominates its loss. A design near the ceiling needs several times the incumbent's Q at the
same or better overlap with the source.

## Goal

Raise the binary η at f = 1 above 74 at 2λ, as far as you can, and explain what limits it.

## Ideas to weigh (you may rank and replace them; say why)

1. **Release and re-fix cycles (large-neighbourhood search through the continuous
   relaxation).** From the binary incumbent, release a chosen set of pixels to grey (a
   spatial patch, the pixels with the largest |lam_j x_j|, a random subset, or the
   interface pixels), optimize them continuously with the rest held binary, re-fix them
   incrementally, then run the exact ascent. Accept if better. Vary the neighbourhood.
2. **Exact k-opt beyond pairs** using G: triples restricted to the top candidates, or
   "ejection chains" where a harmful flip is allowed if a second and third flip more than
   repay it. The pair scan is already exhaustive, so any gain must come from k ≥ 3.
3. **A Q-targeted objective.** Use the resonance's complex eigenfrequency (exact.modes
   solves K v = ω²(I + χρ)v by shift-invert) to compute dQ/dρ and d(overlap)/dρ separately,
   and push Q up while holding the overlap, either in the grey stage or as a flip criterion.
4. **Longer and better-conditioned grey optimization**: your grey runs stopped prematurely
   several times. Try a trust-region or MMA-style method (write a small MMA or use
   scipy's `trust-constr` / `SLSQP` on a reduced variable set), restarts with perturbation,
   and the lossless or lower-loss objective as a guide for Q.
5. **Symmetry.** The 80-cell instance is not mirror-symmetric (the source sits half a cell
   off the axis), but it is nearly so. Check whether symmetrizing the incumbent, or
   restricting to near-symmetric designs, helps or hurts.
6. **Different basins.** The fixing pipeline from other starts (uniform, noise) is running
   on a pod; when its masks land under `runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L2/`
   use them as additional incumbents. Crossover between good designs (take one half or a
   region from each, then repair with release/re-fix) is a cheap test of whether basins
   combine.

## Rules of evidence

- A binary mask's η at f = 1 from `builder/ldos_score.py --no-dense --ceiling 205.11629420071129`
  is the only result. Report grey values as grey.
- Keep a `designs.jsonl` of every accepted incumbent and re-score the final ones.
- For each idea: expected gain, cost, confidence and a falsifier before running; then what
  happened, including failures.
- Desktop limits: at most 4 processes, single-threaded each except one exact-engine process
  which may use 4 threads; under 6 GB; `nice -n 10`.

Write `research/lowdesign/codex3/REPORT.md` as you go. Final message: the best binary η,
what produced it, and the main negative results.
