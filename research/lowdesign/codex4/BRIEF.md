# Brief for Codex (fourth session): Track F, release and re-fix on the new 2λ incumbent

Read `research/lowdesign/README.md` (problem, rules, limits, interpreter) and your own
`research/lowdesign/codex3/REPORT.md` (Track E: phase-constrained SLSQP release and re-fix
cycles plus exact ascent raised 73.92 to 81.89). You own `research/lowdesign/codex4/` and run
directories `runs/<UTC stamp>-desktop-lowdesign-codex4-<name>/`. Do not edit anything else.
No pods, no spending, no git commits. You may import or copy from
`research/lowdesign/codex3/` and `research/lowdesign/claude/` read-only.

## What changed since Track E

The pipeline "bound seed, long grey L-BFGS, incremental fixing with a fine schedule, exact
1-opt/2-opt ascent" now gives much better binary designs at 2λ (80 cells, Im χ 1e-4,
ceiling 205.11629420071129). All values are independently scored, and the best is confirmed
by the dense certifier-form scorer too.

| Run (under `runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L2/`) | Grey iterations | Fraction kept free per fixing stage | After fixing | After exact ascent | Q |
|---|---:|---:|---:|---:|---:|
| `seed-g5000-s75` | 5,000 | 0.75 | 78.056 | 80.393 | 9,462 |
| `seed-g5000-s90` | 5,000 | 0.90 | 86.223 | 91.381 | 11,868 |
| `seed-g5000-s95` | 5,000 | 0.95 | 51.976 | 98.088 | 13,309 |
| `seed-g8000-s90` | 8,000 | 0.90 | 92.532 | 94.849 | 12,636 |
| `seed-g8000-s97` | 8,000 | 0.97 | 99.739 | **101.705** | 14,312 |

Each run directory has `grey.npy` (the grey design before fixing), `designs.jsonl` (after
fixing) and `flip/designs.jsonl` (after the exact ascent, a 1-opt/2-opt local optimum; use
the last row's `mask`). The five binary designs are different local optima of the same
family: the 101.705 and your 81.891 mask differ in 1,467 pixels.

For scale: at 3λ the same pipeline reaches 606.78 against a ceiling of 687.16 (88%), and at
5λ 1,213.7 against 1,610.4 (75%). At 2λ the best is 50% of the ceiling. So 2λ is where the
gap is widest, and the question is whether the search or the relaxation is responsible.

## Goal

Raise the binary η at f = 1 at 2λ above 101.705, as far as you can in the time, starting
from the incumbents above. Say what the evidence suggests about why 2λ sits at half its
ceiling when 3λ sits at 88% of its own.

## Time

You have 45 minutes of wall time for experiments. Budget it up front. Write the report with
whatever is finished at that point; do not start new experiments after 40 minutes.

## Suggested order (you may change it; say why)

1. Your Track E cycle (interface release, phase-constrained SLSQP, staged re-fix, exact
   ascent) applied to the 101.705 mask. This is the tested method. Run the exact ascent with
   Claude's engine or yours.
2. The same from the 98.088 and 94.849 masks, in parallel, to see whether the basins converge
   to one value or stay apart.
3. Crossover between two incumbents (they agree on most pixels): release exactly the pixels
   where two good masks disagree, optimize those continuously from the midpoint, re-fix, then
   exact ascent. This is a cheap test of whether a better design lies between them.
4. Only if time remains: a diagnostic for the 2λ gap. Loss partition (absorption against
   radiation) of the 101.705 mask as in your Track E report, and the same for the 3λ winner
   `runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L3/seed-g5000-s75/flip/designs.jsonl`
   (120 cells, one solve each; do not run exact engines at 3λ).

## Rules of evidence

- A binary mask's η at f = 1 from
  `builder/ldos_score.py DESIGNS.jsonl --no-dense --ceiling 205.11629420071129` is the only
  result. Report grey values as grey. A raw value after re-fixing is not a verdict on a
  cycle: run the exact ascent before judging it.
- Keep a `designs.jsonl` of every accepted incumbent (fields `L_cells`, `imchi`, `mask`,
  `eta_polished`, `start`) and re-score the final ones.
- State expected gain, cost, confidence and a falsifier before each experiment, briefly.
- Desktop limits: at most 4 processes, single-threaded each except one exact-engine process
  which may use 4 threads; under 6 GB in total; `nice -n 10`.

Write `research/lowdesign/codex4/REPORT.md` as you go, with the result and the main negatives
at the top. Final message: the best binary η, what produced it, and what you learned about
the 2λ gap.
