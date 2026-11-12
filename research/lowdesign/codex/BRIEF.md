# Brief for Codex: Track B, structured high-Q seeds

Read `research/lowdesign/README.md` first. It defines the problem, what is already known, the
rules and the Python interpreter to call. You own `research/lowdesign/codex/` and run
directories named `runs/<UTC stamp>-desktop-lowdesign-codex-<name>/`. Do not edit anything
else. No pods, no spending, no git commits.

## Goal

Find binary designs at Im χ 1e-4 that beat 24.366 at 2λ (80 cells, ceiling 205.116) and
74.956 at 3λ (120 cells, ceiling 687.163), starting from physically motivated structures
instead of a uniform or random start. A result that explains why a family cannot work is
also useful.

## Why this track

Topology optimization from uniform and random starts stalls near 12% of the ceiling, and its
continuous designs reach only 27 to 38 at 2λ. The single-mode estimate
η ≈ Q |E(r_s)|² λ² / (π² ∫ ε|E|² dA) says the ceiling needs a compact, high-Q mode whose
evanescent field reaches the source 0.1875λ outside the square. Claude's back-of-envelope
numbers: a whispering-gallery disc filling the 2λ square gives η of order 10 to 20 even at
the absorption-limited Q of 6·10⁴, because its outer field at the source is weak. A small
defect mode close to the source-facing edge, held by a Bragg mirror on the other sides, could
reach 200 with Q of a few thousand. These numbers are estimates. Test them.

## Work, in order

1. **Scoring harness.** A function that takes a mask and returns η at f = 1, the peak η over
   frequency near f = 1, the peak frequency and Q from the linewidth. Reuse `Grid` from
   `builder/ldos_topopt.py` by import (do not edit it). For a frequency scan, rebuild the
   operator at ω' = 2π f with `ldos.vacuum_operator(nx, ny, h, npml, omega=ω')` and use
   ω'² χ in the material term; η(f) = Im x_s(f) / Im x0_s(f). Check that f = 1 reproduces
   `builder/ldos_score.py` on one existing mask to 1e-9.
2. **Families**, rasterized by pixel-centre inclusion, each with a small parameter set:
   - concentric Bragg rings (an "onion") around a centre at depth c inside the square from
     the source-facing edge on the source's row, with a core defect; parameters c, core
     radius, period, duty cycle, number of rings, and whether the first layer facing the
     source is thinned;
   - a square or triangular lattice of high-index rods with a defect (TM gaps favour rods),
     defect near the source-facing edge;
   - discs and rings (whispering-gallery), as the baseline the estimate says is weak;
   - anything else you judge promising: say why before you run it.
3. **Sweeps at 2λ.** Rank by peak η first (tuning-independent), and record η at f = 1.
   Coarse sweep, then refine around the best. Keep every evaluated point in a JSONL.
4. **Refinement of the top seeds.** (a) Tune the peak onto f = 1 with the family's own
   parameters and with single-pixel flips. (b) Use the seed as the start of
   `builder/ldos_topopt.py`-style optimization (import its functions; a start at a high β
   keeps the structure) and its flip polish. Report continuous, thresholded and polished η.
5. **3λ** for the families that worked at 2λ.
6. **Report** in `research/lowdesign/codex/REPORT.md`: a table of families with best peak η,
   Q, η at f = 1 and the parameters; the best binary masks in a `designs.jsonl` re-scored by
   `builder/ldos_score.py`; what failed and why; your confidence in each mechanism claim
   and what would falsify it; and an exact command list for any sweep too large for the
   desktop limits.

## Checks that guard against fooling yourself

- A mask scoring above its ceiling means a bug. Stop and find it.
- Peak η at f ≠ 1 is a diagnostic. Only η at f = 1 on a binary mask is a result.
- The Q estimate from a Lorentzian fit should agree with the half-width of the scanned peak.

Keep going until the report is written. Write partial findings to REPORT.md as you go, so a
stopped session still leaves a record.
