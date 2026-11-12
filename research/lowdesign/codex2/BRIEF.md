# Brief for Codex (second session): Track D, how to find the best design

Read `research/lowdesign/README.md` first for the problem, the rules, the limits and the
Python interpreter. You own `research/lowdesign/codex2/` and run directories named
`runs/<UTC stamp>-desktop-lowdesign-codex2-<name>/`. Do not edit anything else. No pods, no
spending, no git commits. Another Codex session owns `research/lowdesign/codex/` (structured
seeds); Claude owns `research/lowdesign/claude/` (exact flip scoring, peak tracking, tuning).
Do not duplicate those two.

## The question

We have certified ceilings and weak designs. The general problem is: given a physics
objective over 6,400 to 160,000 binary pixels, with a sharp resonance, find a design near
the global optimum, and know how near. Go deep on this problem as a whole, and draw on how
other fields find their best designs. Then test the most promising ideas on our instance.

## Facts from today's literature pass (docs/lit-review/2026-11-11-low-loss-designs.md)

- The Princeton paper's designs (arXiv 2504.10469) are grey: no filter, no binarization.
  They start from χ_inf = P_D / E_t clipped to [0, 1], taken from the bound's solution, and
  refine with MMA for up to 15,000 iterations at the real frequency. They report designs
  within a factor of two of the bound.
- Shaker, Martinez de Aguirre Jokisch, Chao and Johnson (arXiv 2511.16643) track the
  resonance with a shift-invert eigensolver and evaluate the LDOS at Re(ω*). On a 3λ
  region with ε = 6 + 1e-4 i they reach about 2.9 times below the bound with Q about 39,000,
  binary except a one-pixel interface layer. They use a conic filter of 0.1λ, projection
  with β 8, 16, 40, ∞, and artificial loss annealed to zero.
- Our continuous designs reach 27 to 38 at 2λ (ceiling 205), with 60 to 150 L-BFGS
  iterations per projection stage. So our continuous optimizer is weak before any rounding.
These came from a literature agent. Treat them as leads to verify, not as settled.

## Part 1: a written review (research/lowdesign/codex2/REVIEW.md)

For each field below: what the design problem is, how its practitioners find the best
designs they know, how they know how good those are, and what transfers to our problem.
Be concrete: name the algorithm and what it would mean for a pixel mask with a sharp
resonance at fixed frequency.

- Structural and compliant-mechanism topology optimization (SIMP, level sets, MMA and GCMMA,
  robust formulations, discrete methods such as TOBS and sequential integer programming,
  global optimality by branch and bound on trusses).
- Antenna and microwave design (pixelated antennas, direct binary search, genetic
  algorithms, characteristic-mode and port-based methods).
- Acoustics and phononic crystals; mechanical and photonic band-gap design.
- Combinatorial optimization proper: mixed-integer SDP and SOCP, branch and bound with the
  relaxation as the bound, rounding schemes with guarantees (randomized rounding of an SDP
  solution, Goemans-Williamson style), local search with exact low-rank updates, tabu,
  simulated and quantum-inspired annealing, large-neighbourhood search.
- Fields where the relaxation's solution seeds the design: compressed sensing rounding,
  MIMO detection (sphere decoding, semidefinite relaxation plus randomization), sensor
  placement, truss and filter design.
- Protein and molecule design, chip placement, aerodynamic shape: only where a method
  genuinely transfers.
- Inverse design in nanophotonics beyond density methods: level sets with shape
  derivatives, eigenmode-tracking formulations, inverse design by fabrication-constrained
  generators, reinforcement learning or generative models as proposal distributions.

End the review with a ranked list of at most eight experiments for our instance, each with
the expected gain, the cost in solves, your confidence, and what would falsify the idea.

## Part 2: experiments at 2λ (80 cells, ceiling 205.116, floor 24.366)

Run the top two or three ideas that the other tracks do not cover. Strong candidates, unless
your review ranks others higher:

1. **Reproduce the grey benchmark.** A long unfiltered continuous optimization from the
   bound's seed (`runs/20261110T155715Z-desktop-bound-seed-L2-imchi4/seed_rho.npy`, see
   `research/lowerbound/bound_seed.py`) with MMA or a long L-BFGS-B run, thousands of
   iterations. Does the grey design reach about 100 at 2λ? This calibrates everything else.
2. **Randomized rounding from the relaxation.** Our certified dual gives a field P and a
   density in [0, 1]. Sample binary masks from it (and from its filtered versions), score
   them, and polish the best. Report the distribution.
3. **Relaxation-guided local search.** Use the certified dual's per-pixel multipliers as a
   guide for which pixels are "decided" and which are free; search only over the free ones.
4. **Artificial-loss or complex-frequency annealing, decoupled from the projection
   schedule**: optimize the Lorentzian-averaged LDOS at width γ, binarize while the
   resonance is wide, then narrow γ on the binary mask with a discrete search.

Use `Grid` from `builder/ldos_topopt.py` by import. For speed, note that A changes only on
its diagonal, so one sparse LU serves both the forward and the adjoint solve.

## Report

`research/lowdesign/codex2/REPORT.md`: results per experiment with η at f = 1 for binary
masks (re-scored by `builder/ldos_score.py`), grey values labelled as grey, negative results,
confidences and falsifiers, and an exact command list for anything too large for the desktop
limits. Write partial findings as you go.
