# Track D report — experiments in progress

The pre-experiment reasoning and ranked hypotheses are in REVIEW.md. The review
was completed before the first experiment launch. All experiments use imported
`builder.ldos_topopt.Grid`, L_cells = 80, χ = 5 + 10⁻⁴i and f = 1. No structured
cavity sweep, new exact-flip scorer, eigenmode tracking or binary loss annealing
is implemented here; those belong to Tracks A/B.

## Initial protocol and findings

- Long unfiltered continuous optimization: L-BFGS-B on −log η with analytic
  adjoint gradients, 3,000 iterations, ftol = 1e−13, gtol = 1e−7, maxcor = 20,
  maxls = 40. Two initializations: supplied bound density and uniform 0.5.
  Log transformation preserves the maximizers but changes numerical conditioning.
  No filter, artificial loss, grey penalty or projection schedule.
- Randomized rounding: 32 samples each from independent raw density, conically
  filtered density at radii 2 and 4 pixels, and Gaussian-copula rounding at
  correlation scales 1.5 and 3 pixels. Copula fields use periodic boundaries and
  analytic variance normalization so their marginal probabilities equal ρ.
  Five winners each get at most 200 evaluations of the *existing* baseline
  `flip_polish`. Nineteen deterministic thresholds provide controls.
- Next: repeat rounding on the best long-run grey density, then incrementally
  fix pixels while reoptimizing those still free. No dual-multiplier claim is
  made for endpoint-distance ordering.
- Bound-seed directional adjoint check agrees with central differences to
  7.1e−10 relative error at step 1e−3. Final saved grey values will be independently
  recomputed, and all reported binary masks will be freshly rescored by
  `builder/ldos_score.py --ceiling 205.11629420071128`.

Running directories:

- `runs/20261111T155317Z-desktop-lowdesign-codex2-grey-bound/`
- `runs/20261111T155317Z-desktop-lowdesign-codex2-grey-uniform/`
- `runs/20261111T155317Z-desktop-lowdesign-codex2-round-seed/`

Each has config.json with the exact command, parameters, predicted runtime,
versions and input/script hashes, plus designs.jsonl. Processes are niced to 10,
with OMP/OpenBLAS/MKL threads set to one. Python bytecode writes are disabled to
avoid modifying imported directories. At most three worker processes are
currently active; measured peak memory per worker is under 160 MB.

No final result or mechanism is claimed yet. The prior binary floor of 24.366
and ceiling of 205.11629 are reference values, not new Track D achievements.

## Interim update: first 1,000 grey iterations

Bound seed: η_grey = 41.62449 after 500 iterations and 48.76381 after 1,000;
this supports the narrow hypothesis that the earlier short optimization was
limiting. It does not establish stationarity or closeness to the binary optimum.
Uniform seed stopped after 356 iterations at 16.54684 with a projected log-gradient
mapping norm of 0.1423 despite SciPy's relative-function-change success flag.
A restart from its saved density is running for the remaining 2,644 iterations,
allowing up to eight further memory resets if premature stopping recurs. This
is an adaptive diagnostic, not a pre-registered equal-algorithm comparison.

All 160 original-seed random samples are below the previous floor. The sampler
is a heuristic on the inferred density, not randomized rounding of primal SDP
moments. Its full distribution and exact masks are saved. Independent rescoring
uses the scorer's `--no-dense` option for these 184 binary rows, which still
performs a fresh full-grid Maxwell solve for each mask. Dense 6,400 × 6,400
cross-checks are reserved for selected masks to keep the desktop workload small.
The first dense cross-check agrees with the FDFD threshold score 2.96003987.

## Interim protocol adjustment: premature convergence and repair

The bound run also stopped prematurely, at 1,139 iterations, η_grey = 49.40643,
projected log-gradient mapping norm 0.16063. It is being continued for up to 6,000
additional iterations with up to 16 memory resets. The reported solver success
flag is not used as a convergence certificate. NLopt is unavailable in the given
interpreter; this is the explicitly permitted L-BFGS-B alternative, not an exact
MMA reproduction.

To use the desktop budget while that continuation runs, both fixing schedules
start from the same 49.40643 checkpoint. Coarse leaves 3,200, 1,600, 800, 400, 200,
100, 50, 20, 10, 5, 2, 0 pixels free, with 200 iterations per nonempty stage.
Fine leaves 4,800, 3,600, 2,700, 2,000, 1,500, 1,100, 800, 600, 450, 320, 220, 150,
100, 65, 40, 25, 15, 8, 4, 2, 0 free, with 100 iterations per nonempty stage.
These are similar nominal iteration budgets, not precisely equal solve budgets;
actual counts and premature stopping will be reported. Pixel ordering is by
current min(ρ,1−ρ), stable by pixel index for ties. Fixed choices never reopen.
Intermediate repaired states remain grey and do not establish binary floors.

## Interim result: binary fixing outcome (independent scoring pending)

The coarse schedule reached exact 0/1 values before its final nominal fixing
stage: optimizer η = 58.323047 at f = 1, greyness exactly zero. This is a candidate
new floor, not yet claimed as validated. An intermediate stage had η = 61.26325
with only ten actually fractional pixels. That small residual set makes a full
2^10 binary completion search feasible on the desktop. This is an adaptive
extension of the fixing experiment and the review's small-free-set idea: score
all assignments by fresh Grid solves, then independently rescore the resulting
binary masks. It can establish the best completion of that fixed background at
floating-point accuracy; it cannot establish global optimality over all pixels.
The fine schedule has reached grey η = 70.53424 with 320 nominally free pixels.

## Verified fixing results

The independent FDFD scorer confirms coarse binary η = 58.3230473652 and fine
binary η = 65.2996646158 at f = 1, both below 205.1162942007. Baseline flip polish
leaves both unchanged within its 300-evaluation budget. The fine design reaches
31.835% of the ceiling, about 2.68× the supplied old floor. This is a new feasible
lower bound, not evidence that the ceiling is tight.

The fine schedule's best intermediate grey value is 71.1857643293 (stage 10,
220 nominally free pixels). An additional unfiltered continuation from that
checkpoint releases all 6,400 variables. This adaptive diagnostic checks whether
the fixing trajectory provides a useful warm start; it is not an independent
random seed or an isolated test of one numerical optimizer setting.

## Independent cross-check and restricted enumeration

The dense Green-function scorer gives η = 65.29966461586014 for the fine winner,
versus fresh FDFD 65.29966461577757 (difference 8.26e−11). The dense cross-check is
in the fine run's `winner.scores.jsonl`.

All 1,024 assignments of the ten fractional pixels in coarse stage 5 were
scored. The best is 58.7370411172 (assignment code 162), median 27.0019132687,
minimum 5.2652473570; 549 assignments exceed 24.366. The baseline 300-evaluation
polish did not improve the winner. All 1,025 saved rows, including the polished
copy, are being independently rescored. This is a conditional exhaustive result,
not a proof over 6,400 pixels and not an interval-arithmetic certificate.

The second randomized-rounding batch uses fine stage 10 (grey 71.1857643293),
the best completed grey repair checkpoint when selected. It is explicitly a
partially fixed, repaired density, not the output of the unrestricted long run.
This distinguishes raw dual-seed failure from what rounding can do after
continuous repair has already built a strong physical response.
