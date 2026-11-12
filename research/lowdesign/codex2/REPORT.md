# Track D: long grey optimization, randomized rounding, and incremental fixing

Completed 2026-11-11. The cross-field review and prospective ranking were written
in [REVIEW.md](REVIEW.md) before experiments. Interim findings and protocol
adjustments are preserved in [PROGRESS.md](PROGRESS.md).

## Result

**Best exact binary design at 2λ: η = 65.2996646158 at f = 1.** Independent FDFD
scoring gives 65.29966461577757; the dense Green-function scorer gives
65.29966461586014. This is **31.8354% of the certified ceiling 205.1162942007**,
and **2.6800×** the previous recorded floor 24.36565437. The ceiling/binary ratio
is still 3.1412: this is a substantially better feasible design, not a near-global
optimality certificate.

- Binary mask: [fine fixing designs](../../../runs/20261111T155632Z-desktop-lowdesign-codex2-repair-fine/designs.jsonl), row `start = fixed` (the polished row is identical).
- Independent scores: [FDFD](../../../runs/20261111T155632Z-desktop-lowdesign-codex2-repair-fine/designs.scores.jsonl), [dense cross-check](../../../runs/20261111T155632Z-desktop-lowdesign-codex2-repair-fine/winner.scores.jsonl).
- **Best saved grey design: η = 71.8662166425**, independently recomputed using `builder.ldos_score.fdfd_eta` on its continuous density. [Density](../../../runs/20261111T160115Z-desktop-lowdesign-codex2-grey-release/best_grey.npy), [fresh grey score](../../../runs/20261111T160115Z-desktop-lowdesign-codex2-grey-release/grey_fresh_score.json). This is **not a binary floor**.
- The direct unfiltered bound-seed trajectory reached **grey 61.8182413540**. The better grey result used a partially fixed/repaired warm start before releasing all pixels.

Post-experiment ranking: **(1) incremental fixing with continuous repair;
(2) long bound-seeded grey optimization with stopping diagnostics;
(3) randomized rounding after physical repair.** Raw dual-seed rounding ranks
poorly. This updates, rather than retroactively changes, the prospective ranking
in REVIEW.md.

## Common protocol and validation

All runs use the repository's `Grid(80)`, χ = 5 + 10⁻⁴i, λ/40 grid, offset-family
source and fixed ω = 2π. One sparse LU supplies both the forward and transpose
adjoint solve. There is no frequency search, eigenmode tracker, artificial loss,
new exact-flip algorithm, structured cavity sweep, or modification of builder or
certifier code. All polishing uses the existing `flip_polish` baseline.

Continuous runs minimize −log η with L-BFGS-B, maxcor 20, ftol 1e−13, gtol 1e−7,
maxls 40 and box constraints [0,1]. There is no filtering, projection or grey
penalty in these runs. Log η has the same maximizers as η, but affects numerical
conditioning. Directional central-difference checks precede each long run;
the initial bound-seed check agrees to 7.05e−10 relative error at step 10⁻³.
The saved checks cover both initializations and the later warm starts.

**All 1,407 saved binary rows were freshly rescored by `builder/ldos_score.py`**
with ceiling 205.11629420071128. Most use `--no-dense`, which still performs fresh
full-grid material and vacuum solves per row. The initial uniform controls and
the best binary mask also have dense checks. No mask exceeded the ceiling.
All masks have exactly 6,400 characters drawn from {0,1}; all have the required
L_cells, imchi, mask, eta_polished, method and params fields. Optimizer/FDFD
scores agree at the reported precision. The independent dense winner differs
by 8.26e−11. The enumeration audit confirms all assignments occur once with an
identical fixed background. Seven saved grey densities were independently
recomputed, including the best intermediate grey state from each fixing run.
See [summary.json](summary.json), [audit.log](audit.log), and [summarize.py](summarize.py).

## Experiment 1: how much does a long grey run recover?

The supplied clipped bound seed and a homogeneous 0.5 control were initially
given 3,000 iterations each. Both stopped early on SciPy's relative objective
change criterion while their projected gradients remained large. We therefore
restarted from saved densities, resetting L-BFGS memory after subsequent early
stops. The bound continuation had a 6,000-iteration cap and 16 resets; the
uniform continuation had a 2,644-iteration cap and eight resets. The reset caps
were exhausted before the requested iteration caps. **Report actual work, not
those requested caps, as the run length.**

| Trajectory | Actual accepted iterations | Final grey η | Projected log-gradient mapping ∞ norm | Hard threshold η | Threshold + baseline polish η |
|---|---:|---:|---:|---:|---:|
| Bound seed, initial run | 1,139 | 49.406430 | 0.16063 | 1.167142 | 5.495412 |
| Bound seed, initial + continuation | 4,260 | 61.818241 | 0.14771 | 1.057485 | 6.284062 |
| Uniform, initial run | 356 | 16.546844 | 0.14230 | 2.960040 | 11.998450 |
| Uniform, initial + continuation | 2,508 | 25.512423 | 0.06497 | 1.119453 | 11.788124 |
| Release all variables from fine repair stage 10 | 1,830 additional | 71.866217 | 0.02594 | 7.235405 | 10.423387 |

The mapping norm is ‖ρ − clip(ρ + ∇log η,0,1)‖∞, evaluated on the free variables.
These final norms do **not** support stationarity. “Success” in SciPy's return
record must not be interpreted as convergence to a local optimum.

On the initial bound trajectory, grey η was 41.62449 at 500 iterations and
48.76381 at 1,000. Long optimization demonstrably helps. The grey target near
100 was not reached. This does not refute the Princeton result: NLopt was
unavailable, this used the permitted L-BFGS-B alternative, the paper's strongest
cases use different/scraped seeds, and the paper's 15,000-iteration protocol was
not reproduced. The brief's literature leads were independently checked in
REVIEW.md; no exact 2λ paper value of 100 is assumed.

Confidence: high in the measured improvement and nonstationary stopping;
moderate that the bound seed is useful relative to this one homogeneous control;
low in any assertion about the best attainable grey value. Falsifiers: checked
MMA or better-conditioned runs that remove the apparent seed advantage at equal
cost, or an independent physical score that fails to reproduce the saved result.

## Experiment 2: rounding distributions, including the negative cases

Each of two densities receives 32 samples from each of five distributions, for
**320 random masks**, plus 19 threshold controls per density. Densities are:
(a) the original supplied bound seed, and (b) fine fixing stage 10, grey η =
71.18576433. The latter was the best completed repair checkpoint when selected;
it is **not** the unrestricted long-run density. Each family winner receives
200 baseline polish evaluations. Threshold controls are unpolished.

Bernoulli rounding uses independent uniforms. Filtering first applies the
repository conic filter at radius 2 or 4 pixels to the density. Copula rounding
smooths independent Gaussian noise at σ = 1.5 or 3 pixels with periodic boundary
conditions, divides by the exact kernel-derived standard deviation, and applies
the Gaussian CDF. It preserves each pixel's marginal probability but correlates
choices. Periodic correlation across opposite edges is an implementation choice,
not a physical boundary condition. All samples use seed 20261111.

These are heuristic distributions over inferred densities, not samples from
primal SDP moments, and have no Goemans–Williamson approximation guarantee.

| Density | Rounding | Min | Median | Mean | 90th percentile | Max | Samples > old floor | Polished winner |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Raw seed | bernoulli | 0.8185 | 0.9201 | 0.9096 | 0.9660 | 0.9838 | 0/32 | 3.4663 |
| Raw seed | filtered-r2 | 0.7742 | 0.8921 | 0.8828 | 0.9325 | 1.0173 | 0/32 | 2.9180 |
| Raw seed | filtered-r4 | 0.6937 | 0.8332 | 0.8463 | 0.9475 | 1.0110 | 0/32 | 3.1286 |
| Raw seed | copula-s1.5 | 0.6338 | 0.9029 | 0.8995 | 1.0506 | 1.1582 | 0/32 | 3.6568 |
| Raw seed | copula-s3 | 0.5937 | 0.8692 | 0.8885 | 1.0724 | 1.1976 | 0/32 | 2.0510 |
| Repaired grey | bernoulli | 2.0223 | 23.7621 | 27.6758 | 53.2329 | 64.3869 | 16/32 | 64.3869 |
| Repaired grey | filtered-r2 | 1.0672 | 1.2539 | 1.5546 | 1.4577 | 8.9034 | 0/32 | 9.4934 |
| Repaired grey | filtered-r4 | 1.1241 | 1.2754 | 1.2876 | 1.4061 | 1.4633 | 0/32 | 3.0216 |
| Repaired grey | copula-s1.5 | 2.2154 | 12.9980 | 18.6150 | 39.8463 | 58.5501 | 10/32 | 58.5501 |
| Repaired grey | copula-s3 | 2.3807 | 11.2913 | 14.8502 | 30.7620 | 57.1526 | 5/32 | 57.1526 |

Best deterministic threshold among 0.05, 0.10, …, 0.95: raw seed **1.444164** at
0.85; repaired grey **33.750366** at 0.40. Thus random rounding can outperform
this small threshold scan after repair, but did not beat incremental fixing's
65.299665. Original-seed rounding plus polish peaked at only **3.656790**.

Filtering the repaired density increases Σp(1−p) from **44.38** to **464.88**
(radius 2) or **805.11** (radius 4). Expected Hamming distance from each
probability field's own half-threshold mask rises from **73.34** to **659.32**
or **1,179.33**. Filtering reintroduces uncertainty into already fixed geometry;
it is not merely a gentler version of the same rounding distribution. These
computed diagnostics are in each rounding run's `probability_diagnostics.json`.
They support a plausible explanation for degradation, but do not measure the
actual resonance shift or establish causation independently of other changes.

Confidence: high in these empirical distributions; low in extrapolating their
tails from 32 samples. No statistical significance or universal ordering of
correlation schemes is claimed. The prospective raw-seed rounding idea failed
to beat the floor. Its practical falsifier was met for this budget, not for all
possible relaxation-based randomization. A stronger proposal distribution with
reproducible equal-cost gains would overturn the negative recommendation.

## Experiment 3: incremental fixing, continuous repair, and small completion search

Both schedules start from the **same 49.406430 grey checkpoint**, before the
long bound-seeded continuation. At each stage: rank currently free pixels by
min(ρ,1−ρ), fix the most endpoint-like to their nearest binary value, then
optimize the remaining variables with the same continuous solver. Ties use
pixel order. Fixed pixels never reopen. This is a heuristic confidence ordering;
no dual multiplier is interpreted as proof that a pixel is decided.

- Coarse free counts: 3200, 1600, 800, 400, 200, 100, 50, 20, 10, 5, 2, 0;
  up to 200 iterations per nonempty stage, **808 actual iterations**.
- Fine free counts: 4800, 3600, 2700, 2000, 1500, 1100, 800, 600, 450, 320, 220,
  150, 100, 65, 40, 25, 15, 8, 4, 2, 0; up to 100 iterations per nonempty stage,
  **1,685 actual iterations**.

The nominal iteration budgets are similar, but early stopping makes the actual
costs unequal. The better fine result is not a controlled proof that smaller
batches are inherently superior.

| Schedule | Best intermediate grey η | Final exact binary η | After 300-evaluation baseline polish | Binary / best intermediate grey |
|---|---:|---:|---:|---:|
| Coarse | 65.060854 | 58.323047 | 58.323047 | 89.64% |
| Fine | 71.185764 | 65.299665 | 65.299665 | 91.73% |

Repair genuinely recovers the **fixed-frequency response** after a discrete
change: fine stage 6 goes from **1.511780 after fixing to 66.990620 after repair**;
stage 9 goes from **2.302396 to 70.534240**. This directly supports the operational
mechanism “leave continuous degrees of freedom to recover performance while
material choices become discrete.” We did not track eigenfrequencies, so it
does not prove that the same resonant mode is retuned at every stage. The actual
response may change modes or confinement patterns.

Confidence: high in the binary improvement and observed recovery; moderate-low
that endpoint-distance ordering explains the gain or will generalize. The
prospective retention criterion (≥25% of starting grey η) is comfortably met.
Falsifiers for the stronger mechanism claim: random fixing orders or equal-cost
optimizer restarts consistently match the method, or other seeds cannot retain
performance. Those controls remain unrun. Two schedules of one inherited seed
are not independent multistart evidence.

**Adaptive restricted completion.** Coarse stage 5 has grey η = 61.263250 with
ten actually fractional pixels. All 2¹⁰ = **1,024 assignments** were evaluated
with the other 6,390 pixels fixed. Pixel indices are
`[677,1516,2057,3514,3919,4088,4917,5337,5562,5625]` in the required pixel order.
Best assignment code 162 gives **58.7370411172**, median **27.0019132687**, minimum
**5.2652473570**; **549/1024** exceed the old floor. Baseline polishing leaves the
best unchanged. The assignments and independent scores are in the
[completion run](../../../runs/20261111T155952Z-desktop-lowdesign-codex2-complete10/designs.jsonl).

This is exhaustive conditional optimization at floating-point accuracy, with
all assignments and their common background audited. It is not a full-problem
certificate and uses neither interval arithmetic nor branch-specific dual
bounds. A better binary mask changing a fixed background pixel does not
contradict this conditional result. A missed assignment or an inconsistent
fresh score would invalidate it; the audit found neither.

**Adaptive release diagnostic.** Releasing all pixels from fine stage 10
improves grey η from 71.185764 to 71.866217, but its threshold scores only
7.235405 and its polished binary mask only 10.423387. The fractional count rises
from 210 to 4,164 (using 10⁻⁸ endpoint tolerance). Small grey-objective gains can
therefore erase much of the practical rounding advantage. The stronger grey
warm start is interesting; continued unrestricted greying is not a successful
binary strategy here.

## Negative results and remaining uncertainty

1. The grey benchmark near 100 was not reached; no continuous trajectory was
   shown stationary. More iterations, MMA, improved conditioning or scraped
   seeds remain open, rather than disproved.
2. Raw dual-derived probability rounding gives near-vacuum values. The dual
   field's objective near 205 is not a feasible mask or a probability guarantee.
3. Filtering before rounding was strongly harmful on the repaired density.
   The tested spatial copulas also underperformed independent rounding there;
   their smaller sample maxima do not establish a general theorem.
4. Thresholding the stronger unrestricted grey designs was still destructive:
   61.818241 → 1.057485 and 71.866217 → 7.235405. Baseline polishing did not repair
   either to the prior floor.
5. Baseline polish did not improve either fixing winner, the best restricted
   completion, or the best unfiltered repaired-density random sample within its
   budget. This is not a certificate of single-flip or multi-flip local optimality.
6. No global binary optimality claim, Q estimate, off-frequency peak claim,
   fabricated-device claim, dual-multiplier fixing guarantee, or 3λ/4λ transfer
   is made. The remaining certified gap is substantial.

## Cost, artifacts and exact commands

There were **10 experiment runs**, **15,277 objective/gradient factorizations**
and **4,400 baseline-polish factorizations**: **19,677 material-matrix
factorizations**, excluding the ten initial Grid vacuum solves and independent
validation. One objective/gradient evaluation shares one LU, rather than two.
The 1,407 independent binary rows require a material and vacuum solve each;
selected dense cross-checks and seven grey checks are additional.

Worker elapsed times sum to **2,381.8 s (39.7 worker-minutes)** with overlap;
this is not total wall time. At most four scientific processes ran concurrently,
all with `nice -n 10` and OMP/OpenBLAS/MKL threads set to one. All geometry solves
are 80 cells. Ordinary worker peak RSS was roughly 144–155 MiB. Dense checks ran
one at a time and use the existing 625 MiB matrix plus solve/copy workspace; no
full moment SDP or collection of dense inverse columns was allocated. No pods,
spending, commits, or edits outside the owned directories were made.

| Run suffix | Own material factorizations, including polish | Worker seconds |
|---|---:|---:|
| [grey-bound](../../../runs/20261111T155317Z-desktop-lowdesign-codex2-grey-bound/config.json) | 1,691 | 187.2 |
| [grey-uniform](../../../runs/20261111T155317Z-desktop-lowdesign-codex2-grey-uniform/config.json) | 696 | 67.6 |
| [round-seed](../../../runs/20261111T155317Z-desktop-lowdesign-codex2-round-seed/config.json) | 1,179 | 125.8 |
| [grey-uniform-restart](../../../runs/20261111T155446Z-desktop-lowdesign-codex2-grey-uniform-restart/config.json) | 2,973 | 351.0 |
| [grey-bound-restart](../../../runs/20261111T155611Z-desktop-lowdesign-codex2-grey-bound-restart/config.json) | 4,328 | 538.9 |
| [repair-coarse](../../../runs/20261111T155632Z-desktop-lowdesign-codex2-repair-coarse/config.json) | 1,407 | 174.3 |
| [repair-fine](../../../runs/20261111T155632Z-desktop-lowdesign-codex2-repair-fine/config.json) | 2,387 | 287.4 |
| [complete10](../../../runs/20261111T155952Z-desktop-lowdesign-codex2-complete10/config.json) | 1,324 | 157.9 |
| [grey-release](../../../runs/20261111T160115Z-desktop-lowdesign-codex2-grey-release/config.json) | 2,513 | 330.3 |
| [round-repaired](../../../runs/20261111T160342Z-desktop-lowdesign-codex2-round-repaired/config.json) | 1,179 | 161.3 |

Costs in this table are incremental: repair inherits the initial bound run;
release inherits a fine-repair checkpoint. Do not compare its 2,513 evaluations
with a from-scratch trajectory without charging those parents. The complete fine
binary route used the initial bound run plus fine repair; initial-run threshold
polish is an incidental control, not needed to generate the repair seed.

Every run has `config.json`, `designs.jsonl`, `designs.scores.jsonl`, `result.json`,
traces and an execution-time source snapshot. Configs contain exact launch
commands, parameters, predicted seconds, versions and input/script hashes. All
ten snapshot hashes were checked. The initial uniform run's provenance metadata
was explicitly corrected after the run: its original hash referred to an unused
seed file; it now hashes the actual uniform float64 array and retains the old
hash under an explicitly unused-reference field. No results changed.

[reproduce.sh](reproduce.sh) contains the exact ten experiment invocations and
independent scoring commands, in dependency order, with fresh UTC run names and
one worker at a time. Run from the repository with:

```bash
bash research/lowdesign/codex2/reproduce.sh
```

The original commands are also individually preserved in each linked config.
The analysis/audit command for the completed runs is:

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 nice -n 10 /nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3 research/lowdesign/codex2/summarize.py
```

No experiment above the desktop limits was attempted or needed; there is no
pending pod command or external job. The review's branch-and-bound, robust
projection, large-neighbourhood and learned-proposal ideas remain unimplemented
research suggestions, not jobs silently omitted from this report. Track A's
exact flip/tuning/loss methods and Track B's structured seeds remain separate.
