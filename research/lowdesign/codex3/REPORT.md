# Track E: binary η = 81.89113263766 at 2λ

Completed 2026-11-11. **Best binary η at f=1 is 81.89113263766**, independently
scored with the required `builder/ldos_score.py --no-dense --ceiling
205.11629420071129`. This is **39.9242% of the ceiling**, **10.7821% above** the
inherited 73.92087595 mask. The ceiling/binary ratio remains **2.50474**.
The model is the specified 80×80 offset-source problem, χ=5+10⁻⁴i, λ/40 grid.

- [Final binary masks](../../../runs/20261111T164820Z-desktop-lowdesign-codex3-validation/designs.jsonl): **third row**, method `closing exact triple`.
- [Independent scores](../../../runs/20261111T164820Z-desktop-lowdesign-codex3-validation/designs.scores.jsonl), [plain winning mask](../../../runs/20261111T164820Z-desktop-lowdesign-codex3-validation/mask-final.txt), and [closing-move checks](../../../runs/20261111T164820Z-desktop-lowdesign-codex3-validation/closing_checks.json).
- [Winner spectrum and loss balance](../../../runs/20261111T164838Z-desktop-lowdesign-codex3-winner-spectrum/diagnostics.json), [parent comparison](../../../runs/20261111T163511Z-desktop-lowdesign-codex3-parent-spectrum/diagnostics.json).
- [Complete audit and results](summary.json), [audit log](audit.log). Winning mask SHA-256: `ec6838a68c21db18ef92b9975598b7df2c305df902b0f39aeceabce995a50831`.

## What produced the improvement

The successful path used **three interface release/re-fix cycles, then one
spatial-patch cycle**, with phase-constrained SLSQP and exact binary ascent.
Every refixing stage rounded the most endpoint-like remaining variables, repaired
the continuous remainder, and ultimately enumerated all 256 assignments of the
last eight free variables. Full exact singles, pairs, and selected triples then
recovered tuning outside the released subset. The final closing triple flips
pixels **6349, 4688, 3140** relative to the last ascent mask; it was checked by a
fresh solve before independent scoring.

The phase formulation uses z=1/x_s, γ=−Im z, t=Re z/γ. Holding t at the parent's
value and minimizing log γ exactly maximizes η on that source-response-phase
constraint: η=1/[Im(x0_s)γ(1+t²)]. It keeps source coupling in the objective;
it is **not** a direct eigen-Q objective. Its derivative follows from the
transpose adjoint. The checks and practical comparison below do not establish
that this formulation is universally better than direct SLSQP.

The decisive mechanism is the combination of shape change and exact discrete
repair. The third interface cycle fell **80.981 grey → 5.948 binary → 81.058
polished binary**; the spatial patch fell **81.998 grey → 4.899 binary → 81.884
polished binary**. Raw rounding quality would have rejected both successful
geometries. Plain continuation of the original binary instead plateaued at
73.98237503.

## Measured outcomes

All binary values below are independently scored at physical loss and f=1.
Grey values are physical-loss continuous densities, not floors. A dash means
that full exact polishing was not run on that branch.

| Experiment | Best saved grey η | Raw completed binary η | Exact binary outcome |
|---|---:|---:|---:|
| Inherited mask, complete 1/2-opt plus restricted triple test | — | 73.920876 | **73.982375** |
| L-BFGS, 512 strongest-field pixels | 74.497086 | 57.228399 | — |
| L-BFGS, 512 interface pixels | 74.923472 | 72.964151 | — |
| L-BFGS, 768 random pixels | 75.769304 | 70.975511 | — |
| Direct SLSQP, 256 interface pixels | 75.732703 | 74.136803 | — |
| Phase SLSQP, same 256 interface pixels | 75.731332 | 74.237163 | 76.201752 before accepting a larger-cycle proposal |
| Phase SLSQP, 512 interface pixels from 74.237163 | 78.607940 | 68.788654 | **79.425762**, 300 moves |
| Same subset with a zero-loss guide and physical retuning | 78.595438 | 75.600463 | **78.883283**, 300 moves |
| New 512-interface cycle from a 78.888222 checkpoint | 80.981352 | 5.947968 | **81.057839**, 200 moves |
| 512-pixel spatial patch from 81.057839 | 81.998216 | 4.899388 | **81.883850**, 150 moves / time limit |
| Final continuation and fresh closing triple | — | — | **81.891132638** |

These are adaptive experiments with unequal costs, not independent multistart
trials or an equal-cost optimizer benchmark. The zero-loss guide's grey 92.151
belongs to a different loss and is deliberately excluded from the grey column.
The raw L-BFGS negatives do not establish failure of those neighborhoods after
full exact repair, which was not attempted on them.

## Physics: what limits this design

| Diagnostic | Inherited mask | Final winner |
|---|---:|---:|
| Physical η at f=1 | 73.92087595 | **81.89113264** |
| Physical peak η | 73.92107773 | 81.89115117 |
| Peak frequency | 1.0000000991 | 1.0000000238 |
| Fitted physical Q | 8,413.36 | **10,152.52** |
| Fitted zero-absorption Q | 9,658.60 | 12,035.06 |
| Zero-absorption peak η (diagnostic only) | 84.70603 | 96.86204 |
| Absorption / radiation fraction at f=1 | 12.708% / 87.292% | **15.422% / 84.578%** |

An 81-point physical spectrum and a dispersive Lorentzian fit distinguish
linewidth from background/asymmetry. The physical fits have relative RMS errors
1.52×10⁻⁵ and 2.78×10⁻⁵. The simpler one-sided half-height Q estimates are lower;
they are not used in this comparison. The direct discrete balance
Im x_s = ω² Imχ Σρ|x|² − Im(x†Mx) closes to <3×10⁻¹³ relatively across the scans.
“Radiation” here means the vacuum/PML remainder in this fixed discretization.

**Q increases 20.67%, while the fitted resonant-amplitude/Q coupling proxy falls
8.17%.** Their combination explains the ~10.8% response improvement. The winner
is already tuned: the off-frequency peak adds only 1.85×10⁻⁵ to η. Neither
retuning alone nor removing absorption from this same mask closes the gap.

Under a single-mode, unchanged-coupling extrapolation, the fitted loss rates
correspond to absorption Q≈64,905. Reaching η≈205 at the winner's current
coupling would require loaded Q≈25,649 and radiative Q≈42,407, about **3.52×**
its present radiative Q. This is a heuristic diagnostic, not an attainability
claim, a material-Q theorem, or a bound on other geometries. Radiation leakage,
source-coupling tradeoffs, and incomplete nonconvex optimization remain the
practical limits. No grid/PML convergence or fabrication claim is made.

## Main negative results and limits of the evidence

1. **Original-basin small moves stalled.** Complete single/pair scans at
   73.98237503 found no improvement above the 10⁻⁹ relative acceptance tolerance.
   Top-pair third completions and all 20 tested anchor-conditioned pair scans
   failed to escape that plateau. This is restricted, floating-point local
   evidence, not full 3-opt or global optimality.
2. **Extra anchor scans did not pay.** On a better ~80.83 mask, 48 full anchored
   scans found no better triple than cheap top-64-pair-plus-any-third completion.
   The cheap triples did beat the immediate best pair. Later, two tiny
   tolerance-qualified pair plateaus were escaped by triples, with gains about
   6×10⁻⁶ and 8×10⁻⁶; the larger gains earlier in ascent were not escapes from
   established pair optima.
3. **Lower-loss guidance lost after matched binary polishing:** 78.88328 versus
   79.42576, despite better raw completion and extra continuous work. The source
   phase target also differs, so this compares complete protocols, not loss alone.
4. **Hard symmetry was harmful.** Four mirror-symmetrized constructions scored
   0.93044–1.13948; reflecting the inherited mask scored 68.69233 with nearly the
   same linewidth. Nearby peak searches did not rescue the hard symmetrizations.
   Soft/near-symmetry constraints were not tested.
5. **Continuous stopping and binarization remain fragile.** L-BFGS repeatedly
   stopped with significant projected gradients; many SLSQP stages hit iteration
   caps. The patch needed 2,774 solves / 487 s, exceeding its 400 s prediction.
   No continuous KKT optimum was established. Its full binary pipeline succeeded,
   so the raw 4.90 score must not be reported as a failure of the patch idea.
6. **No final optimality claim.** Time limits stopped the later ascents. The
   closing scan found improving candidates, which were freshly tested and saved;
   no neighborhood scan followed the selected closing triple. Other local gains
   may remain. No alternative-basin pod masks arrived locally, so crossover and
   those starts were untested. Pure eigen-Q gradients and MMA were deferred.

## Validation, cost, and reproduction

**All 3,098 saved binary rows were independently rescored** with the
required no-dense scorer and ceiling; all masks have exactly 6,400 binary entries.
Maximum optimizer/scorer discrepancy is **4.41e-10**. All
saved experiment snapshots match their config hashes. The initial logger failure,
a later summary-only NumPy boolean serialization failure, and the early missing
`start` metadata repair are retained and explained in the chronological record;
no mask or objective was changed by those metadata fixes.

There were **21 completed worker runs**, totaling
**5272.7 worker-seconds (87.9 worker-minutes)**,
including diagnostics and final validation but excluding independent rescoring
and the failed initial inverse build. Continuous routines used **11,290
material solves**. At most four scientific processes ran concurrently, all at
`nice -n 10`; ordinary workers were single-threaded, with only the original
control exact engine allowed four threads. Maximum completed-worker RSS was
**1127.8 MiB**; memory stayed below 6 GB. No pods, spending,
commits, or edits outside the authorized directories were used. No experiment
is left running.

Each run's `config.json` records its command, parameters, predicted time, input
hash and implementation hash, and contains source snapshots and immutable input
masks. [experiment.py](experiment.py), [cycles.py](cycles.py),
[finalize.py](finalize.py), and [characterize.py](characterize.py) implement the
experiments. The imported Claude engine and builder files were read-only.
Costs along the winning lineage include its parent cycles; branch timings are
incremental and should not be presented as independent from-scratch costs.

To repeat the required winner check from the repository root:

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 nice -n 10 \
  /nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3 \
  builder/ldos_score.py runs/20261111T164820Z-desktop-lowdesign-codex3-validation/designs.jsonl \
  --no-dense --ceiling 205.11629420071129
```

[score_completed.sh](score_completed.sh) scores completed unscored runs;
[audit.py](audit.py) regenerates `summary.json` and validates masks, scores and
snapshot hashes. `cycles_state.json` and the seed provenance files preserve the
intermediate-checkpoint ancestry.

## Prospective decisions and chronological lab record

The following sections retain the hypotheses, falsifiers, adaptive decisions,
provisional measurements, failures and corrections written during the work.
The final independently scored conclusions above supersede provisional wording.

## Physics and optimization reasoning before experiments

For A = M − ω²χ diag(ρ), differentiating Ax = e_s gives
∂x_s/∂ρ_j = ω²χ λ_j x_j, where Aᵀλ = e_s. This is a transpose,
not a Hermitian adjoint. A binary flip is finite and must include its resolvent
denominator; the gradient alone is unreliable at a narrow resonance. The exact
Woodbury engine correctly retains that denominator. Its matrix and source
normalization will be checked against fresh physical solves.

Near one isolated resonance the response is approximately a Lorentzian with
height proportional to Q times source overlap. The supplied Q ≈ 8,400 implies
a half width ≈ 6e−5 in normalized frequency. Thus the optimization has a stiff
detuning direction and many softer shape directions. Maximizing Q alone can
lose source coupling or fixed-frequency tuning. A high grey objective does not
ensure good binary rounding, and a binary 2-opt optimum need not be a
continuous stationary point. Both observations motivate small continuous
neighborhoods and exact coordinated flips, not indiscriminate greying.

The nominal material Q limit 6e4 is a scale, not an exact loss decomposition.
We will compare physical and zero-absorption peak widths and heights, retaining
the physical-loss f=1 score as the only floor. Frozen-PML eigenmodes require
care: the generalized mass matrix is complex, whereas common ARPACK generalized
interfaces assume a suitable definite mass matrix. Direct physical frequency
scans avoid treating an unvalidated eigenvalue as a Q measurement.

## Prospective experiments, ranked

| Rank / idea | Expected gain | Cost budget | Confidence and falsifier |
|---|---|---|---|
| 1. Fresh incumbent and exact 1/2-opt continuation | Clear 74 if the inherited run is unfinished; control for all new methods | One full inverse (~0.66 GB), 100–1,000 moves, initially 10–20 min | High confidence in exact scoring, moderate in gain. Falsifier: fresh score disagrees or complete single/pair scans find no gain. |
| 2. Restricted exact 3-opt / ejection chains | Escape a genuine pair optimum by compensating detuning across ≥3 pixels | Reuse G; top pairs with all third pixels and selected harmful single anchors with pair search; a few minutes per neighborhood | Moderate-low. Falsifier: no improving tested triple after complete 2-opt. Restricted failure is not full 3-opt optimality. |
| 3. Release/re-fix | Higher Q/overlap while continuous degrees of freedom retune; hope for ≥1% binary gain | Initially 3 neighborhoods, 256–1,024 variables, ≤300 initial iterations and staged repair; ~2–8 min each | Moderate. Compare high-sensitivity, interface, and spatial/random neighborhoods. Falsifier: grey rises but fresh final binary plus exact ascent does not beat parent. |
| 4. Better conditioning / Q guidance | Remove premature grey stops and encourage confinement | Reduced-variable SLSQP versus L-BFGS-B and/or lower-loss objective, after baseline diagnostics; ≤10 min | Moderate for conditioning, low for binary gain. Falsifier: no retained binary gain or source-overlap loss offsets Q increase. Pure eigen-Q optimization deferred until a reliable mode/gradient is validated. |
| 5. Symmetry | Cheap test of whether near symmetry is useful | Reflect, copy either half, AND/OR at mismatched mirror pairs; fresh solves and local peak checks; <1 min | Low: row-40 source breaks reflection about 39.5, and large Hamming changes detune. Falsifier: all symmetrizations lower fixed-frequency and nearby peak response. |
| 6. Different basins / crossover | Combine complementary confinement regions | Read already-landed pod masks only; cheap candidate scores, selective repair | Low-moderate. Falsifier: no competitive new seeds, or repaired crossover loses to both parents. No pod launch or paid compute. |

Initial independent continuous neighborhoods can run alongside one exact engine.
At most four scientific processes, ordinary workers single-threaded, optional
one exact process up to four threads, `nice -n 10`, total memory <6 GB. Every
accepted binary incumbent is appended to `designs.jsonl`. All code and output
are confined to this directory and `runs/*-desktop-lowdesign-codex3-*`.

## Results log

- Read the task brief, lowdesign README, prior Track D report and implementation,
  and Claude's exact, flip and tuning implementations. No additional AGENTS.md
  was found in the repository hierarchy searched.
- The named alternative-basin pod directory has not yet supplied local masks;
  discovery will be repeated before concluding.

### First measurements and cautions (runs stamped 161556Z)

The local inherited mask freshly scores 73.9208759486 in the physical solver.
Its scanned peak is 73.9210697 at f ≈ 1.000000119, so its immediate deficiency is
not detuning. The physical low-side half-height Q estimate is ≈8,185, somewhat
below the brief's 8,413; these are distinct diagnostics, not identical numbers.
Reflection changes 1,652 pixels and gives 68.6923291 with essentially the same
peak frequency and width. This is consistent with changed source coupling.

Copying one half to enforce exact reflection symmetry initially gives η≈1.106.
A peak search whose maximum is at the search-window boundary has not isolated
a resonance; its automatic `exact.peak` Q output must not be interpreted as a
physical linewidth. Symmetry conclusions will be limited to scores and the
searched frequency window.

The first interface release reached grey η>74; this is provisional grey output,
not a binary improvement. Early L-BFGS relative-change stops with projected
log-gradient norms ~0.05–0.16 already recur in these small neighborhoods. This
motivates the prospectively listed reduced SLSQP comparison rather than simply
calling those returns converged.

### Adaptive conditioning experiment, specified before running

The interface release/re-fix result is binary 72.96415054 (4 changed pixels),
below its 73.92087595 parent despite intermediate grey 74.92347210. A reduced
SLSQP run on 256 interface pixels is now testing the direct log-η objective.
The initial exact run failed in a logging adapter (`seconds` appeared twice)
after building G and before any moves. The adapter was fixed; the failure is
retained in its run directory, and the scientific run restarted with four
threads. A missing `start` metadata field in initial rows was also noticed
before invoking the independent scorer; it will be added without altering any
mask or objective, and new runs write it directly.

A second SLSQP formulation will test whether explicitly separating detuning
improves conditioning. Define z=1/x_s, γ=−Im z>0 and t=Re z/γ. Then exactly,
η=1/[Im(x0_s) γ (1+t²)]. Holding t at its binary parent's value and minimizing
log γ therefore maximizes the physical η on a constant source-response-phase
manifold. Derivatives follow z_j=−ω²χλ_jx_j/x_s². Unlike eigen-Q optimization,
this objective retains source coupling and uses the actual frequency-dependent
PML solve. It is a restricted search, not a global reparameterization: the best
shape might require changing t, so ordinary η optimization remains the control.
Expected gain: faster motion along the nearly resonant shape directions, ≥1%
grey and potentially binary improvement. Budget: initially 256 interface
variables, 200 iterations plus refixing; 2–5 min. Confidence: moderate in the
algebra, low-moderate in optimization benefit. Falsifier: finite-difference
failure, persistent constraint violation, or no retained binary gain over the
same-neighborhood direct SLSQP control. Record feasibility as well as optimizer
status. During refixing retain the original parent's target t rather than
locking in each newly introduced detuning.

### First binary crossing of 74

The 256-interface-variable direct SLSQP cycle completed at binary η =
74.1368025159 by a fresh physical solve, changing 80 pixels. Its best intermediate
grey η was 75.73270272. It used 748 material factorizations and 143.3 s; the
independent mandated scorer is being run before this is treated as a floor.
The last eight variables were exhaustively completed (256 configurations) using
an exact restricted Woodbury inverse; this is conditional enumeration, not a
global certificate. Every improving completion assignment was saved.

The 512 strongest-field-variable L-BFGS cycle finished at 57.22839890 binary,
despite grey 74.25677581. The 512-interface L-BFGS cycle finished at 72.96415054.
Their independently scored rows agree with the physical oracle; exact binary
ascent is still needed to distinguish bad shapes from retuning losses. These
are raw release/re-fix failures, not yet failures of the full combined pipeline.

The zero-loss inherited peak is 84.70602897 with Q≈9,416.6, versus physical
73.92107773 and Q≈8,187.8. Doubling loss gives peak 65.59945548 and Q≈7,239.0.
Using reciprocal widths as a single-mode approximation gives an absorption
fraction ≈13% and effective absorption Q≈6.27e4. Thus the current geometry is
mostly radiation-limited; removing material absorption alone cannot close the
205.116 ceiling gap. This is a diagnostic of this mask, not a bound on improved
geometries. Physical and lossless peak/Q ratios are similar, consistent with
little source-overlap change under this loss perturbation.

The mandated independent scorer confirms **74.13680251589801** for the direct
SLSQP binary. The same 256-pixel neighborhood with the phase constraint returns
74.2371630493 binary (76 changed pixels), in 139.9 s and 1,020 solves. This is a
small empirical advantage, not a proof that phase constraints outperform direct
SLSQP; costs differ. Both formulations use the same released variables and
random seed. The objective/constraint directional derivative checks passed.

Next, apply full exact ascent to the phase result. In addition to triples at a
pair optimum, test top-64-pair-plus-any-third triples at pair steps, accepting a
triple only if its improvement exceeds twice the best pair's improvement. This
is an explicit acceleration test before pair convergence; it must not be
reported as escape from an established pair optimum. Expected gain: fewer small
compensating pair steps. Cost: ~4e5 third completions per such scan, using the
existing G. Confidence moderate in exact scores, low in improved final basin;
falsifier is no selected triple or no extra binary gain. Permit this engine to
accept better completed release proposals, always freshly checking the physical
score and recording provenance. The original control ascent remains separate.
A second phase release uses 512 interface variables from the 74.237 parent,
300 initial iterations and 90 per repair stage, testing neighborhood scale and
repeatability (expected ≥0.5% retained binary gain; falsified for this run if
it finishes below its parent even after exact polish).

### Continuation and lower-loss control

The phase winner's full exact ascent passes η≈75.77 with only single flips in
its first 40 moves: the 74.237 binary was not even 1-opt. This demonstrates why
raw completion loss must not be conflated with a poor cavity shape. The control
ascent of the inherited mask moves much more slowly (≈73.96 after 260 moves).
The 768-random-variable L-BFGS release finishes at 70.97551061 binary, below
its parent; it is another raw-repair negative result.

The second phase cycle reaches grey 78.57799856 after 300 iterations on 512
interface variables. It hits the iteration cap, with constraint residual
−8.7e−6 in units of the parent's inverse-response linewidth. The reported
ordinary projected η gradient is NOT a stationarity measure for the constrained
problem; no constrained optimum is claimed.

For a controlled lower-loss guide test, reuse exactly that 512-variable set,
parent, seed, and 300-iteration release cap, but optimize χ=5 initially, then
retune for 100 physical-loss iterations and perform all refixing at Imχ=1e−4.
Expected gain: reduce radiative leakage somewhat more strongly while preserving
coupling; the 13% absorption fraction suggests modest, not dramatic, changes.
Budget 3–6 minutes, confidence low-moderate. Falsifier: physical binary outcome
plus exact polish fails to improve the physical-loss control. Zero-loss values
are diagnostics only, never reported as a binary floor.

The ongoing full ascent still accepts very small single/pair improvements, so
waiting for numerical 2-opt convergence is not yet an efficient test of
coordinated structural changes. A separate anchored-triple probe will compare
triples with a fresh exhaustive pair scan on the same mask. Anchors comprise
eight strongest-field pixels, eight sensitivity ranks spanning 32–4096, and
eight seeded random pixels. For each anchor, score all remaining pairs after
its hypothetical rank-one update without accepting the harmful anchor alone.
Two rounds maximum; accept only a triple exceeding both current η and the
best pair, and verify it by a fresh solve. Expected gain ≥0.1%, cost 2–4 minutes,
moderate-low confidence; falsifier: no triple beats the best available pair.
This tests a restricted 3-opt neighborhood; neither success nor failure will be
called escape from a proved full pair optimum. The conditional exact algebra
is checked against the direct 3×3 Woodbury formula at every selected maximum.

The 512-variable physical-loss cycle completes at binary **68.78865370**, well
below its grey 78.60794 best. This is a substantial rounding loss, so the next
priority is its full exact ascent (300 s / 300 moves), before allocating the
free slot to the anchored-triple probe. A few weak-field flips may recover the
peak. This ordering follows the demonstrated 74.237→75.9 recovery from the
smaller cycle. The anchored probe remains queued, not silently counted as run.

Full exact singles recover the larger cycle from binary 68.78865 to 77.32120
within 20 moves. The large raw rounding loss was therefore substantially a
repairable tuning problem; calling this neighborhood a failure before exact
ascent would have been wrong. The smaller branch has passed 76 using two
accepted triples. These remain tracked/fresh solver results until their final
independent scorer passes.

Given repeatable gains from two cycles, reserve at most two more sequential
release/polish cycles from the strongest available binary checkpoint: first
512 interface pixels with a new seed, then a 512-pixel spatial patch around the
largest feasible first-order increase. Each gets 300 initial phase-SLSQP
iterations, 90 per refixing stage, and ≤180 s / 200 exact moves. Keep the parent
unless the polished binary improves it. Expected retained gain 0.5–3% per
successful cycle; ~5–7 min each; moderate confidence for interface, low for
patch. Falsifier: no gain after the full pipeline. The finite two-cycle budget
prevents equating endless continuation with convergence; all limits will be
reported. Anchor probing and final independent characterization remain required.

The physical 512 cycle's exact polish reaches 78.89210 after 160 singles,
exceeding even the cycle's best grey value. A new interface cycle starts from a
saved checkpoint near 78.87; its immutable seed and provenance are in this
track directory. The lower-loss guide's raw final binary is **75.60046265**,
which is better tuned than the physical control's raw 68.78865. A same-budget
exact polish is therefore necessary before deciding whether lower loss actually
improved the geometry. Its physical grey best (78.59544) is slightly below the
physical control (78.60794); its lossless grey 92.15100 is not a physical score.

The physical 512 cycle's exact polish finishes at **79.4257618345** after its
300-move cap (296 singles, one pair, three triples), taking about 194 s including
the final inverse refresh. It is not
proved locally optimal. A same-300-move / 300-second exact polish now follows
the lower-loss guide. The useful triple gains are genuine finite moves, but
were accepted before exhaustion of all improving pairs; they do not establish
that 3-opt was necessary to reach the eventual basin.

The local SciPy 1.18.1 `eigs` docstring explicitly requires a complex Hermitian
M for complex A, and positive semidefinite M in shift-invert. The supplied
`exact.modes` passes a complex diagonal permittivity mass matrix with nonzero
imaginary entries. This is why eigen-Q numbers/gradients were not used as
validated evidence here. A standard-operator non-Hermitian shift-invert solver
and left/right eigenvector checks could fix that in future; direct frequency
response and loss partition are sufficient for the present diagnostics.

### Final diagnostic protocol, specified before running

For the final winner and inherited parent, resolve η(f) at 81 frequencies in
1±0.0003 for Imχ ∈ {0,1e−4,2e−4}, and fit a Lorentzian plus a dispersive term
and constant background. Report fitted linewidth Q only with fit residuals;
retain the direct peak/one-sided-width diagnostic separately. Expected finding:
Q gain and/or coupling gain, still predominantly radiative loss. Cost ≈1 minute
per mask; high confidence in fresh response values, moderate in a one-mode
interpretation. Falsifier for that interpretation: >1% relative spectral fit
error or an unresolved/multiple peak.

Also compute the algebraically exact discrete loss balance from Ax=e_s:
Im x_s = ω² Imχ Σ_design ρ|x|² − Im(x† M x).
The first term is material absorption and the second the vacuum/PML remainder
(radiation in this discretization). This checks the loss inference without
relying only on approximate linewidth subtraction. Report balance residual and
fractions; negative components or a failed balance would invalidate this
interpretation. This is not a continuum radiation calculation or a grid/PML
convergence study.

The original-mask control reaches numerical 1/2-opt at **73.9823750299**, after
673 moves (relative acceptance tolerance 1e−9). The maximum single is only
1.69e−8 higher and the best pair is lower by 8.87e−7; this is floating-point,
tolerance-qualified local evidence, not an exact certificate. Its anchored
triples are now being scanned. This establishes a meaningful small-neighborhood
baseline that the release/re-fix pipeline substantially exceeds.

The next interface cycle reaches grey 80.98135244 but completes at binary
5.94796792. Crucially, **20 exact singles recover 80.63150384**. A low raw binary
score is therefore not reliable evidence against the repaired geometry in this
high-Q problem. Final tuning degrees of freedom outside the released subset
matter. The strongest-field-only release was not fully polished, so its raw
57.23 cannot support a claim that this entire pipeline fails on that subset.

The inherited-mask control finishes at **73.98237502993**, with 589 single and
84 pair moves. Top-64-pair completions and all 20 anchor-conditioned full pair
scans find no accepted triple. The explicit `stop` string combines two possible
conditions, but the trace confirms this run exhausted all planned anchors well
before the 1,200 s cap (821.7 s total). This is a genuine negative result for
that restricted higher-order search at a numerical pair optimum. It says
nothing about the billions of untested triples or larger neighborhoods.

The separate two-round anchored probe now uses a saved checkpoint of the new
interface-cycle branch near 80.83, where it compares triples against the full
best pair without presuming pair optimality. This is distinct from the control
above. Its seed provenance is saved beside the immutable seed mask.

The same-budget lower-loss-guide polish finishes at **78.8832831275** after
300 moves (295 singles, three pairs, two triples; 195.6 s), below the physical
control's **79.4257618345** after 300 moves. Thus lower loss improved the raw
completion's tuning but did not improve this polished binary outcome. It also
used more continuous solves (1,377 versus 1,170). This falsifies the practical
advantage for this matched neighborhood/budget, not all Q-targeted methods.

Independent mandated rescoring of completed runs is now underway. Earlier
ongoing values in this chronological log are tracked/fresh-oracle measurements;
the final result table will contain only independently scored binary values.

The additional interface cycle finishes at **81.05783916972** after 200 exact
moves (198 singles, one pair, one triple). The driver then failed serializing a
NumPy boolean in its summary, after all scientific artifacts had been safely
written. The scalar conversion was fixed, the summary reconstructed directly
from those artifacts, and **only the pending spatial-patch cycle** was resumed
from the completed 81.05784 mask. No expensive experiment was repeated, and the
failure/resolution are retained in `driver_failure.json`.

The separate triple probe improves its 80.83413676 seed to 80.92848526 and then
81.01739256. In both rounds the accepted triple was already found by the cheap
top-64-pair-plus-any-third scan. **All 48 additional anchor-conditioned full
pair scans failed to beat that candidate.** The stronger-anchor extension was
therefore extra cost without benefit in this test (182.2 s total probe). Its
largest checked algebra disagreement with direct 3×3 Woodbury was ≈3.7e−11.
The plain pair alternatives were 80.86243301 and 80.98213385, respectively;
three-pixel completion does beat the immediate best pair, but not necessarily
the result of a longer pair-only trajectory.

Caveat on the lower-loss comparison: its constant-phase target is defined from
the lossless parent's response (t≈0.001918), whereas the physical control uses
t≈0.006382; it also has 100 extra physical retuning iterations. Thus this is a
comparison of two complete practical protocols on the same neighborhood and
same 300-move final polish budget, not an isolated causal estimate of loss alone.
Neither the small 256-variable direct/phase comparison nor this guide comparison
establishes a general optimizer ranking.

The resolved physical-loss parent spectrum fits an isolated dispersive
Lorentzian with **Q = 8413.3576**, matching the brief's ~8,413. Relative RMS
fit residual is 1.52e−5; maximum absolute η error is 9.17e−4. The earlier
one-sided half-height estimate ~8,188 is biased by the nonzero background and
asymmetry; it was not a contradictory eigen-Q measurement. Direct discrete
energy balance gives **12.7083% absorption and 87.2917% radiation**, with relative
balance error −9.2e−14. This independently supports radiation-dominated loss.

The final patch release recovers from large infeasible intermediate steps to
physical grey **81.94728599** at the 300-iteration cap, with normalized phase
constraint residual −0.00103. It is a feasible box density but not an accurately
converged phase-constrained solution; physical η is nevertheless a fresh solve.
Refixing and exact polish are still needed before any binary conclusion.

The main proposal-accepting exact run stops at its 1,000 s limit with fresh
binary **81.2195381888**, after 1,161 accepted flip moves plus two better release
proposals. The final steps still improve it slightly, so this is not local
optimality. Independent scoring confirms the completed 79.42576183445 branch.

While the final patch and scoring finish, allocate one last bounded exact
continuation from 81.21954: ≤400 s / 500 moves, accept any better completed
patch proposal, and explicitly scan all singles, all pairs, and top-pair third
completions at the end. Expected gain small (<1%) unless the patch changes the
basin; cost ~7 min; confidence high in finite exact improvement, low in reaching
stationarity. Falsifier: no meaningful gain. This final budget and the remaining
neighborhood gains will make the stopping limitation explicit. No additional
continuous neighborhoods are planned.

The final spatial patch reaches a best saved physical grey 81.99821647 but raw
binary **4.89938827** (54 changed pixels), then proceeds to exact polishing.
It costs **487.0 s and 2,774 material solves**, versus 225.0 s / 1,467 for the
preceding interface release. The 400 s field in the driver's release config was
a cost prediction, not an enforced wall limit; only its stated iteration caps
were enforced. The prediction was exceeded and is reported as such. Many stages
hit iteration caps and needed long line searches. Its final normalized phase
residual is −7.0e−8, but no KKT stationarity check was established. The ordinary
projected η gradient remains inappropriate for judging the constrained optimum.

No alternative-basin masks had landed locally when discovery was repeated at
16:41 UTC. Crossover and different-seed pod work were therefore not run. No pod
was launched or queried; the work only inspected the local paths allowed by the
brief. Full eigen-Q gradient optimization, MMA, unrestricted all-pixel SLSQP,
and systematic near-symmetry constraints remain untested, not negative results.

The patch's bounded exact polish finishes at **81.88384974925** (147 singles,
three pairs, no triples; about 181.7 s, including refresh). It therefore improves
its 81.05784 parent and the 81.21954 main branch, despite raw completion at 4.90.
The continuous stage was slow and rounding fragile, but this full spatial-patch
pipeline is a positive result, not a negative one. Both planned extra cycles
are complete and accepted. The final continuation can now ingest this mask.

The last exact continuation stops at fresh **81.88430273655**. Its ending scan
still finds an improving single (81.88430701), pair (81.88770911), and restricted
triple (81.89113264). The run therefore is **not even 1-opt** at the final point;
its loop was budget limited, and total time including its closing scan is
425.1 s. Rather than leave a known better mask unevaluated, freshly test the
closing pair and triple from that fixed parent and retain each improvement.
The triple indices are [6349,4688,3140]. This is a final validation of already
computed candidates, not an additional optimization cycle. No new neighborhood
scan is planned after the winning closing move; global or local optimality will
not be claimed.

The closing pair freshly scores 81.88770910871 and the closing triple
**81.89113263766265**. Their differences from the inverse-update predictions are
4.1e−10 and 4.3e−10. The mandated independent scorer confirms the triple at
**81.89113263766265**, below the ceiling. This is the final selected mask.

Its physical spectrum fit gives **Q=10152.5241**, versus the parent's 8413.3576.
Relative RMS residual is 2.78e−5; its direct peak is 81.89115117 at
f=1.00000002377, so tuning is essentially exact. The discrete loss partition is
**15.4218% absorption / 84.5782% radiation**, with balance residual 1.5e−13.
The resonant amplitude/Q coupling proxy decreases compared with the parent:
the improvement comes from increased confinement despite some lost coupling,
not from an across-the-board improvement of both factors.
