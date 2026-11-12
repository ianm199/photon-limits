"""Assemble the final summary while retaining the prospective lab record."""
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3];D=ROOT/'research/lowdesign/codex3'
s=json.loads((D/'summary.json').read_text());assert s['binary_rows']==s['scored_rows']==3098
eta=s['best']['best_eta'];assert abs(eta-81.89113263766265)<1e-10
validation='20261111T164820Z-desktop-lowdesign-codex3-validation'
finalspec='20261111T164838Z-desktop-lowdesign-codex3-winner-spectrum'
parent='20261111T163511Z-desktop-lowdesign-codex3-parent-spectrum'
text=f'''# Track E: binary η = {eta:.11f} at 2λ

Completed 2026-11-11. **Best binary η at f=1 is {eta:.11f}**, independently
scored with the required `builder/ldos_score.py --no-dense --ceiling
205.11629420071129`. This is **39.9242% of the ceiling**, **10.7821% above** the
inherited 73.92087595 mask. The ceiling/binary ratio remains **2.50474**.
The model is the specified 80×80 offset-source problem, χ=5+10⁻⁴i, λ/40 grid.

- [Final binary masks](../../../runs/{validation}/designs.jsonl): **third row**, method `closing exact triple`.
- [Independent scores](../../../runs/{validation}/designs.scores.jsonl), [plain winning mask](../../../runs/{validation}/mask-final.txt), and [closing-move checks](../../../runs/{validation}/closing_checks.json).
- [Winner spectrum and loss balance](../../../runs/{finalspec}/diagnostics.json), [parent comparison](../../../runs/{parent}/diagnostics.json).
- [Complete audit and results](summary.json), [audit log](audit.log). Winning mask SHA-256: `{s['best']['mask_sha256']}`.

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

**All {s['binary_rows']:,} saved binary rows were independently rescored** with the
required no-dense scorer and ceiling; all masks have exactly 6,400 binary entries.
Maximum optimizer/scorer discrepancy is **{s['max_score_discrepancy']:.3g}**. All
saved experiment snapshots match their config hashes. The initial logger failure,
a later summary-only NumPy boolean serialization failure, and the early missing
`start` metadata repair are retained and explained in the chronological record;
no mask or objective was changed by those metadata fixes.

There were **{s['completed_workers']} completed worker runs**, totaling
**{s['worker_seconds']:.1f} worker-seconds ({s['worker_seconds']/60:.1f} worker-minutes)**,
including diagnostics and final validation but excluding independent rescoring
and the failed initial inverse build. Continuous routines used **{s['continuous_evals']:,}
material solves**. At most four scientific processes ran concurrently, all at
`nice -n 10`; ordinary workers were single-threaded, with only the original
control exact engine allowed four threads. Maximum completed-worker RSS was
**{s['max_worker_rss_mb']:.1f} MiB**; memory stayed below 6 GB. No pods, spending,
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
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
  PYTHONDONTWRITEBYTECODE=1 nice -n 10 \\
  /nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3 \\
  builder/ldos_score.py runs/{validation}/designs.jsonl \\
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

'''
old=(D/'REPORT.md').read_text();diary=old[old.index('## Physics and optimization reasoning before experiments'):]
(D/'REPORT.md').write_text(text+diary)
print('Wrote final report:',len((text+diary).splitlines()),'lines')
