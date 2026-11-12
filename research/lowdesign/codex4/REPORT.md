# Track F: best binary η = 114.654703437479 at 2λ

**Best independently scored binary η at f=1 is 114.654703437479**, or
**55.8974%** of the certified ceiling 205.11629420071129. This is
**12.7326% above** the inherited 101.70504680785534 design.
The remaining ceiling/binary ratio is **1.78899**. All reported floors use
the 80×80 offset-source grid, χ=5+10⁻⁴i and binary pixels at the physical frequency.

- Winning run: [20261111T185758Z-desktop-lowdesign-codex4-closing-cross-ascent](../../../runs/20261111T185758Z-desktop-lowdesign-codex4-closing-cross-ascent/designs.jsonl).
- [Final selected masks](../../../runs/20261111T190035Z-desktop-lowdesign-codex4-final-validation/designs.jsonl) and [independent scores](../../../runs/20261111T190035Z-desktop-lowdesign-codex4-final-validation/designs.scores.jsonl).
- [Plain winning mask](../../../runs/20261111T190035Z-desktop-lowdesign-codex4-final-validation/mask-best.txt). SHA-256: `b22cb930bfdfc1090412a39bd44becfd4dfe8e30c10e0c112a9127f9440b73c7`.
- [Audit and complete run summary](summary.json); [prospective decisions and chronological notes](LAB_NOTES.md).

The winning final step crossed the 113.163914 and 110.412494 binaries: release exactly their 716 disagreement pixels at the midpoint, phase-constrained SLSQP, staged re-fixing, then exact binary ascent. Both parents descend from interface and phase-guided release cycles.

The strongest progress came from alternating interface release/re-fix with
**phase-tangent-guided pixel selection**, followed each time by exact full-grid
single/pair/restricted-triple ascent. The selected winner is identified above;
its immutable input masks and configs preserve its exact checkpoint ancestry.

The main negatives are that the 2λ gap remains large, the contiguous patch
provided only a small gain, and repeated phase-guided steps showed diminishing
returns and could become phase-infeasible during late fixing. The initial crossover improved
both original parents but was overtaken by targeted release cycles. None of these
finite-budget searches establishes a global binary optimum or relaxation looseness.

## What changed in the optimization

For z=1/x_s, γ=−Im z and t=Re z/γ, minimizing log γ at fixed t maximizes
η=1/[Im(x0_s)γ(1+t²)]. This preserves source coupling in the objective; it is
not pure eigen-Q optimization. Derivatives use the transpose adjoint, as in Track E.

The new selector removes the first-order detuning direction while respecting
inward motion at binary bounds. With a=∂logγ, c=∂phase and s=1−2ρ, it solves
u=max(0,−a*s−λ*c*s), choosing λ by scalar bisection so (c*s)·u=0, then releases
the largest 512–1024 components. This is a local selection heuristic: the selected
subset is subsequently optimized with the actual nonlinear phase constraint.
Random interface releases can admit coordinated changes omitted by this first-order
ranking. The successful later lineage alternates both types of neighborhood.

All releases fix endpoint-like variables in stages, enumerate the last eight
binary variables, then run the exact Woodbury engine over the full grid. Crossover
releases exactly the disagreement set at density 0.5 and targets the better
binary parent's phase, not the detuned midpoint's phase. An additional diagnostic
enumerates a still-feasible 15-variable stage before later fixing loses feasibility.

## Independently scored completed experiments

The exact-control continuation of the inherited winner reached
**101.746911567481**, only 0.0412% higher, in 146.5 s. Shape release is responsible
for the substantial gains. Grey values below are physical-loss continuous densities,
not binary floors. Cost is the branch's release plus ascent worker time, excluding
its ancestors, scoring, and diagnostic scans.

| Experiment | Max saved grey η | Raw completed binary η | Binary η after exact repair | Seconds |
|---|---:|---:|---:|---:|
| Interface 512, best parent | 103.17862 | 95.52060 | 103.223558950 | 389 |
| Interface 512, second parent | 99.50277 | 82.68819 | 99.616300722 † | 617 |
| Interface 512, third parent | 96.16822 | 3.17845 | 96.033249082 † | 665 |
| Crossover, inherited top two | 102.79592 | 4.76172 | 102.548847320 | 542 |
| Second interface 768 | 106.02148 | 11.41453 | 106.260527390 | 629 |
| Contiguous patch 512 | 103.36357 | 87.94117 | 103.516631564 | 850 |
| Phase-guided 512 | 108.73271 | 94.29573 | 109.003199986 | 628 |
| Phase-guided 1024 | 110.70153 | 73.46216 | 110.412493675 | 949 |
| Phase-guided after two interfaces | 111.90635 | 91.84624 | 112.054122464 | 556 |
| Repeat phase-guided 512 | 110.38946 | 35.35966 | 110.219061269 | 792 |
| Earlier exact 15-bit completion | — | 47.58591 | 110.228333422 † | 241 |
| Alternate interface 768 | 113.50406 | 11.89450 | 113.163914225 † | 579 |
| Final phase-guided 768 | 113.75543 | 111.31676 | 113.870558772 | 384 |
| Closing crossover, improved branches | 114.89828 | 4.05551 | 114.654703437 | 352 |

† Ascent stopped at its declared time or move budget. Other listed ascents exhausted
complete singles/pairs and the specific restricted triple/anchor probes; this is
not full 3-opt or global optimality. Experiments are adaptive and use unequal costs,
so the table is not a controlled optimizer benchmark.

The closing crossover's shortened continuous refinement became phase-infeasible
and stalled. It was interrupted, its saved free set was reconstructed, remaining
endpoint-like pixels were fixed without further continuous work, and the final
eight variables were enumerated before the already planned exact ascent. The
resulting raw binary η was 4.05551; the table gives its repaired verdict. This
continuation is documented in [finish_cross.py](finish_cross.py) and the lab notes.

The first three starts remain separated after comparable release protocols:
103.22356, 99.61630 and 96.03325, although the latter two repairs were time-limited.
That is evidence of persistent search-path dependence, not a proof of distinct
fully optimized basins. The common 103.22356 parent yielded 106.26053 through a
broader random interface, 109.00320 through phase-guided 512, and 110.41249 through
phase-guided 1024. The larger selector improved the result at higher cost.

Raw rounding is a poor verdict. Examples include **3.178 → 96.033**,
**4.762 → 102.549**, and **11.415 → 106.261** after exact repair. The ordinary
repeated guided run lost phase feasibility at 11 free pixels (normalized residual
1.4568), despite a feasible 15-variable stage. Its low raw score is not evidence
against the geometry until the global binary repair has run. The early-15 branch
uses a shorter ascent budget, limiting interpretation of its final comparison.

## What the 2λ gap means physically

The following diagnostics use the inherited winner and a completed improved
**112.054122464102** mask. They are explicitly representative masks, not a claim
that a later selected winner has identical spectra. Physical and zero-loss spectra
use 81 frequencies each plus peak refinement and dispersive Lorentzian fits.

| Diagnostic | Inherited 2λ mask | Improved 2λ mask |
|---|---:|---:|
| Physical η at f=1 | 101.70504681 | 112.05412246 |
| Physical peak η | 101.70504924 | 112.05453239 |
| Peak frequency | 0.99999999467 | 0.99999994220 |
| Fitted physical Q | 14581.39 | 16611.52 |
| Fitted zero-absorption Q | 18862.52 | 22429.39 |
| Zero-absorption peak η, diagnostic only | 131.21303 | 150.97166 |
| Absorption fraction | 22.4284% | 25.7222% |
| Radiation fraction | 77.5716% | 74.2778% |

Physical Q increases **13.92%**, while the fitted resonant amplitude/Q
coupling proxy changes **-2.95%**. Improved confinement explains the
response gain despite slightly weaker coupling. Fit relative RMS errors are
2.8×10⁻⁶–1.3×10⁻⁵, and all reported discrete loss balances close within 6×10⁻¹³.
“Radiation” is the vacuum/PML remainder in the fixed discretization.

The supplied **3λ winner independently scores 606.777848667** against
687.16316 and has **74.7202% absorption /
25.2798% radiation**. Only direct solves were used
for its loss balance; no exact engine was run at 3λ. Its much smaller relative
ceiling gap coincides with substantially better confinement: it is primarily
absorption-limited, whereas the measured 2λ masks are primarily radiation-limited.

Neither tiny frequency retuning nor absorption removal from these fixed 2λ
geometries reaches 205.116. Under a single-mode, unchanged-coupling extrapolation
for the 112.054 mask, fitted loss rates imply absorption Q≈64042; reaching the
ceiling would require loaded Q≈30524 and radiative Q≈58321, about
2.60× its present radiative Q. This is a heuristic,
not an attainability claim or a bound on alternative geometries.

**The evidence identifies confinement as a practical bottleneck and search as
still incomplete. It does not determine how much of the remaining gap is caused
by the relaxation.** Meaningful binary gains from new neighborhoods, multiple
endpoints, and severe but repairable rounding losses all argue against declaring
the ~half-ceiling value intrinsic. Conversely, these local gains do not establish
that the ceiling is attainable at 2λ. A tighter bound or much broader search is
needed to separate those possibilities. The earlier full-grey pipeline's 70.70
value rose above 99 during fixing, so finite-iteration grey values cannot serve
as continuous-optimum estimates either.

## Validation, budget, and limitations

The 45-minute window began **18:17:44 UTC** and ends **19:02:44 UTC**; no new
experiments were started after **18:57:44 UTC**. This report was rendered at
19:01:09 UTC (43.42 minutes elapsed).
No experiment workers remain running at final handoff.

The required independent scorer checked **33 selected final
and checkpoint rows** at the 2λ ceiling. Maximum discrepancy from the saved
optimizer values is **1.38e-11**. The audit validates all
**7088 stored rows** (including validation copies) as binary
with correct dimensions and verifies snapshot/config hashes. It does not claim
that every intermediate accepted move was independently rescored.

Maximum embedded Woodbury/fresh-solve discrepancy is 1.67e-10;
maximum recorded inverse-refresh drift is 1.1e-10. Directional
objective/constraint checks pass at relative error ≤1.16e-05.
Many continuous stages hit iteration limits; no continuous KKT certificate is claimed.

Completed workers used 8437.8 worker-seconds and
27511 recorded release/repair solves, excluding the interrupted
closing release's unavailable solve count, independent scoring, and the short
failed metadata-only completion attempt. At most four scientific processes
ran concurrently, single-threaded except the initial exact control (four threads),
all at nice 10. Maximum worker RSS was 1143.8 MiB; even four
such peaks total 4.47 GiB, below 6 GB. No pods,
spending, commits, or edits outside this track and its run directories were used.
No grid/PML convergence or fabrication claim is made.

Re-score the selected masks from the repository root:

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 nice -n 10 \
  /nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3 \
  builder/ldos_score.py runs/20261111T190035Z-desktop-lowdesign-codex4-final-validation/designs.jsonl \
  --no-dense --ceiling 205.11629420071129
```

[driver.py](driver.py) runs release/ascent cycles; [experiment.py](experiment.py)
contains the Track E adaptation and phase-tangent selector; [early_complete.py](early_complete.py)
implements the larger binary completion; [spectrum.py](spectrum.py) and
[loss_diagnostic.py](loss_diagnostic.py) implement diagnostics. The imported
Claude engine and builder remained read-only. Exact parameters, input masks,
source snapshots, accepted designs and traces are retained per run.
