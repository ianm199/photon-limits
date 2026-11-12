"""Render the final report from independently validated endpoints and lab notes."""
import json
from pathlib import Path
from datetime import datetime,timezone
root=Path(__file__).resolve().parents[3];track=root/'research/lowdesign/codex4'
s=json.loads((track/'summary.json').read_text());runs={r['path']:r for r in s['runs']};winner=s['winner'];v=winner['score']['score'];ceiling=205.11629420071129;baseline=101.70504680785534
val=(root/Path(s['validation'])).resolve();rel=lambda p:str(Path(p).resolve().relative_to(root))
labels=[('best-cycle1','Interface 512, best parent'),('second-cycle1','Interface 512, second parent'),('third-cycle1','Interface 512, third parent'),('cross-best-second','Crossover, inherited top two'),('best-interface2','Second interface 768'),('best-patch2','Contiguous patch 512'),('best-phase-direction','Phase-guided 512'),('best-phase1024','Phase-guided 1024'),('interface2-phase','Phase-guided after two interfaces'),('phase-repeat','Repeat phase-guided 512'),('early15','Earlier exact 15-bit completion'),('alternate-interface','Alternate interface 768'),('final-phase','Final phase-guided 768')]
labels.append(('closing-cross','Closing crossover, improved branches'))
rows=[]
for name,label in labels:
 p=track/f'{name}-state.json'
 if not p.exists():continue
 state=json.loads(p.read_text())
 if state['phase']!='ascent':continue
 r0,r1=[runs[z] for z in state['paths']]
 score=r1['score']['score'];raw=r0['result']['eta_final'];grey=r0.get('grey_max');cost=r0['result']['seconds']+r1['result']['seconds']
 stop=r1['result']['stop'];limited=stop in ('time limit','move limit','requested checkpoint stop') or r1['result']['seconds']>=r1['config']['args']['seconds']
 rows.append(f"| {label} | {grey:.5f} | {raw:.5f} | {score:.9f}{' †' if limited else ''} | {cost:.0f} |" if grey is not None else f"| {label} | — | {raw:.5f} | {score:.9f}{' †' if limited else ''} | {cost:.0f} |")
par=json.loads((root/'runs/20261111T183135Z-desktop-lowdesign-codex4-parent-spectrum/diagnostics.json').read_text());imp=json.loads((root/'runs/20261111T184800Z-desktop-lowdesign-codex4-improved-spectrum/diagnostics.json').read_text());loss=json.loads((root/'runs/20261111T182130Z-desktop-lowdesign-codex4-loss-partitions/diagnostics.json').read_text())
q0,q1=par[0]['fit']['Q'],imp[0]['fit']['Q'];c0=par[0]['fit']['amplitude']/q0;c1=imp[0]['fit']['amplitude']/q1
qabs=1/(1/q1-1/imp[1]['fit']['Q']);qneed=q1*(ceiling-imp[0]['fit']['background'])/imp[0]['fit']['amplitude'];qrneed=1/(1/qneed-1/qabs)
winrun=winner['design']['source_run'];sha=winner['design']['mask_sha256'];elapsed=(datetime.now(timezone.utc)-datetime(2026,11,11,18,17,44,tzinfo=timezone.utc)).total_seconds()
recipe='The selected winner comes from the interface/phase-guided release and exact-ascent lineage recorded in its immutable inputs.'
if 'closing-cross-ascent' in winrun:
 recipe='The winning final step crossed the 113.163914 and 110.412494 binaries: release exactly their 716 disagreement pixels at the midpoint, phase-constrained SLSQP, staged re-fixing, then exact binary ascent. Both parents descend from interface and phase-guided release cycles.'
elif 'final-phase-ascent' in winrun:
 recipe='The winning final step released 768 phase-guided pixels from the independently scored 112.821208 checkpoint, then used phase-constrained SLSQP, 65%-retention fixing and exact binary ascent. Its lineage alternates interface and phase-guided release cycles.'
text=f'''# Track F: best binary η = {v:.12f} at 2λ

**Best independently scored binary η at f=1 is {v:.12f}**, or
**{100*v/ceiling:.4f}%** of the certified ceiling 205.11629420071129. This is
**{100*(v/baseline-1):.4f}% above** the inherited 101.70504680785534 design.
The remaining ceiling/binary ratio is **{ceiling/v:.5f}**. All reported floors use
the 80×80 offset-source grid, χ=5+10⁻⁴i and binary pixels at the physical frequency.

- Winning run: [{Path(winrun).name}](../../../{rel(winrun)}/designs.jsonl).
- [Final selected masks](../../../{rel(val)}/designs.jsonl) and [independent scores](../../../{rel(val)}/designs.scores.jsonl).
- [Plain winning mask](../../../{rel(val)}/mask-best.txt). SHA-256: `{sha}`.
- [Audit and complete run summary](summary.json); [prospective decisions and chronological notes](LAB_NOTES.md).

{recipe}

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
{chr(10).join(rows)}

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
| Physical η at f=1 | {par[0]['peak']['eta_at_f0']:.8f} | {imp[0]['peak']['eta_at_f0']:.8f} |
| Physical peak η | {par[0]['peak']['eta_peak']:.8f} | {imp[0]['peak']['eta_peak']:.8f} |
| Peak frequency | {par[0]['peak']['f_peak']:.11f} | {imp[0]['peak']['f_peak']:.11f} |
| Fitted physical Q | {q0:.2f} | {q1:.2f} |
| Fitted zero-absorption Q | {par[1]['fit']['Q']:.2f} | {imp[1]['fit']['Q']:.2f} |
| Zero-absorption peak η, diagnostic only | {par[1]['peak']['eta_peak']:.5f} | {imp[1]['peak']['eta_peak']:.5f} |
| Absorption fraction | {100*par[0]['energy']['absorption_fraction']:.4f}% | {100*imp[0]['energy']['absorption_fraction']:.4f}% |
| Radiation fraction | {100*par[0]['energy']['radiation_fraction']:.4f}% | {100*imp[0]['energy']['radiation_fraction']:.4f}% |

Physical Q increases **{100*(q1/q0-1):.2f}%**, while the fitted resonant amplitude/Q
coupling proxy changes **{100*(c1/c0-1):+.2f}%**. Improved confinement explains the
response gain despite slightly weaker coupling. Fit relative RMS errors are
2.8×10⁻⁶–1.3×10⁻⁵, and all reported discrete loss balances close within 6×10⁻¹³.
“Radiation” is the vacuum/PML remainder in the fixed discretization.

The supplied **3λ winner independently scores {loss[1]['eta']:.9f}** against
687.16316 and has **{100*loss[1]['absorption_fraction']:.4f}% absorption /
{100*loss[1]['radiation_fraction']:.4f}% radiation**. Only direct solves were used
for its loss balance; no exact engine was run at 3λ. Its much smaller relative
ceiling gap coincides with substantially better confinement: it is primarily
absorption-limited, whereas the measured 2λ masks are primarily radiation-limited.

Neither tiny frequency retuning nor absorption removal from these fixed 2λ
geometries reaches 205.116. Under a single-mode, unchanged-coupling extrapolation
for the 112.054 mask, fitted loss rates imply absorption Q≈{qabs:.0f}; reaching the
ceiling would require loaded Q≈{qneed:.0f} and radiative Q≈{qrneed:.0f}, about
{qrneed/imp[1]['fit']['Q']:.2f}× its present radiative Q. This is a heuristic,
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
{datetime.now(timezone.utc).strftime('%H:%M:%S UTC')} ({elapsed/60:.2f} minutes elapsed).
No experiment workers remain running at final handoff.

The required independent scorer checked **{s['validated_rows']} selected final
and checkpoint rows** at the 2λ ceiling. Maximum discrepancy from the saved
optimizer values is **{s['max_score_discrepancy']:.3g}**. The audit validates all
**{s['saved_binary_rows']} stored rows** (including validation copies) as binary
with correct dimensions and verifies snapshot/config hashes. It does not claim
that every intermediate accepted move was independently rescored.

Maximum embedded Woodbury/fresh-solve discrepancy is {s['max_woodbury_error']:.3g};
maximum recorded inverse-refresh drift is {s['max_inverse_drift']:.3g}. Directional
objective/constraint checks pass at relative error ≤{s['max_gradient_relative_error']:.3g}.
Many continuous stages hit iteration limits; no continuous KKT certificate is claimed.

Completed workers used {s['worker_seconds']:.1f} worker-seconds and
{s['release_evals']} recorded release/repair solves, excluding the interrupted
closing release's unavailable solve count, independent scoring, and the short
failed metadata-only completion attempt. At most four scientific processes
ran concurrently, single-threaded except the initial exact control (four threads),
all at nice 10. Maximum worker RSS was {s['max_worker_rss_mb']:.1f} MiB; even four
such peaks total {4*s['max_worker_rss_mb']/1024:.2f} GiB, below 6 GB. No pods,
spending, commits, or edits outside this track and its run directories were used.
No grid/PML convergence or fabrication claim is made.

Re-score the selected masks from the repository root:

```bash
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
  PYTHONDONTWRITEBYTECODE=1 nice -n 10 \\
  /nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3 \\
  builder/ldos_score.py {rel(val)}/designs.jsonl \\
  --no-dense --ceiling 205.11629420071129
```

[driver.py](driver.py) runs release/ascent cycles; [experiment.py](experiment.py)
contains the Track E adaptation and phase-tangent selector; [early_complete.py](early_complete.py)
implements the larger binary completion; [spectrum.py](spectrum.py) and
[loss_diagnostic.py](loss_diagnostic.py) implement diagnostics. The imported
Claude engine and builder remained read-only. Exact parameters, input masks,
source snapshots, accepted designs and traces are retained per run.
'''
(val/'mask-best.txt').write_text(winner['design']['mask'])
(track/'REPORT.md').write_text(text)
