# Track F: release and re-fix from the new 2λ incumbents

Status at 18:44 UTC: **best independently scored binary η at f=1 is
111.94367136410649**, an immutable ascent checkpoint after two interface cycles
and a 512-pixel phase-tangent-guided release, phase-SLSQP and exact binary ascent. The inherited best was
101.70504680785534. Grey and spectral values are diagnostics only.

Main findings so far: simple exact continuation gained only 0.041%; raw
rounding badly underestimated useful releases; the first three basins remain
separated during repair. The inherited 2λ winner is 77.57% radiation-loss
dominated, while the 3λ winner is 74.72% absorption-loss dominated. This supports
a practical confinement bottleneck but does not establish relaxation looseness.
Scores and final masks so far: `runs/20261111T184200Z-desktop-lowdesign-codex4-validation4/`.
Current winning checkpoint: `runs/20261111T184400Z-desktop-lowdesign-codex4-interface-phase-checkpoint/`.

| Completed experiment | Raw binary after fixing | Independently scored after exact repair |
|---|---:|---:|
| Exact control, inherited best | — | 101.74691157 |
| First interface cycle, best parent | 95.52060021 | 103.22355895 |
| First interface cycle, second parent | 82.68818791 | 99.61630072 (time limit) |
| First interface cycle, third parent | 3.17844618 | 96.03324908 (time limit) |
| Crossover, inherited best and second | 4.76172301 | 102.54884732 |
| Second, broader interface cycle | 11.41452980 | **106.26052739** |
| Phase-tangent-guided 512 release | 94.29572723 | **109.00319999** |

## Budget and decisions made before experiments

The 45-minute wall budget ends **19:02:44 UTC**; no new experiments after
**18:57:44 UTC**. First 15 minutes: interface release/re-fix and exact ascent
from 101.705, 98.088, 94.849, plus exact control on the best. Next 15 minutes:
crossover and adaptive follow-up cycles. Next 10 minutes: finish exact repair,
loss diagnostics and select candidates. Last 5 minutes: independent validation
and final reporting. A task finishing early releases its slot; no more than
four scientific processes, ordinary workers single-threaded, one exact control
may use four threads, all nice 10, total memory below 6 GB. No subagents, pods,
spending, commits, or edits outside codex4 and its run directories.

The top masks already have narrow resonances tuned to f=1. Single-pixel changes
can shift resonance by more than a linewidth, so gradients alone are poor
binary move predictors. Exact Woodbury single/pair/triple scores retain the
finite perturbation denominator. Source coupling matters along with Q: use
z=1/x_s, γ=-Im z and t=Re z/γ. Minimizing log γ at fixed t maximizes the
physical source response on that phase constraint, rather than Q alone.
Continuous shape improvements may initially look poor after rounding; every
completed release must receive exact binary repair before judgment.

1. **Three 512-interface-pixel phase-SLSQP release/re-fix cycles.** Same random
seed and parameters on each parent. Expected gain 0–5% per cycle, moderate
confidence based on Track E; estimated 4–10 minutes release plus 3–6 minutes
exact ascent each. Initial 300 SLSQP iterations, 90 per repair stage, retain
65% of free pixels per stage, enumerate final eight. Falsifier: completed
binary plus exact ascent fails to beat its parent. Distinct final masks/values
would show persistent basin dependence; no global inference from a failure.
2. **Exact control from 101.705.** Complete singles/pairs followed by restricted
triple completion and anchor probes, at most 420 seconds. Expected gain small
(<1%), low confidence of gain, high confidence in fresh-solve checks.
Falsifier: no improving tested move. This separates simple discrete repair
from the release mechanism; restricted 3-opt failure is not full 3-opt.
3. **Disagreement-only crossover**, planned after inspecting Hamming distances:
midpoint on exactly the two parents' disagreement pixels, optimize, staged
refix, exact ascent. Expected 0–5% gain, low confidence, 5–12 minutes.
Falsifier: polished offspring does not beat the better parent.
4. **Loss partition at 2λ and 3λ**, if time remains: one direct solve each,
under 10 seconds; expected diagnosis, no optimization gain. High confidence
in the algebraic balance; radiation-dominated 2λ and more absorption-limited
3λ would support finite-footprint confinement as a practical bottleneck.
Falsifier: measured partitions do not differ in that direction. This cannot
by itself establish relaxation looseness or global binary optimality.

## Chronological record

18:17–18:18 UTC: read BRIEF, README and Track E report and implementation.
Copy the tested Track E implementation into this track, preserving parents
and Claude's exact engine read-only. The imported exact engine uses the same
fixed discretization as the scorer; fresh independent scoring is mandatory.

18:19 UTC: all five inherited masks independently rescored. Best is
**101.70504680785534**; second 98.0878723515532; third 94.84860503239938.
Input copies, provenance hashes and scores live in
`runs/20261111T181744Z-desktop-lowdesign-codex4-inputs/`.
Top-two Hamming distance 673; best/third 875; second/third 714. Three matched
release workers and one four-thread exact control launched. Gradient checks
are embedded in each release; exact updates are checked against fresh solves.

18:20 UTC: initial best-parent grey release reaches 103.1358 at its 300-iteration
cap (not a binary result). The exact control escapes the supplied pair optimum
with a triple [3886,2720,6104] and then small further moves. For crossover,
use the better parent's source-response phase, not the midpoint's phase:
otherwise a detuned midpoint can lock the equality constraint to a poor phase.
The midpoint is still the initial continuous density on exactly the disagreement
set. This adjustment is made prospectively, before running crossover.

18:21 UTC: exact control finished in 146.5 seconds at fresh η=101.7469115675,
218 moves (182 singles, 11 pairs, 25 triples), then complete singles/pairs and
its restricted triple/anchor set found no gain. Peak RSS 1126 MiB. This is a
small 0.041% improvement, not a global or full 3-opt certificate.

A free slot allowed the already planned two-solve loss diagnostic early (2.3 s
predicted actual cost under 10 s), before crossover. At the inherited 2λ winner:
**22.4284% absorption / 77.5716% radiation**. At the supplied 3λ winner:
**74.7202% absorption / 25.2798% radiation**. Discrete balances close to
3e-13 relative. Thus the best 2λ design leaks predominantly into the vacuum/PML
channel, whereas 3λ is mainly material-loss limited. This supports the practical
confinement hypothesis, but does not decide whether a different 2λ geometry or
the relaxation is responsible for the remaining ceiling gap. No exact engine
was used at 3λ.

18:22 UTC, crossover launch: the inherited 101.705 and 98.088 masks disagree
on 673 pixels. Release all and only those pixels at density 0.5, target the
101.705 parent's phase, 400 initial and 90 repair iterations, keep 75% free per
stage, exact final-eight completion, then 420 seconds exact ascent. Expected
0–5% binary gain; low confidence because the midpoint may leave both resonant
basins; estimated 6–10 minutes. Falsifier: completed exact-polished offspring
fails to exceed 101.705. This is an exploratory comparison, not a matched
parameter comparison with the 65%-retention interface runs.

18:23 UTC: best-parent first release: max saved grey about 103.18, raw binary
95.5206002 (112 changed pixels); exact ascent has already recovered >103.16.
Second-parent raw binary 82.6881879 (101 changed pixels), exact recovery in
progress. Neither raw decline is treated as a failed cycle. Crossover midpoint
optimization is reaching >102 grey, so it did not remain trapped at its initial
badly detuned phase. These are provisional optimizer readings until independent
binary re-scoring. The two loss partitions actually took 0.496 s in one worker.

18:25 UTC: inherited pipeline logs show the g8000 initial full-grey η was only
70.7024, rising to 99.9236 with eight free variables during fixing. The g5000
initial grey was 64.2158, rising to 96.5995 before its final rounding. Thus these
finite-iteration grey solutions are not estimates of the continuous optimum;
comparing them with the certified ceiling cannot isolate relaxation looseness.

Prospective second-wave decision: once the first best branch finishes, compare
(a) a broader 768-interface release with a new random seed, 400 initial/70 repair
iterations and 80% retention, and (b) a 512-pixel contiguous patch centred on the
largest favorable infinitesimal flip derivative, 300/90 iterations and 75%
retention. Both target the completed best binary's phase and receive full-grid
exact ascent. Expected gain 0–3% each, moderate confidence in interface and
low-to-moderate in patch; predicted 5–10 minutes each. Falsifier for each:
exact-polished binary fails to exceed its common parent. A larger release tests
whether the first cycle stalled because its random interface subset was too
small; the patch tests coherent shape changes rather than dispersed edits.

18:28 UTC: broader 768-interface release reaches grey ~105.98; crossover's
polished binary is provisionally ~102.53, exceeding both of its original
parents but not the best first interface cycle. Lower-parent cycles still
improve slowly (~99.61 and ~96.03), so retain their 420-second ascent budgets
rather than call them converged. All endpoint comparisons will distinguish
true restricted-neighborhood exhaustion from time limits.

18:30 UTC, additional prospective experiment (after a slot frees): from the
103.22356 best first-cycle binary, release 512 pixels selected by a feasible
phase-tangent descent direction, then phase-SLSQP and exact binary repair.
For cost derivative a=∂logγ and phase derivative c, set s=1−2ρ at a binary
parent. Solve the one-constraint projection u=max(0,−a*s−λ*c*s), choosing λ by
bisection so (c*s)·u=0. Release the largest 512 u entries. This removes the
first-order detuning direction while respecting inward binary box directions;
it is a selection heuristic, not a finite-step guarantee. Expected 0–5% gain,
low-to-moderate confidence, 5–10 minutes including repair. Falsifier: exact-
polished binary does not beat its parent or performs no better than random
interface/patch at comparable effort. Chosen because continuous phase control
helps, but random interface subsets may waste variables on mere detuning.
Parameters: 400 initial/90 repair iterations, 75% retention, 420 s exact ascent.

18:31 UTC: first lower-parent outcomes independently confirmed at
**99.61630072186834** and **96.03324908201401**, both time-limited exact repairs.
Crossover completes at fresh 102.5488473200 after a raw 4.7617230; exact singles,
pairs and restricted triple probes exhaust after 431 moves. Independent check
pending. The phase-direction selector satisfies its linear tangent equation
at residual 1.0e-13 and selects 512 of 1066 positive inward components. Its
first 100 iterations reach grey 108.20, compared with ~106.02 for the broader
random interface. This is suggestive selection evidence, not yet a binary win.

Two prospective uses of the free fourth slot:
- Resolved physical and zero-absorption spectra of the inherited 101.705 mask
  (81 frequencies each plus local peak refinement, predicted 30–45 seconds).
  Expected no optimization gain; high confidence in directly solved response,
  moderate in single-mode fit. Falsifier for 'mostly leakage, not detuning':
  a large off-frequency physical gain, or disappearance of most gap at zero
  loss. Fit residuals and exact loss balance will be reported.
- Broaden the phase-guided release to 1024 variables from the same 103.22356
  parent, 400 initial/70 repair iterations, 80% retention, then 420 seconds
  exact ascent. Predicted 8–12 minutes, expected 0–8% gain, moderate-low
  confidence because current evidence is grey only. Falsifier: polished binary
  fails to beat its parent or the 512-variable version. This replaces an
  unlaunched large random-interface idea because the early phase-guided
  trajectory is appreciably stronger at lower dimension.

18:32 UTC: inherited winner's resolved spectrum finished in 60.7 s (exceeded
45 s estimate under concurrent load). Physical fitted Q=14581.39, versus
zero-absorption fitted Q=18862.52; relative RMS fit residuals 2.8–2.9e-6.
Physical peak η=101.70504924 at f=0.99999999467 adds only 2.43e-6 to f=1.
Zero-absorption peak η=131.21302542. Thus retuning alone is negligible and
removing absorption from this fixed mask still leaves a substantial gap to
205.116. The zero-loss number is a diagnostic under another material loss,
not a new floor or a bound on other geometries. Larger phase-guided release
now launched as declared.

18:36 UTC: prospective next cycle, after broader-interface branch completes:
apply 512-variable phase-direction release to that new (~106.26) binary, then
400/90-iteration SLSQP, 75% retention, 420 s exact repair. Expected 0–5% gain,
moderate-low confidence; 6–10 minutes. Falsifier: no gain after complete binary
repair. This tests transfer of the promising selector to a differently repaired
shape, rather than only further optimizing its original 103.22356 parent.

18:37 UTC: independent scorer confirms the broader-interface result
**106.26052739024794**, from raw 11.41452980, and crossover
**102.54884732001669**, from raw 4.76172301. The first targeted phase release
is raw 94.29572723 and has entered exact repair; no verdict yet. Next targeted
cycle from 106.26052739 launched as predeclared.

18:40 UTC: first phase-guided release has recovered to ~108.997 binary during
exact ascent, exceeding its ~108.733 saved grey stage; full-grid discrete
repair can improve pixels outside the released subset. The patch has only
recovered ~103.4 so far. These are provisional until final scoring.

Prospective repeat: once the ~109 phase-guided branch completes, recompute its
phase-tangent direction and release the best 512 pixels anew. Use 400 initial,
90 repair iterations, 75% retention, 420-second exact repair. Predicted 6–10
minutes, expected 0–4% gain, moderate confidence in some gain but low confidence
of large gain. Falsifier: completed polished child fails to exceed the parent;
a small gain would suggest diminishing returns within this family.

18:42 UTC: independent scoring confirms **109.0031999860108** from the first
phase-guided 512 cycle. It exhausts complete singles/pairs and the restricted
triple/anchor probes in 281 s, 484 moves (460/14/10). Repeated targeted cycle
has launched from this completed binary. The simultaneous phase1024 and
interface2-phase runs are now in binary repair from raw 73.46215682 and
91.84623705, respectively. All these raw values are independently confirmed.

18:44 UTC prospective adaptive branch: the repeat phase-guided release from
109 reaches only ~110.39 grey, suggesting diminishing returns for that selector.
The interface2-phase ascent already reaches >111.84 binary while still running.
Save its last complete accepted row as an immutable checkpoint and independently
score it, then release a new random set of 768 interface pixels, 300 initial/
70 repair iterations, 75% retention, 300 s exact repair. Predicted 7–10 minutes,
expected 0–3% gain, moderate-low confidence. Falsifier: no polished binary gain
on the checkpoint. Random selection may include coordinated changes that the
first-order phase selector omits. This branch deliberately uses a documented
checkpoint, not the later final parent; comparisons will retain that lineage.

18:44 UTC: saved interface2-phase move 262 as an immutable checkpoint. Required
scorer confirms **111.94367136410649** (tracking discrepancy 9.35e-12).
Alternate-interface branch launched from this exact saved mask. A checkpoint
path typo initially referenced a nonexistent directory; corrected before any
scientific work, with no changed mask or result. Patch finished at fresh
103.5166315636 after 409 moves; independent final check still pending.

18:48 UTC: interface2-phase completes at fresh **112.05412246410171**, 462
moves in 291 s, with tested neighborhoods exhausted. Independent validation
batch 5 includes this endpoint, the patch endpoint, the immutable checkpoint,
and prior finals. The 3λ loss-diagnostic mask is also independently scored
with its own 687.16316 ceiling.

Prospective diagnostic: same resolved physical/zero-loss spectra on the
112.054 binary, expected 60 s under load, high confidence in direct responses,
moderate in the single-mode interpretation. Expected no optimization gain.
Falsifier for confinement-led improvement: fitted Q does not rise, or the gain
instead comes mainly from a larger amplitude/Q coupling proxy. This is a
representative improved mask; a later final winner may differ.

18:49 UTC prospective diagnostic optimization: the repeated phase512 cycle's
refix-12 (11 free pixels) reports phase residual 1.4568 and grey η≈35.36,
versus feasible refix-11 (15 free) at 110.378. Enumerate all 32768 binary
assignments of those 15 variables from the saved feasible state, then 240 s
exact full-grid repair. Expected raw gain (the 15-variable neighborhood contains
the later completed mask) but uncertain final gain, 0–2% over its 109 parent;
moderate confidence in raw improvement, low in better polished outcome.
Predicted 10–30 s completion plus 4 min ascent. Falsifier: polished result is
no better than the ordinary repeat. This directly tests late fixation damage;
unequal final ascent budgets will be disclosed.

18:49 UTC: the 112.054 spectrum has fitted physical Q=16611.52 and zero-loss
Q=22429.39. Its physical peak is 112.05453239, only 0.000410 above f=1; zero-loss
peak is 150.97166274. Absorption/radiation fractions are 25.7222%/74.2778%.
The relative fit RMS is ~1.3e-5. Compared with the inherited winner, Q rises
13.92% while resonant amplitude/Q decreases ~2.94%: confinement explains the
net gain despite slightly weaker coupling. Radiation still dominates.

Early-completion's first attempt enumerated successfully but failed while
writing its final metadata because `source` duplicated the logger's automatic
source field. Rename the metadata key and retry; preserve the failed run's
saved accepted masks. No physics formula or mask was changed by the fix.

18:50 UTC prospective final shape cycle: once the alternate-interface ascent
has repaired its resonance, freeze and independently score an accepted binary
checkpoint, then run a 768-pixel phase-direction release, 300 initial/60 repair
iterations, 65% retention, and 240 s exact ascent. Expected 0–3% gain, moderate-
low confidence; predicted 6–9 minutes, with wall budget ending 19:02:44.
Falsifier: completed binary repair fails to improve the checkpoint. The shorter
repair schedule leaves time for exact ascent and independent final validation;
it is not a matched comparison with earlier 75%/80% schedules. No new
experiment will start after 18:57:44.

18:51 UTC: alternate-interface move 136 independently scores
**112.82120753471204** (tracking error 1.38e-11). Final 768-phase cycle launched
from this immutable checkpoint with the declared shorter schedule. Early-15
completion produced raw 47.58591050, followed by binary repair already near
110.1; the standard repeat is also near 110.2, so no evidence yet of a distinct
better polished basin. The 1024-variable guided branch finished at fresh
110.4124936753 after 759 moves, with its tested neighborhoods exhausted.

18:53 UTC prospective last crossover, if the inherited disagreement set is
≤1024 pixels and a slot frees by 18:54:30: combine the completed alternate-
interface binary (~113.05, still in ascent) with the separate 110.41249
phase1024 branch. Release exactly their disagreement pixels at the midpoint,
use the better parent's phase, 200 initial/40 repair iterations, 65% retention,
and 180 s exact ascent. Predicted 5–7 minutes; expected 0–2% gain, low confidence.
Falsifier: polished child fails to beat its better parent. Earlier crossover
worked, and the remaining minutes permit a small test of recombining the
improved branches; it is a shortened, unequal-effort experiment. This is an
adaptive addition after the previously labelled final phase cycle, without
moving the 40-minute launch cutoff or the 45-minute total deadline.

18:55 UTC: required scoring confirms alternate-interface final
**113.16391422456252**, phase1024 **110.41249367528695**, and early-15 repaired
**110.2283334222086**. Closing crossover launched at 18:54:20, on exactly
716 disagreement pixels; its midpoint η is 7.8247. The final guided release
has finished fixing. No more optimization experiments are planned; the queue
closes ahead of the 18:57:44 cutoff. Finish these ascents, audit and report.

18:56 UTC: final guided branch is provisionally ~113.86 binary. Closing
crossover reached grey 114.87317, then its coarse/short fixing schedule lost
phase feasibility already at 196 free pixels (residual −6.80, η≈4.05).
No verdict until its exact ascent finishes. Standard guided repeat finishes at
fresh 110.219061269; the early-15 version independently scores 110.228333422,
only +0.00927 despite a better raw completion, with unequal ascent budgets.
This does not provide evidence for a large new basin escape.

18:57–18:58 UTC: closing crossover's phase-infeasible iterations were stalled
with only one materially grey pixel, repeating essentially the same η≈4.05.
Interrupt that continuous worker at 18:57 (exit 130), reconstruct its free set
from the saved stage snapshots, finish the remaining endpoint fixing without
more continuous iterations, enumerate the last eight variables, then continue
the same pre-cutoff experiment with 180 s exact ascent. `finish_cross.py`
records this continuation. This is not a new shape experiment after the cutoff.
The interrupted release's exact solve count is unavailable and excluded from
aggregate recorded solve counts; its elapsed time remains included.

18:58 UTC: final guided endpoint independently confirmed at
**113.87055877154981**. Closing crossover's completed raw binary independently
scores **4.055505911694989**. Despite the phase-infeasible late refinement,
its exact ascent has recovered above 114.54 in about 35 s, exceeding the current
confirmed incumbent provisionally. This is another case where rejecting the
raw completion would discard useful geometry. Final scoring is still pending.

19:00 UTC: closing crossover completes after 358 exact moves (336 singles,
13 pairs, 9 triples), exhausting its tested neighborhoods in 133.5 s. The
required independent scorer confirms the final winner at
**114.65470343747884**. All scientific workers have ended. Final audit checks
33 selected endpoints/checkpoints, 7088 stored rows including validation copies,
with maximum selected optimizer/scorer discrepancy 1.38e-11. Final report and
artifact links are being rendered before the 19:02:44 budget endpoint.
