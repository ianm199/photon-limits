# Grid study, tight ladder and designs: the 2026-11-10 pod session

One Runpod H100 (slot `grid`, US-MO-1), 19:02 to 23:29 UTC, 4.46 h, **$17.85**. Plan:
`docs/pod-queue-2026-11-10.md`. Runs: `runs/20261110T190622Z-*`. Every bound below is
certified by `certify sparse-ldos` (source c4ee1d2b) with no correction unless the row says
otherwise, and has one checker. All instances are the mirror-symmetric (axis) family.

## 1. Does the grid matter? The bound falls a little and then settles

Tight solves at λ/40 and at λ/120 on the same physical instance
(`builder/ldos_field.py --refine 3`), and certified upper bounds on finer grids from duals
carried over with `research/grid/dual_transfer.py`.

| Instance | Im χ | λ/40 tight | λ/120 tight | Change | Finer grids, carried over |
|---|---|---:|---:|---:|---|
| 0.225λ (9 cells) | 1e-2 | 1.2413190 | 1.2386709 | −0.21% | from λ/40: ≤ 1.2430223 (λ/120), 1.2431528 (λ/200), 1.2431887 (λ/280) |
| 0.5λ (21 cells) | 1e-2 | 1.6830279 | 1.6765963 | −0.38% | from λ/40: ≤ 1.6859495 (λ/120), 1.6861744 (λ/200); see section 5 for λ/280 and λ/360 |
| 1λ (41 cells) | 1e-2 | 4.2121300 | 4.1350716 | −1.83% | from λ/40: ≤ 4.1764206 (λ/120); see section 5 for λ/360 |
| 2λ (81 cells) | 1e-2 | 12.898995 | 12.826702 | −0.56% | from λ/40 with margin: ≤ 12.909284 (λ/120) |
| 0.5λ (21 cells) | 1e-4 | 1.6901282 | 1.6834112 | −0.40% | |
| 1λ (41 cells) | 1e-4 | 5.3585088 | ≤ 5.3397343 | at least −0.35% | the λ/120 solve hit its iteration cap at gap 0.047 |

- **Refining the grid three times lowers the tight bound by 0.2% to 1.8%.** It fell in all six
  pairs above. In the earlier pilot the 0.175λ bound fell 0.37% and the 0.325λ bound rose
  0.003% (`docs/pod-queue-2026-11-10.md`).
- **A carried-over dual sits 0.4% to 1.0% above the fine grid's own tight value** (0.5λ: +0.56%,
  1λ: +1.00%, 2λ: +0.64%).
- **The 2λ carry-over needs margin in the coarse dual.** Coarse duals at ε 1e-8 fail on the fine
  grid (27 negative directions). At ε 3e-8 it certifies 12.909284 through a correction, at
  ε 1e-7 12.948315 and at ε 1e-6 13.724705, both with no correction. The coarse values at those
  ε are 13.009739, 13.403989 and 19.038879, so the closed-form rescaling in the transfer
  recovers most of the margin's cost.
- **Tight solves stall on grids five or more times finer.** The 0.225λ instance at λ/200 ran 150
  iterations to gap 0.006 and at λ/280 hit its time limit; a rescaled start (`--s0` divided by
  K²) did not help. The fine end of each curve therefore comes from carried-over duals.

## 2. The tight ladder: every pixel priced from 0.5λ to 7λ on one family

| Side | Cells | Pixels | Tight bound | ε | Iterations | Solve |
|---|---:|---:|---:|---|---:|---:|
| 0.5λ | 21 | 441 | 1.6830279 | 1e-10 | | earlier |
| 1λ | 41 | 1,681 | 4.2121300 | 1e-10 | | earlier |
| 2λ | 81 | 6,561 | 12.898995 | 1e-8 | 54 | 121 s |
| 3λ | 121 | 14,641 | **20.760357** | 1e-10 | 53 | 287 s |
| 4λ | 161 | 25,921 | 27.747846 | 2e-8 | | earlier |
| 5λ | 201 | 40,401 | **33.264270** | 1e-9 | 57 | 1,389 s |
| 6λ | 241 | 58,081 | **38.428945** | 1e-9 | 55 | 2,331 s |
| 7λ | 281 | 78,961 | 43.083377 (ε 1e-10), 43.623003 (ε 2e-8, two checkers) | | | earlier |
| 10λ | 401 | 160,801 | 55.549856 (blended dual) | | | earlier |

The three new solves landed within 3% to 9% of their predicted times (280, 1,420, 2,540 s).

## 3. Designs under the ceilings at 3λ to 10λ

`builder/ldos_topopt.py` on the pod's spare CPU cores, three rounds, 25 designs. Every design
was re-scored on the desktop by `builder/ldos_score.py` with a fresh solve: the largest
difference from the optimizer's value is 1.4e-12, and none exceeds its ceiling
(`runs/20261110T190622Z-design-scores.jsonl`).

| Side | Best design | Ceiling | Share | Designs |
|---|---:|---:|---:|---:|
| 3λ | 13.480753 | 20.760357 | 65% | 4 |
| 4λ | 21.411299 | 27.747846 | 77% | 6 |
| 5λ | 23.323502 | 33.264270 | 70% | 4 |
| 6λ | 28.286524 | 38.428945 | 74% | 4 |
| 7λ | 29.165060 | 43.083377 | 68% | 4 |
| 10λ | 31.113924 | 55.549856 | 56% | 3 |

These are floors from a few starts each. The spread between starts is large (4λ: 13.7 to 21.4),
so more starts would raise them. This is the first test of the ceilings past 3λ.

## 4. Low loss on the mirror-symmetric family

New coarse values, solved on the desktop: 0.5λ 1.6901282 and 1λ 5.3585088 at Im χ 1e-4. The
1λ value is 17% above the offset-family 4.5733, which is the known gap between the two
families at this size.

## 5. Carried-over bounds on the finest grids

Four certifications ran on the pod's CPUs with a certifier built there from the same source
(hash c4ee1d2b). Their files were lost when the pod was deleted (see "What went wrong"). They
are regenerated on the desktop from the same inputs
(`runs/20261110T190622Z-desktop-transfer-curves/summary.txt`). A row counts as certified only
when the desktop column has a value.

| Instance | From | To | Seen on the pod | Re-certified on the desktop |
|---|---|---|---:|---:|
| 0.5λ | λ/40 tight dual | λ/280 | 1.6862362 | **1.6862361601486349** |
| 0.5λ | λ/120 tight dual | λ/360 | 1.6768474 | **1.6768473742324639** |
| 0.5λ | λ/40 tight dual | λ/360 | 1.6862615 | **1.6862615478754166** |
| 1λ | λ/120 tight dual | λ/360 | 4.1293846 | not re-certified (out of memory) |

The desktop values agree with the pod's to 11 digits. The transfer is deterministic to rounding,
so the last digits differ.

**The 0.5λ curve has three grids.** λ/40 tight 1.6830279, λ/120 tight 1.6765963, λ/360 at most
1.6768474. The λ/360 bound is 0.015% above the λ/120 tight value, so the bound has settled to
that level between λ/120 and λ/360. The λ/360 certification takes 23 to 27 GB of memory and
343 s on the desktop.

The 4λ carry-over (λ/40 to λ/120, 233,289 pixels) is undecided. The ε 2e-8 dual was refused.
The ε 1e-7 dual (coarse 29.020908, carried-over value 28.028) was still in the certifier after
58 minutes when the pod was shut down. It has not been run since. It needs a machine with more memory than the desktop.

## What went wrong

- **The GPU sat idle for the first hour** ($4). The worker crashed at start because
  `completion/gpu_pod.sh setup` did not push `ipm/ldos_ipm.py`, which `cipm.py` imports. The
  launcher is fixed. The queue was not checked after it was started.
- **Six more idle minutes.** Two retry jobs were queued with their flags as one argument (zsh
  does not split `$VAR`). argparse exited, and `worker.py` did not catch `SystemExit`, so the
  worker died. A watchdog ran from then on. `worker.py` catches it now (not yet run on a pod).
- **CPU oversubscription.** Twelve design searches, a CPU probe and the worker exceeded the
  pod's 22-core quota and throttled the worker. Four searches and the probe were stopped. The
  certificate on the desktop replaced the CPU probe as the gate.
- **Lost files.** The final cleanup ran `pkill -f` with a pattern that also appeared later in
  its own command line. It killed its shell before the copy, and the pod was then deleted.
  Lesson, now the third time: never `pkill -f` inside a command line that contains the pattern;
  kill by pid.
- **The desktop ran out of memory during the regeneration.** The 1λ certification at λ/360
  (136,161 pixels, 1,259,973 nodes) grew from 6 GB to 39 GB within seconds at 00:13 UTC on 2026-11-11. The
  system memory watchdog (earlyoom) killed it and its whole process group, which ended the
  regeneration job. Low memory also made the watchdog kill two Go compile jobs that belonged
  to other work on the desktop, and one minio container (`agent-stack-libdemo-minio-1`),
  which restarted two seconds later and reports healthy. A guard that polled free memory
  every 2 s was too slow to act first. Rule: no certification above 900,000 grid nodes on
  the desktop. The 0.5λ instance at λ/360 (888,093 nodes) peaked at 27 GB and passed.

## Cost against the plan

Planned core: about $13. Actual: $17.85. The difference is the idle hour ($4), the 2λ fine-grid
solve running 35% long, and one added 4λ margin solve ($0.75). Dropping the three fine-grid
tight jobs that would have stalled saved about $2.
