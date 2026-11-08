# GCD calibration: what few constraints cost in tightness (2026-11-03)

Princeton's generalized constraint descent (GCD, dolphindes git 759ef85)
certifies within 0.3% to 2% of the exact pixel-level ceiling at 1λ to 4λ,
Im χ 1e-2, once it runs with a few hundred constraints for 60 to 110
iterations. With 10 constraints it sits 5% to 13% above. At Im χ 1e-4 the
1λ dual certifies within 1% to 1.4% with 100 or more constraints. At 2λ and
3λ the low-loss duals do not certify at all, and the ε shift that makes 2λ
certify costs 90%.

Every gap below comes from `certify sparse-ldos` (certifier 6478382b) against
the exact ceilings: 3.8100940, 12.693391, 20.694913, 27.601784 at Im χ 1e-2
and 4.5733051, 205.11629, 687.16316 at 1e-4. 79 runs, 65 certified, none
below its ceiling. Data: site/data/gcd-calibration.json, one record per run
with its η-against-wall trajectory.

## The curve

Each cell is the best certified gap among stock runs with that constraint
cap k, then the run's GCD iterations and its estimated unloaded GCD time in
seconds. The estimate rescales each run's wall time by the unloaded cost of
one factorization (gcd/factor_bench.py) over the cost measured inside the
run, because most runs shared oversubscribed pods (see "Where the time
goes"). The loaded wall times are in the data file.

Im χ 1e-2:

| L | k = 10 | k = 30 | k = 100 | k = 300 | k = 1000 |
|---|---:|---:|---:|---:|---:|
| 1λ | +6.02% (130 it, 59 s) | +3.20% (55, 54 s) | +0.74% (70, 100 s) | +0.68% (65, 106 s) | +0.64% (65, 97 s) |
| 2λ | +12.58% (65, 179 s) | +7.31% (85, 363 s) | +1.94% (57, 340 s) | **+0.29%** (109, 1823 s) | +2.23% (53, 332 s) |
| 3λ | +4.61% (386, 3251 s) | +3.66% (274, 3068 s) | +1.96% (56, 1008 s) | **+1.16%** (70, 1618 s) | not run |
| 4λ, ε 1e-5 | +5.15% (45, 699 s) | +2.96% (45, 1025 s) | +1.88% (47, 1508 s) | +2.08% (46, 1475 s) | not run |

Im χ 1e-4:

| L | k = 10 | k = 30 | k = 100 | k = 300 | k = 1000 |
|---|---:|---:|---:|---:|---:|
| 1λ | +43.0% (785, 620 s) | +22.4% (310, 383 s) | +1.35% (140, 282 s) | +1.32% (110, 294 s) | +0.98% (123, 412 s) |
| 2λ | not certified (GCD 331.7) | not certified (302.1) | +90.0% with ε 1e-5 (81, 1026 s); ε 0 not certified (239.5) | not certified (235.2) | not certified (225.0) |
| 3λ | not certified (823.5) | not certified (819.8) | not certified at ε 0, 1e-6 or 1e-5 (771.4 at ε 0) | not certified (769.3) | not run |

- **Constraints pay only once GCD has run long enough to add them.** GCD
  adds two constraints per iteration and merges only past the cap. Until
  iteration k/2, runs with different caps follow the same path. The 2λ
  k = 300 run at +1.89% stopped at 54 iterations on a loaded pod. The same
  run on a quiet pod reached 109 iterations and +0.29% (12.730442). The 2λ
  k = 1000 run at 53 iterations held 102 constraints and behaved as k = 100.
- **At a fixed iteration count, more constraints than 100 do not help yet.**
  At iterations 57 and 58, 2λ k = 100 stood at 12.939 and k = 300 at 12.916. The
  gain from k = 300 comes in iterations 50 to 110.
- **Small k keeps creeping.** dolphindes stops when 5 iterations fail to lower
  the value. GCD is not monotone, so one uptick ends a run. Run to a one-hour
  cap instead, 3λ k = 10 went from +6.86% (35 iterations) to +4.61% (386),
  and k = 30 from +4.86% to +3.66%. k = 100 reached +1.96% in a third of the
  time.
- **2λ is the hardest size for small k.** Under the same stopping rule, 2λ
  at k = 10 and 30 sits 12.6% and 7.3% above, against 6.9% and 4.9% at 3λ and
  5.2% and 3.0% at 4λ. The earlier 2λ point (+7.5% with 30 constraints,
  docs/gcd-certified-ldos.md) agrees.
- **4λ carries ε and the certifier's correction.** Raw GCD duals at 4λ do not
  certify, so these runs solve with ε = 1e-5. Even so, the quiet k = 300 dual
  (GCD 28.155, +2.0%) certified only through the certifier's correction, at
  28.376. k = 100 certifies **28.121719** without correction, below the
  previous best GCD certificate at 4λ (28.868136).
- **Low loss at 1λ needs about 100 constraints.** 10 constraints sit 43%
  above and 30 sit 22% above. The audit's notebook-settings run (10
  constraints, 50 iterations) stopped at 25.26.
- **Low loss past 1λ is not certifiable with GCD today.** At ε = 0 the
  certifier answers "no shift proved F(y') positive definite on null(L)
  after 16 corrections". κ = 1.8e5 in place of 1e11 did not finish in 100 s.
  Warm-started ε runs: at 2λ, ε = 1e-6 is still refused and ε = 1e-5
  certifies 389.67 against 205.12. At 3λ neither ε certifies, and ε = 1e-5
  raises the GCD value from 771 to about 1,220. The raw ε = 0 GCD values sit
  10% (k = 1000) to 62% (k = 10) above the ceiling at 2λ, and 12% to 20% at
  3λ.

## Where the time goes

| L | k | CHOLMOD factor | CHOLMOD solve | assembly | A_k v | eigsh | constraints + Python | factorizations per iteration |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1λ | 10 | 62-71% | 14-20% | 6% | 1% | 1-6% | 5% | 78 |
| 1λ | 100 | 39-41% | 30-36% | 10-12% | 7-10% | 1-4% | 5% | 164-180 |
| 2λ | 10 | 67-70% | 21-26% | 3-4% | 0-1% | 1% | 2-4% | 99-113 |
| 2λ | 100 | 46% | 40% | 5% | 3% | 1% | 4% | 168 |
| 3λ | 10 | 68% | 21% | 4% | 1% | 1% | 5% | 104 |
| 3λ | 100 | 47% | 33% | 8% | 5% | 0% | 7% | 171 |
| 4λ | 10 | 62-68% | 26-32% | 1-2% | 0% | 0-1% | 3-4% | 111-143 |
| 4λ | 100 | 49% | 36% | 4% | 5% | 1% | 5% | 181 |

- **85% to 94% of GCD time is inside CHOLMOD.** Assembly, the A_k v products,
  constraint bookkeeping and Python glue take 6% to 15%. A Rust port of the
  glue would save at most that, so none was written.
- **The number of factorizations is the waste.** One GCD iteration factorizes
  A(λ) 80 to 180 times at k ≤ 100, and up to 300 times with 200 constraints.
  dolphindes' line search finds a feasible step by shrinking 0.7× with one
  Cholesky per try, then keeps shrinking while the value still drops. It also
  normalizes the Newton direction to unit length, which discards the Newton
  step size. The 2λ cProfile put 240 of 301 s inside `_line_search`.
- **Cost grows as the square of the iteration count.** Each iteration costs in
  proportion to the constraints it holds, which grow by two per iteration. A
  run of I iterations below its cap costs about c·I² seconds on 2 threads.
  c is 0.169 s at 2λ, 0.371 s at 3λ and 0.916 s at 4λ (quiet k = 300 runs).
  The 2λ-to-4λ ratio, 5.4, matches the ratio of single-factorization costs, 5.3.
- **One factorization is cheap, and threads do not speed it up.** Unloaded,
  A(λ) factorizes in 0.0036, 0.016, 0.049, 0.086, 0.15 and 0.32 s at 1, 2, 3,
  4, 5 and 7λ on 8 threads, about n^1.15. At 4λ, 4, 8 and 16 threads give
  0.10, 0.086 and 0.088 s. A 4λ k = 30 run did 25 s per iteration on 1 thread
  and 18 s on 8 (runs/20261103T030500Z-c8a.8xlarge-gcdcal-factor-bench,
  runs/20261103T030452Z-*-th1 and -th8).
- **Oversubscription cost more than anything in the algorithm.** numpy's
  OpenBLAS, the system OpenBLAS under CHOLMOD and OpenMP each start a thread
  pool, so an "8-thread" job ran 23 threads. With 12 such jobs on 64 vCPUs,
  one 4λ factorization took 0.44 to 0.48 s against 0.086 s alone, and an
  iteration took 72 to 214 s against 18 s. The earlier 7λ pod (two 16-thread
  jobs on 32 vCPUs) took 760 s per iteration, where 140 factorizations at
  0.32 s predict about 70 s.
- **Half of each factorization is the perimeter block.** dolphindes' operator
  is the Schur complement G⁻¹ = D − C A⁻¹ B, which couples every perimeter
  pixel to every other. The dual matrix inherits that block about three cell
  layers deep. With the block removed from G⁻¹, nnz(L) halves (4.07M to
  2.12M at 4λ) and so does the factorization time, at every size.
- **Memory is the assembly map.** dolphindes keeps every A_k and a dense
  (nnz × k) assembly map, capped at 512 MB, and past the cap it sums k sparse
  matrices on every assembly. calib_run.py raises the cap through
  ASSEMBLY_MAP_GB. Peak RSS at k = 300: 0.6 GB (1λ), 3.7 GB (2λ), 5.3 GB
  (3λ), 6.4 GB (4λ).

## Variants

None beat stock GCD on the tightness-against-time curve. Each was certified;
none certified below a ceiling.

| Variant | What changed | Result | Verdict |
|---|---|---|---|
| warm-start chain (gcd/chain_job.sh) | k = 30, then 100, then 300, each stage seeded with the previous best multiplier field as an extra constraint | Same pod, same wall time: 3λ chain +1.42% against direct k = 300 +1.16%. 2λ: chain +0.38% after 194 iterations, direct +0.29% after 109. 4λ: chain +2.40%, direct +2.81% certified with correction (its GCD value is +2.0%) | no gain. The 2λ chain first looked better (+0.38% against +1.89%); that direct run had a loaded pod and 54 iterations |
| tiles (`--variant tiles`) | the max-violation direction split over 2×2 or 4×4 spatial tiles, one constraint per tile per iteration | 3λ k = 100, 4×4, 30 min: +3.49% (direct k = 300 +1.16%). 2λ k = 100, 40 min: +2.93% (stock +1.94%). 1λ k = 100: +1.83% (stock +0.74%). 1λ low loss k = 100: +8.6% (stock +1.35%) | worse at every size and loss |
| damped Newton inner solve (`--variant newt`) | full Newton step first, halving on infeasibility and Armijo, decrement stop | 6× fewer factorizations per iteration, but GCD stalls: 1λ k = 30 +22.4%, k = 100 +10.4%, 2λ k = 30 +11.4% | worse. The stock solver's penalty and gradient steps do work at the PSD wall that plain Newton does not |
| adaptive spatial refinement (`--variant aref`) | block constraints split where the summed pixel residual is largest, no GCD | 1λ, 300 constraints: +5.89%. Toward pixel level (2,708 constraints after 18 splits): +3.54% at the 750 s cap | worse; piecewise-constant multipliers fit the optimal field poorly |
| diagA (`--variant diagA`) | A(λ) assembled as A0 + Sym(A1 diag(d) A2), no stored A_k | same values (1λ k = 300: +0.63% against stock +0.68%), memory flat in k, each factorization 2× slower | a memory fallback only |
| 1 to 2 threads per job | OMP_NUM_THREADS = OPENBLAS_NUM_THREADS = 1 or 2 | 4λ k = 30: 25 s per iteration on 1 thread, against 18 s on 8 and 72 to 214 s under oversubscription | keep: about 6× more GCD work per core |

## Recommendation

**Use a cap of twice the iterations the budget allows, about k = 200 for 100
iterations, run to a time cap with dolphindes' stopping rule off
(`--tol -1`), on 2 threads per job.** At 2λ to 4λ that setting gives 0.3% to
2% in 45 to 110 iterations. 10 or 30 constraints never get there: 3λ k = 30
sat at +3.66% after 274 iterations.

- **Projected 7λ cost.** c·I² with c scaled by the 7λ factorization cost
  (0.32 s against 0.016 s at 2λ) gives c ≈ 3.3 s on 2 threads. 70 iterations
  then take 4.5 hours and 100 take 9.2 hours. At the c8a.2xlarge price
  ($0.43/hr), that is $2 to $4 per run, or less with 3 runs sharing the
  instance. The earlier 7λ run spent $4.7 for 8 iterations at k = 10.
  Confidence 0.6 in the hours. Falsifier: the first 20 iterations of a 7λ
  run on 2 threads taking more than c·20² ≈ 22 minutes.
- **Expected 7λ value.** 70 iterations gave 1.2% to 2% at 3λ and 4λ, so expect
  the GCD value a few percent below the current certified 50.855664. The
  larger unknowns are the ε shift and the certifier's correction. At 7λ raw
  duals needed ε = 1e-4 (docs/gcd-certified-ldos.md), ε = 1e-4 cost 4.4% at
  2λ, and at 4λ the correction alone added 0.8%. The certifier's proof error
  (8e-9 to 3e-7 at 7λ) sets how small ε can go.
- **Low loss past 1λ needs certifier work first.** No ε that certifies costs
  less than 90% at 2λ. Until the proof error comes down, the tight IPM
  remains the only certified route at Im χ 1e-4.
- **Projected first 3D slab: use the tight IPM, not GCD.** With dolphindes'
  operator, the dense block covers the design's whole surface. A
  1λ × 1λ × 0.25λ slab at λ/20 has 2,000 voxels and 6,000 vector unknowns.
  At three cell layers and three components its dense block has about
  10,000 rows: about 1.3 TFlop per factorization, or 10 s. c then scales to
  about 100 s, so 70 iterations take about 140 hours. The tight dense IPM on
  6,000 unknowns is the size of the 2D 2λ instance (28 minutes on a
  c8a.16xlarge). Confidence 0.4 in the 10 s factorization. Falsifier: one
  CHOLMOD factorization of the slab's A(λ). GCD becomes worth it in 3D only
  after two changes: a line search that factorizes a few times per step
  instead of 100 to 300, and an operator without the dense surface block.
- **Where the next speedup is.** In this order: thread hygiene (done here,
  4× to 8×); a line search with fewer factorizations, which is most of the
  time but where the plain Newton replacement failed; then a lifted operator
  that keeps G⁻¹ factored instead of forming Sym(A1 D A2), about 2× per
  factorization in 2D and more in 3D.

## How the runs were made

- **Setup.** gcd/calib_run.py builds the Fig. 2a LDOS setup exactly as
  gcd/gcd_run.py does (λ/40, χ = 5 + i Im χ, d = 0.2λ), with dolphindes'
  sparse QCQP and the perimeter-only `get_GaaInv`. It times each phase
  exclusively, seeds numpy (dolphindes draws its starting multipliers at
  random), keeps the best multiplier field, and stops at the first iteration
  boundary past `--time-limit`. `--tol -1` turns off dolphindes' stopping
  rule. Variants are in gcd/variants.py.
- **Certification.** gcd/calib_cert.sh converts the final and the best
  multiplier fields with gcd/make_spec_and_y.py (κ = 1e11, margin 1e-6) and
  runs `certify sparse-ldos` with a 15-minute timeout. A cell reports the
  lower of the two certificates.
- **Pods.** Slots gcdcal (c8a.8xlarge) and gcdcal2 (c8a.16xlarge).
  gcd/pod_setup.sh installs SuiteSparse, OpenBLAS and a venv with
  scikit-sparse<0.5 and dolphindes. Batches: gcd/calib_batch.sh with
  gcd/jobs-*.txt, gcd/batch-f.sh and gcd/chain_job.sh. Run dirs:
  runs/20261103T0*-gcdcal-*. Tables: gcd/calib_collect.py, then
  gcd/calib_table.py --matrix.
- **Spend.** $12.23: gcdcal 2.36 h ($4.10), gcdcal2 2.35 h ($8.13).

## Low loss re-certified with the merged certifier (2026-11-08)

The Im χ 1e-4 duals at 2λ and 3λ that the old certifier (6478382b) refused now certify with no
correction, using merged master (1a7fb5d9: double-double residuals, adaptive shift gap), in 3–7 s
each on an AWS c8a.16xlarge (`runs/20261108T18360*-x3d-recert-*`):

| Dual | Certified | σ | Error bound | Old error bound |
|---|---:|---:|---:|---:|
| 2λ, k = 1000 | 224.98459268120496 | 9.9e-10 | 2.9e-14 | about 1e-7 |
| 2λ, k = 100 | 239.48224788195944 | 1.1e-10 | 2.9e-14 | 5.8e-8 to 3.0e-7 |
| 3λ, k = 300 | 769.3123473660912 | 7.7e-11 | 3.3e-14 | |
| 3λ, k = 100 | 771.3965155257677 | 7.1e-11 | 3.0e-14 | |

The old refusals were the certifier's binary64 residual (about 1e-7), 60× above σ; the duals had
the right inertia at their original shifts. With double-double residuals the error bound is about
3e-14, a margin of 2,400× to 34,000×. So the low-loss wall for GCD was the certifier. What remains is
GCD's convergence at low loss: these runs stopped at 54–84 iterations and sit 9.7% (2λ) and 12.0%
(3λ) above the tight bounds 205.116295 and 687.163156.
