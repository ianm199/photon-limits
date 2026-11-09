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

## Low loss at Princeton's sizes and beyond (2026-11-08)

Fast GCD (gcd/fast.py on one H100, no ε shift) certifies the Im χ 1e-4 LDOS bound at 3λ to 7λ.
Each run took 10 to 62 minutes and cost $0.68 to $4.11. At 3λ the certificate is 696.744, 1.39%
above the tight 687.163. Stock GCD on Nov 3 sat 12% above. At 4λ to 6λ the certificates sit 5% to 10%
below Princeton's Fig. 2a readings. 7λ, at 78,400 pixels, is 1.36× Princeton's largest published
case. 10λ does not certify at ε 0 or ε 1e-7, and the proof error is not what stops it (see "10λ").

Every value below comes from `certify sparse-ldos` built on the pod from certifier d5b92407, which
contains merged master 1a7fb5d9 (source sha256 82cb6753…, the same as the merged-master bundles).
The instances are the `offset` family (40L × 40L pixels). The 4λ tight value 1172.688 is on the
`axis` family (161 × 161 pixels), so it does not rank against these.

| L | Pixels | Cap k | GCD iterations | Wall | $ | Certified | σ | Error bound | σ / error | Correction | Princeton Fig. 2a | Tight |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 3λ | 14,400 | 1,500 | 81 | 610 s | 0.68 | 696.7444210499181 | 9.4e-14 | 7.0e-14 | 1.35 | yes, +0.022 | 782 ± 15 | 687.163 (ours +1.39%) |
| 4λ | 25,600 | 1,500 | 106 | 1,525 s | 1.69 | 1170.0161578148466 | 1.9e-13 | 1.6e-13 | 1.21 | yes, +0.063 | 1,300 ± 40 | none on this family |
| 5λ | 40,000 | 1,500 | 88 | 2,128 s | 2.36 | 1609.451994898406 | 1.3e-11 | 1.5e-13 | 89 | no | 1,720 ± 60 | none |
| 6λ | 57,600 | 1,500 | 68 | 2,496 s | 2.77 | 2023.5137483872407 | 6.0e-12 | 2.1e-13 | 29 | no | 2,140 ± 80 | none |
| 7λ | 78,400 | 1,000 | 63 | 3,704 s | 4.11 | 2395.670155382079 | 3.0e-12 | 5.5e-13 | 5.4 | no | none | none |
| 10λ, ε 0 | 160,000 | 600 | 53 | 6,112 s | 6.77 | refused (GCD value 3376.615) | | | | 16 steps, no proof | none | none |
| 10λ, ε 1e-7, warm | 160,000 | 600 | 14 | 1,315 s, stopped | 1.46 | refused (GCD value 3404.883) | | | | 16 steps, no proof | none | none |

- **Settings.** `--gpu --ls fast --inner newton --batch 15 --batch-mode modes`, ε 0, a wall-time
  limit per run, checkpoints every 150 to 1,200 s. Wall is the solve's wall time, setup included.
  Dollars are wall time at $3.99/hr. Each dual was converted with gcd/make_spec_and_y.py at κ 1e11
  and y_m margin 1e-6, then again at 1e-4. The table shows the lower certificate. σ and the
  error bound belong to the proven shift.
- **The runs did not converge.** Every run stopped at its time limit with the value still falling.
  The last 10 iterations lowered it 0.39% at 6λ and 0.30% at 7λ. The 3λ run reached +1.39% over the tight bound in
  10 minutes. Longer runs would tighten every row, most at 6λ and 7λ.
- **Princeton's readings sit above ours at every size.** The gaps are −10.9%, −10.0%, −6.4% and
  −5.4% at 3λ to 6λ. Our tight bounds at 2λ and 3λ also sit 13% and 12% below the readings. So
  most of the gap is between the two instances, as at 1λ (`docs/results-register.md`, H3). It
  does not mean our GCD is tighter than theirs.
- **3λ and 4λ certify through the correction; 5λ to 7λ do not need it.** At 3λ and 4λ the raw duals
  have one negative pivot above the limit at the smallest shift (41,601 against 41,600 at 3λ).
  The correction raises y_ν by t = 2.2e-13 relative, which costs 0.022 at 3λ and 0.063 at 4λ, or
  3e-5 and 5e-5 of the bound. The 5λ to 7λ duals prove directly. The y_m margin 1e-4 changes σ
  very little, because σ is set by the shift grid, and it costs 1e-4 of the bound.
- **6λ first ran out of GPU memory.** The penalty-vector Hessian in gcd/fast_gpu.py formed one
  n × (k · m) block, with m the number of penalty vectors. At 6λ, k = 937 and m about 17, that block
  needed 15 GB on top of 72 GB, and the run died at iteration 56 after 1,915 s ($2.12). The same
  failure stopped the 7λ k = 1,500 run of Nov 5 at 1,022 constraints. fast_gpu.py now sends the
  penalty vectors through in groups under `GCD_PEN_CHUNK_GB` (2 GB). The arithmetic is unchanged:
  the rerun matches the failed run to 10 digits at iteration 1 and drifts 0.05% by iteration 6, the
  same drift two stock runs show against each other.

### The proof error grows with size

The error bound has two terms. The assembly error stays at 2.6e-14 to 5.8e-14 from 3λ to 7λ. The
double-double residual of the shifted factorization grows from 4.3e-14 (3λ) to 1.1e-13 (4λ),
8.7e-14 (5λ), 1.7e-13 (6λ) and 5.1e-13 (7λ). A least-squares fit of the error bound of each size's
best certificate gives

    error bound ≈ 5.5e-13 × (N / 78,400)^1.03.

The prediction before 7λ, from 3λ to 6λ, was 2.5e-13; 7λ came in at 5.5e-13. The fit predicted
8.1e-13 at 10λ, and the 10λ checkpoints measured 7.9e-14 of assembly error with no residual,
because no shift passed the count.

σ is the other side. It is the largest shift on the certifier's grid at which the inertia count
still passes, so it measures how close the dual sits to the PSD wall. For the final duals it fell
from 1.3e-11 (5λ) to 6.0e-12 (6λ) and 3.0e-12 (7λ), and σ / error fell from 89 to 29 to 5.4.

**Where the error reaches σ.** If σ stays at 3e-12, the fit reaches it at about 400,000 pixels,
about 16λ. If σ keeps halving per λ as from 5λ to 7λ, the two meet near 9λ, and from there the
correction carries the proof: at 3λ and 4λ it cost 3e-5 to 5e-5 of the bound for t three to four
times the error bound. Confidence 0.4 in the 16λ figure, because σ depends on where each run
stops. Falsifier: a converged 7λ or 8λ dual with σ / error below 1 that the correction cannot fix.

### 10λ

Every 10λ dual is refused the same way, and the proof error is not the reason. The ε 0 run reached a
GCD value of 3376.615 in 53 iterations. Its checkpoints at iterations 17, 28, 36 and 46, its final
field and its best field were each tried at y_m margin 1e-6 and 1e-4. All 12 attempts ended with "no
shift proved F(y′) positive definite on null(L) after 16 corrections", in about 350 s each.

- **What fails.** At the smallest grid shift (3.65e-16) the double-double count has 234,246
  negative pivots. The limit is 234,240, the rows of L. So F(y) has six negative eigenvalues on
  null(L). The 3λ and 4λ duals had one extra pivot, and a y_ν raise of about 2e-13 fixed it. At
  10λ the 16 correction steps raise y_ν by up to about 2e10 times its value without a proof.
- **The count does not move with the dual.** It is 234,246 at all six fields, at both margins, and
  at ε 1e-7. The ε 1e-7 run started from the ε 0 best field, so GCD kept A(d) − 1e-7 I positive
  definite. It reached 3404.883 (+0.84%) in 14 iterations, and its iteration-9 checkpoint was
  refused with the same count. I stopped it there.
- **The proof error stayed small.** The assembly error was 7.9e-14. No residual was computed,
  because no shift passed the count. The fit put the full error at 8.1e-13. Both sit far below the
  3.0e-12 shift that proved 7λ.
- **My prediction was wrong.** Before 10λ I gave 0.5 to a raw failure that the correction would then
  fix for under 0.1%. The correction could not fix it.
- **Mechanism, not tested.** Hypothesis (confidence 0.5): the six negative directions do not run
  through s, so the y_ν raise cannot reach them. They would then come from the gap between
  dolphindes' instance, which GCD keeps feasible, and the certifier's spec. The tight 10λ IPM dual
  at Im χ 1e-2 failed the same way with one such eigenvalue (docs/2d-10lambda-2026-11-07.md, "The
  tight 10λ dual does not certify"). Falsifier: a binary64 count at negative shifts that puts the
  six eigenvalues below −1e-7 of the scale, which a larger ε would then clear. A second falsifier:
  the same y proved positive definite against dolphindes' own operator.

**The wall.** The first size that does not certify is 10λ (160,000 pixels). Its wall is the
dual's feasibility on the certifier's instance. The proof error does not set it: through 7λ the
error grows about as N, and on the fit it reaches the 3e-12 shift near 16λ. No ε that clears the
10λ obstruction is known; 1e-7 does not, and at stock-GCD rates (+58% to +90% for ε 1e-5 at 2λ
and 3λ) ε 1e-6 would cost about 6% to 9%.

### Files

- gcd/lowloss_seq.sh, gcd/lowloss_job.sh and gcd/lowloss_cert.sh run the queue on the pod and
  certify each checkpoint and the final and best fields. gcd/gpu_setup.sh now also builds the
  certifier on the pod.
- Runs: runs/20261108T1857Z-h100-gcdlow-* (L6-k1500-oom is the run that ran out of memory).
  Certificates are in each run's certs/ and certs.jsonl. Predictions written before each run:
  runs/20261108T1857Z-h100-gcdlow-plan/predictions.jsonl.
- Bundle: bundles/ldos-L7-imchi4-gcd, built and recorded on the pod (certify check only, 121 s;
  see the next item). Its spec and y are blobs in bundles/dist/blobs.
- **verify2 refuses every low-loss GCD dual it was given.** `verify2/sparse_ldos.py --residual dd
  --delay-tol 1e-8` bounds the residual at 5.5e-8 against σ 9.3e-11 at 3λ, 9.5e-7 against
  7.3e-11 at 5λ, and 1.3e-5 against 9.1e-12 at 7λ. Its factor growth is 7e7 to 3e8. With its
  default `--delay-tol 1e-5` it moved 4,081 nodes of the 7λ factor to the end and did not finish in
  40 minutes. These rows stay CERTIFIED-1.
- Spend: $22.77 of the $45 budget. One Runpod H100 SXM (slot gcdlow, $3.99/hr), 5.69 h from
  18:49Z to 00:30Z, ledger line 2026-11-09T00:30Z. The solves above took $21.96 of it, including
  $2.12 for the 6λ run that ran out of memory. Setup, certificates, verify2 and the bundle took the
  rest. The pod is down.

### 10λ, resolved (2026-11-09)

docs/10lambda-negative-eigs-2026-11-09.md tests the hypothesis above. It holds: dolphindes' Ginv
differs from the certifier's spec operator by 3.9e-6 of max|A|, because dolphindes grades its PML
to ln R = −30 with periodic edges, while gcd/make_spec_and_y.py uses R = 1e-8. GCD's dual is
feasible on dolphindes' operator and has six eigenvalues near −1e-8 on the spec's. The deeper
cause is that the R = 1e-8 spec operator is not passive at this loss: its passivity form, which is
the P-part of the identity direction, has six negative eigenvalues at Im χ 1e-4. So a y_ν raise
pushes exactly those directions down, and GCD cannot even start on that operator. With
ln R = −30 the passivity form is positive definite. The first falsifier above (a larger ε) was
never the way out.

**10λ low loss now certifies: 3376.6701341388608** on the offset instance with the PML graded to
ln R −30 (bundles/ldos-L10-imchi4-gcd-lnR30). fast.py `--operator spec` with PML_LNR −30 runs GCD on
the spec's own operator. A 2,400 s warm start from the ε 0 run's best field (one H100, $4.84 with
setup) reached a best GCD value of 3371.95; its final field certifies at y_m margin 1e-4 with no
correction (σ 3.12e-12, error 8.9e-13). The 3λ to 7λ rows of the 2026-11-08 table are on the R = 1e-8
grading. "Low loss on the ln R −30 spec" below repeats them on this one.

### Low loss on the ln R −30 spec (2026-11-09)

The 3λ to 7λ rows above ran GCD on dolphindes' operator (PML ln R −30) and certified against a spec
at R = 1e-8. "10λ, resolved" shows those two operators differ. These runs repeat 3λ to 7λ with
`--operator spec` and `PML_LNR=-30`, so GCD and the certifier use one operator. All five sizes
certify. The R = 1e-8 values come from the table above.

| L | Pixels | Cap k | Best iteration | Wall | $ | Certified | y_m margin | σ | Error bound | Correction | R = 1e-8 | Difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| 3λ | 14,400 | 1,500 | 82 | 602 s | 0.67 | 695.6814086976296 | 1e-6 | 1.9e-13 | 2.7e-14 | no | 696.7444 | −0.15% |
| 4λ | 25,600 | 1,500 | 106 | 1,512 s | 1.68 | 1167.924622123379 | 1e-6 | 1.9e-13 | 1.7e-13 | no | 1170.0162 | −0.18% |
| 5λ | 40,000 | 1,500 | 85 | 2,116 s | 2.34 | 1610.4143785681406 | 1e-6 | 2.0e-13 | 1.5e-13 | yes, +0.00025 | 1609.4520 | +0.06% |
| 6λ | 57,600 | 1,500 | 67 | 2,447 s | 2.71 | 2019.8431036708296 | 1e-6 | 9.7e-14 | 9.5e-14 | no | 2023.5137 | −0.18% |
| 7λ | 78,400 | 1,000 | 59 | 3,654 s | 4.05 | 2395.1990239306957 | 1e-4 | 6.2e-12 | 3.0e-13 | no | 2395.6702 | −0.02% |

- **Settings.** The same as the R = 1e-8 runs (`--gpu --ls fast --inner newton --batch 15
  --batch-mode modes`, ε 0) plus `--operator spec`, and time limits of 600, 1,500, 2,100, 2,400 and
  3,600 s. Every size ran from a cold start. The table shows the lowest certificate of each size, from
  its best or final field. Wall is the solve's wall time and dollars are wall time at $3.99/hr.
- **Prediction.** Before 5λ, 6λ and 7λ I wrote that each value would land within 1% of its
  R = 1e-8 value: 1609, 2024 and 2396. The certificates are 1610.41, 2019.84 and 2395.20. I had
  already seen the 3λ and 4λ GCD values when I wrote the prediction, so those two are not blind.
- **The two PML gradings give the same bound to 0.2%.** The five differences are −0.15%, −0.18%,
  +0.06%, −0.18% and −0.02%. Every run stopped at its time limit with the value still falling, so
  part of each difference is where the run stopped: the R = 1e-8 runs lowered their value 0.3% to 0.4%
  over their last 10 iterations at 6λ and 7λ. Confidence 0.85 that the grading moves the converged
  bound by less than 0.5%. Falsifier: two runs on the two gradings, each converged to under 0.05%,
  that differ by more.
- **Checkers.** The certifier certifies all five. verify2 `--residual dd` refuses 3λ and 4λ. Its
  residual bound is 3.2e-9 against σ 1.3e-12 at 3λ, and 1.9e-7 against σ 8.8e-13 at 4λ with
  `--delay-tol 1e-8` (4.1e-7 at the default, after 28 minutes). The inertia count passes in both, so
  the residual bound alone is what refuses (runs/20261109T1245Z-h100-gcdlow-lnR30-checks/v2).
  I did not run verify2 on 5λ to 7λ. These rows stay CERTIFIED-1.
- **GCD optimizes the certifier's operator.** gcd/spec_operator_check.py compares the operator that
  `--operator spec` hands to GCD with the spec's own. The largest entry difference is 1.8e-16 to
  2.7e-16 of the largest entry at 3λ to 7λ, the incident-field difference is 3e-15 to 2e-14, and the
  passivity form has no negative eigenvalue at shift 0
  (runs/20261109T1245Z-h100-gcdlow-lnR30-checks/chk).
- **The y_m margin decides the certifier's time.** At margin 1e-6 the 3λ, 4λ and 6λ duals prove
  with no correction in 26 s to 199 s. The 5λ dual needs the correction, and its proof took
  1,671 s; the job script's 1,500 s limit cut off the first attempt. The same 5λ field certifies at
  margin 1e-4 in 68 s with no correction, at 1610.5735, which costs 1e-4 of the bound. At 7λ I
  report the margin 1e-4 certificate (2395.1990 from the best field, 2396.6213 from the final field).
- **The certifier's spec follows `PML_LNR`.** gcd/make_spec_and_y.py builds the spec at R = 1e-8
  unless `PML_LNR=-30` is set. A certificate made without it proves the dual on the wrong spec and
  looks normal. gcd/regen.sh sets it, and the hashes of the spec and y it regenerates must match the
  certificate's recorded inputs.
- **Bundles.** bundles/ldos-L{3,4,5,6,7}-imchi4-gcd-lnR30, each with the certifier check and the
  certificate's recorded value. Runs: runs/20261109T1245Z-h100-gcdlow-L{3,4,5,6}-lnR30-k1500 and
  runs/20261109T1245Z-h100-gcdlow-L7-lnR30-k1000.
- **Files and spend.** gcd/lowloss_cert_par.sh certifies each checkpoint, and then the final and
  best fields, at both margins side by side. gcd/lowloss_cert.sh does them one at a time, and a
  proof that needs the correction held up the rest at 5λ and 6λ. Spend: $14.10. One Runpod H100 SXM
  (slot gcdlnr, $3.99/hr), 3.52 h from 12:19Z to 15:51Z, ledger line 2026-11-09T15:51Z. The five
  solves took $11.45 of it. The 7λ margin 1e-6 proofs of the final and best fields ran about 25 minutes
  and gave no result before I stopped them to take the pod down. The 7λ checkpoint at iteration 25
  timed out at 3,000 s at that margin.
