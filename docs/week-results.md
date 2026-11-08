# Week results: one warm H100, 2026-11-04

One p5.4xlarge (H100 80 GB) ran a job queue for 1.65 h and cost $14.81. Ian
capped this session at about 2 hours, so the full tight 7λ run is deferred.
The session measured what it costs instead. p5.4xlarge had no capacity in
us-east-1, us-east-2, us-west-2 or eu-north-1, so the pod ran in eu-west-2 at
$8.94/h. Every certified number below comes from `certify sparse-ldos` built
on the pod from the committed certifier (source sha256 5ef66954…).

Results:

- **Fast GCD's ε is the cheap lever at 4λ.** In the same 240 s, ε 1e-7
  certifies 27.614351, 0.046% above the full completion-IPM certificate
  27.601784. Both are verified upper bounds. The IPM's primal estimate is
  27.288633, but that iterate has primal infeasibility 4.8e-5, so it is an
  estimate and not a lower bound; no proved bracket exists at 4λ yet. The
  previous best fast-GCD certificate was 27.703616 (+0.37%).
- **Sharper 10λ duals certify only through the correction, pending review.**
  ε 1e-7 reached a GCD value of 55.842 and ε 1e-5 (warm) reached 56.193,
  against the certified 59.632. Both fail the certifier's direct proof. A
  faster correction search in certifier/ certifies them at 56.403 and 56.557;
  that change awaits an independent review (docs/certifier-sharpening.md).
- **7λ tight fits on one H100 at 65 s per iteration.** The projection was
  180 s. It needs `--block 2048` (`--block 4096` runs out of memory in the
  Schur build), and it peaks at 78.8 GB of 80. The full run should cost
  $10–19.
- **A quadratic setup step in the completion IPM is fixed.**
  `chordal.positions()` rebuilt the full key array of E′ on every call. At
  7λ that took 5 minutes of single-threaded setup before the first
  iteration. The fix builds the key array once. With it, 7λ setup takes
  under a minute.

## Fast GCD ε sweep at 4λ

4λ (160 cells, Im χ 1e-2) with `--ls fast --inner newton --batch 15
--batch-mode modes --max-c 600`. Each run had 240 s. Margin 1e-4, κ 1e11, no
correction.

| ε | GCD value | Certified | Above the tight 27.601784 | Shift σ | Proof error |
|---|---:|---:|---:|---:|---:|
| 1e-5 | 27.804974 | 27.807655 | +0.75% | 1.25e-8 | 1.57e-13 |
| 1e-6 | 27.686322 | 27.688991 | +0.32% | 5.01e-9 | 1.56e-13 |
| 1e-7 | 27.611690 | **27.614351** | +0.046% | 1.85e-9 | 1.77e-13 |

The ε 1e-5 run follows the 2026-11-03 Runpod H100 trajectory iteration for
iteration, about 15% slower in wall time (227 s against 195 s to iteration
36). Setup took 14.2 s against 10.8 s, so the p5.4xlarge host CPU is the
slower part. Factorizations are half of each GCD iteration at 4λ (120 of
240 s, about 2,900 of them).

At 4λ the shift shrinks about 2.5× per decade of ε. It stays 10⁴ times the
proof error at ε 1e-7, so ε 1e-8 likely certifies at 4λ too (not run).

## 10λ: ε 1e-7 and 1e-5 duals do not certify

- ε 1e-7, k ≤ 1000, cold: 25 iterations in 2,076 s. GCD value 56.536 at
  iteration 12, 56.077 at 19 and 55.842 at 25. The run was stopped at 25.
  Factorizations took 78% of GCD time (2,250 at 0.69 s).
- The iteration-12 and iteration-19 checkpoints fail in the same way. At each
  congruence weight β, about a dozen binary64 inertia counts find no shift
  that passes. Each β costs 103 s single-threaded on the pod, and after all
  five the certifier starts its correction search. That search ran 30
  minutes without a result on 2026-11-03. Raising the margin to 1e-3 or 1e-2
  does not help, because it moves y_m by only 1%.
- ε 1e-5, warm-started from the ε 1e-7 iteration-25 field: 9 iterations,
  56.359 to 56.193. Its iteration-7 checkpoint fails all five β the same way
  (verbose log in runs/20261104T0345Z-H100-gcdfast-L10-e5-warm-ckpt7/certs/v).
- Mechanism (confidence 0.7): the dual's slack at these ε sits below what a
  binary64 LDLᴴ inertia count can resolve at 10λ. docs/certifier-sharpening.md
  measured binary64 element growth of 1.5e8 at 10λ, about 3e-8 relative.
  The double-double witness only runs after a binary64 count passes. The
  cold ε 1e-4 dual that certified 59.632 had σ = 1.4e-8. Falsifier: a cold
  ε 1e-5 10λ dual that certifies at β = 1/16 would show that the warm start
  or the mid-run iterate is the problem, not ε.
- Refuted 2026-11-04 (docs/certifier-sharpening.md, "Shift selection at
  10λ"). Binary64 and double-double counts agree on these duals: F(y) has
  one negative eigenvalue on null(L), and raising y_nu by about 1% removes
  it. The margin 1e-3 and 1e-2 runs above never produced a log. With a
  faster correction search, ε 1e-7 iteration 25 certifies 56.40340288924479
  and ε 1e-5 warm iteration 7 certifies 56.55681726246573, pending an
  independent review of that change.
- What remains for a sharper 10λ claim: the independent review of the
  correction-search change, or a dual that certifies directly (ε between
  1e-5 and 1e-4 run cold, or a 1% larger y_ν from the converter).
- Done 2026-11-07 (docs/2d-10lambda-2026-11-07.md). The review found the
  correction sound. **56.40340288924479** is now the 10λ claim, certified by
  the `certifier-underflow` build. The corrected dual also certifies with no
  correction. Bundle: ldos-L10-imchi2-gcd-eps1e-7.

## Tight 7λ: timing and memory

Instance: field-sym-L281-imchi2 (281 cells, `--source-row axis`, N = 78,961,
Im χ 1e-2), with placeholder normalization because no dense spec exists at
7λ. The pod ran a 32-thread build of it; the committed instance is the
one-thread rebuild, with its spec (see "Instances and specs"). Flags: `--eps
2e-8 --x0 1000 --s0 1000 --relax leaf --mirror --batch-solves
--inplace-schur`, with completion/ at b995993. That code predates b10b393's
SDPT3 step rules.

- `--block 4096` runs out of memory in the first Schur build. The pool held
  82.3 GB when a 2.6 GB right-hand-side block failed.
- `--block 2048` fits. Symbolic analysis takes 18.9 s (2,680 supernodes per
  block, largest clique 1,189). Iteration 0 takes 86 s, then 65.3 s and
  64.8 s. Peak device memory is 78.8 GB, and host RSS is 8.8 GB.

Mean seconds per phase, iterations 1–2 at 7λ, and the whole 4λ mirror gate:

| Phase | 7λ | 4λ gate |
|---|---:|---:|
| pass_predictor | 14.1 | 1.84 |
| schur_build | 13.4 | 1.80 |
| backoff | 10.7 | 3.38 |
| step_S (CPU Lanczos) | 6.7 | 2.06 |
| pass_corrector | 6.2 | 0.87 |
| pass_rhs | 5.6 | 0.53 |
| chol_schur (in place) | 4.4 | 0.19 |
| step_X | 3.4 | 1.68 |
| residuals | 0.6 | 0.18 |
| total | 65.0 | 13.2 |

GPU utilization, from nvidia-smi sampled every second:

| Window | Mean util | Seconds under 20% util | Peak memory | Mean power |
|---|---:|---:|---:|---:|
| 4λ GCD sweep | 78% | 18% | 58.9 GB | 250 W |
| 4λ completion gate | 48% | 44% | 23.4 GB | 236 W |
| 10λ GCD | 99% | 0% | 80.8 GB | 223 W |
| 7λ setup, before the positions fix | 0% | 100% | 2.2 GB | 120 W |
| 7λ iterations, block 2048 | 66% | 28% | 78.8 GB | 338 W |

The 10λ GCD keeps the GPU busy at a third of its 700 W limit. Its cuDSS
factorizations are latency-bound, not compute-bound. The completion IPM
leaves the GPU idle a quarter to a half of the time. backoff and the CPU
Lanczos dual step are the host-side phases, 27% of the 7λ iteration.

Projection for the full 7λ run (confidence 0.6 within 1.5×): 80–110
iterations (the 4λ mirror gate took 78) at 65–70 s is 1.5–2.1 h. That costs
$10–15 at us-east-1's $6.88/h, or $13–19 at eu-west-2's $8.94/h. The
2026-11-03 projection was 4–5.5 h. Use `--block 1536` or smaller for memory
headroom, because later iterations add refinement passes.

## Instances and specs, 3λ to 10λ

Every field instance in instances/field now has a `certify sparse-ldos` spec.
The new mirror-family instances (`--source-row axis`, Im χ 1e-2) are
field-sym-L121 (3λ), L201 (5λ), L241 (6λ), L281 (7λ, rebuilt), L321 (8λ)
and L401 (10λ, N = 160,801). Specs were also added for the offset-family
field-L1p5 and field-L3. Builds take 1.3–9.8 s and specs 0.8–9.4 s on one
desktop thread with the BLAS pin from cb4a307. The new instances carry the
placeholder normalization (κ = 1100), like field-sym-L161, whose spec
certified the 4λ gate.

Checks: each spec agrees with its instance JSON (pixel count, χ, ρ_vac,
normalization, sense). The 4λ mirror spec, regenerated with today's builder,
differs from the committed one only in the incident field (4e-15 relative,
the thread-count roundoff), and the gate dual certifies 27.747845523957296
against both. The binaries are gitignored; rebuild with
`env/sparse.sh builder/ldos_field.py --L L --source-row axis --imchi 1e-2
--out instances/field --name field-sym-L<40L+1>-imchi2` and check the
sha256s in the JSON.

## 4λ mirror gate

field-sym-L161-imchi2 with the 7λ flags at `--block 4096`: 78 iterations,
1,041 s, stopped on the primal guard. It certifies **27.747845524**
(σ 1.14e-8, proof error 2.56e-13, no correction). The 2026-11-03 run without
`--inplace-schur` certified 27.747845524 in 78 iterations and 1,146 s. The
raw duals agree to 5e-12 relative. The positions fix reproduces iterations 0
and 1 of this gate to 1e-11 in step length.

## Other findings

- builder/ldos_field.py took 1,085 s for the 7λ mirror instance with 32
  BLAS threads on a desktop at load 73. With cb4a307's one-thread pin it
  takes 6.6 s.
- pod/bounds_pod.sh priced p5.4xlarge at $0.00/h. The AWS Pricing API
  returns a Capacity Block entry at $0 before the on-demand $6.88 entry, and
  the script took the first one. The lookup now filters on
  marketoption=OnDemand.

## Tight 7λ result (evening, Runpod H100 SXM)

The full tight 7λ run certifies **43.62300273604818** on field-sym-L281-imchi2
(281 cells, axis family, Im χ 1e-2, ε 2e-8), with no correction. No AWS
region had a p5.4xlarge, so it ran on one Runpod H100 SXM (AP-IN-1, $3.99/h)
for 1.46 h and $5.84.

- **Gate first.** The 4λ mirror gate with the SDPT3 step rules took 53
  iterations and 678 s (78 and 1,041 s before b10b393). It certifies
  27.74784552392282, equal to the earlier certificate to 3e-11.
- **7λ.** `--eps 2e-8 --x0 1000 --s0 1000 --relax leaf --block 1536 --mirror
  --batch-solves --inplace-schur`: 57 iterations, 4,032 s, 70.6 s per
  iteration, 72.3 GB peak, GPU at 100%. It stopped on the primal guard at gap
  5.5e-9 with the dual residual at 3e-13. The last step raised pinf to 0.059,
  so the run's primal estimate (43.080) is not a valid lower value.
- **Certificate.** `certify sparse-ldos` (source 68afc945…) on the desktop in
  27 s: shift σ 6.4e-9, proof error 6.7e-13, y sha256 dbe0b053…, spec sha256
  94c98875….
- **Comparison.** GCD's 43.69 is on the 280-cell offset instance, a different
  problem, so the two numbers do not rank against each other.

Runs: runs/20261104T2132Z-H100-completion-L161m-gate, -completion-L281m-full,
and -metrics (gpu.csv, host.txt).

## Fast GCD on the same 7λ instance (night, Runpod H100 SXM, CA-MTL-1)

Fast GCD certifies **43.425381803699864** on field-sym-L281-imchi2, 0.45% below
the full completion IPM's 43.623002736 on the same instance. Both are verified
upper bounds, so the cheaper method gives the tighter one at 7λ.

- **Run.** `gcd/fast.py 7.025 1e-2 --gpu --ls fast --inner newton --batch 15
  --batch-mode modes --max-c 1500 --eps 1e-7 --ckpt-s 600`. With L = 7.025,
  dolphindes' geometry has 281 cells and the source on the middle row. GCD's
  spec matches the committed one to 5e-14 (incident field) and 5e-15
  (ρ_vac), with identical grid, PML, design and source.
- **Stop.** The run ran out of GPU memory at iteration 61, with 1,022
  constraints. It needed 15.8 GB more on top of 70.7 GB, so a 1,500 cap does
  not fit 80 GB at 7λ. Use `--max-c 900` on one H100.
- **Certificate.** Checkpoint 58 (GCD value 43.408282, 971 constraints)
  certifies 43.425381803699864 with a correction, margin 168. The spec is
  the committed field-sym-L281 spec byte for byte, except for the
  normalization weight κ = 1e11. κ rescales the normalization row and does
  not change the physical bound. At κ = 1100 the correction search fails.
  Checkpoint 49 certifies 43.504301 (margin 26).
- **What it means.** The full method's ε = 2e-8 shift costs at least 0.45% at
  7λ. That is the ε · tr X* term, not a relaxation gap: GCD's subspace bounds
  the same relaxation from above. A smaller ε, or a certifier that needs less
  margin, would tighten the full method. docs/precision-research.md covers
  this.
- **Cost.** Two pods in EUR-NO-2 had PyPI downloads near 0.4 MB/s and were
  replaced: $1.69 and $0.27. The CA-MTL-1 pod ran 0.99 h, $3.98, including
  the 3λ lower bounds and the 1λ bracket and ε sweep on its CPU.
  `DATA_CENTERS` in pod/runpod_pod.sh pins data centers.

Runs: runs/20261105T0008Z-H100-gcdfast-L281-e7-c1500 (and -ckpt49, -ckpt58).

## Smaller ε (early morning, Runpod H100 SXM, AP-JP-1)

The completion IPM at ε 1e-10 certifies **43.083377448529426** on
field-sym-L281-imchi2. That is 1.24% below the ε 2e-8 run's 43.623 and 0.79%
below fast GCD's 43.4254 on the same instance. The same ε certifies 4λ at
Im χ 1e-4 for the first time.

| Instance | ε | Certified | Correction | Shift σ | Proof error | Margin |
|---|---:|---:|---|---:|---:|---:|
| field-sym-L161-imchi4 (4λ, low loss) | 1e-10 | 1178.0370650768444 | none | 3.5e-11 | 5.4e-12 | 6.5 |
| field-sym-L161-imchi4 (4λ, low loss) | 3e-11 | **1172.6881873190742** | none | 1.2e-11 | 5.4e-12 | 2.2 |
| field-sym-L281-imchi2 (7λ) | 1e-10 | **43.083377448529426** | +1.4e-4 | 7.5e-13 | 6.1e-13 | 1.2 |

- **Runs.** Same flags as the earlier runs, with only ε changed. The 4λ runs
  took 72 and 74 iterations, 837 s and 905 s, and stopped on
  `schur_not_pd` at gap 5e-5 and 1.1e-5. The 7λ run took 58 iterations and
  4,267 s, and stopped on the primal guard at gap 1.2e-7. Every final primal
  is infeasible (pinf 1.8, 6.0 and 0.0088), so no run gives a valid lower
  value.
- **What ε costs at 4λ low loss.** The two certified values differ by 5.35
  for Δε 7e-11. A straight line through them reaches 1170.40 at ε = 0, close
  to the uncertified ε 1e-12 dual of 1170.47. On that line ε 3e-11 costs
  0.19% and ε 1e-10 costs 0.65%. The precision plan predicted 0.3% at ε
  1e-10, so the cost is about 2× the prediction.
- **Where the floor is.** The proof error stays at 5.4e-12, the binary64
  assembly error of the saddle matrix. ε 3e-11 clears it by 2.2×. ε near
  1.5e-11 is the smallest that can certify at 4λ without a sharper sparse
  assembly.
- **Certifier.** All three certificates come from the `certifier-underflow`
  branch build (source 4278f5f1…), run on the pod. Spec sha256 matches the
  committed specs (94c98875… and 92dce563…).
- **Cost.** One pod, 2.03 h, $8.11.

Runs: runs/20261105T0148Z-H100-completion-ll161m-eps1e-10, -ll161m-eps3e-11,
-L281m-eps1e-10, and -metrics.

## 10λ, night of 2026-11-07 (Runpod H200, US-GA-2)

docs/2d-10lambda-2026-11-07.md has the details.

- **56.40340288924479 is the 10λ claim.** An independent review found the
  correction search sound. The branch `certifier-underflow` build reproduces
  it, and the corrected dual also certifies with no correction. verify2
  refuses it: its error bound is 3× its shift. Bundle:
  ldos-L10-imchi2-gcd-eps1e-7.
- **The tight completion IPM ran at 10λ, and its dual does not certify.**
  field-sym-L401 at ε 1e-10 with `--schur-ooc` took 65 iterations and
  16,500 s, as predicted, at 255 s per iteration. F(y) has one eigenvalue
  between −1e-8 and −3e-9 on null(L), and raising y_ν does not move it. The
  uncertified dual value is 55.519. A rerun at ε 1e-8 on 2026-11-08 ($23.74)
  was stopped at iteration 47: its late duals show the same eigenvalue,
  larger (−3e-8 to −1e-8). So ε is not the lever; the mirror averaging of U
  is the leading suspect.
- **Fast GCD certifies 56.296378626336996 on the same 401-cell instance.**
  That took one hour at ε 1e-7 with k ≤ 600, through the correction. It is the
  only certified bound on field-sym-L401. The tight dual's uncertified 55.519
  sits 1.4% below it.
- The H200 pod ran 6.38 h for $33.83. The 14λ probe for docs/cost-to-frontier.md
  did not run: a Runpod B200 pod has 283 GB of RAM, and the probe needs about
  515 GB.

## Next

1. **Precision and Schur accuracy.** docs/precision-research.md.
2. **Sharper 10λ claim.** Done 2026-11-07: 56.403 (ε 1e-7) is claimed after
   an independent review (docs/2d-10lambda-2026-11-07.md).
3. **Fast GCD at ε 1e-7 for every size.** It cost nothing extra at 4λ and
   closed most of the gap to the tight bound. The completion IPM at ε 1e-10
   now beats it at 7λ (43.083 against 43.425) for about twice GCD's GPU
   time. At 10λ (2026-11-07) only GCD certifies, at 56.296; the tight dual fails at ε 1e-10 and 1e-8 alike (docs/2d-10lambda-2026-11-07.md).
4. **Completion IPM speed.** backoff (10.7 s) and the CPU Lanczos dual step
   (6.7 s) are 27% of a 7λ iteration, and the GPU idles 28% of the time.
   `--batch-factors` and `--device-lanczos` exist but were never timed on an
   H100.

Launch notes: p5.4xlarge had no capacity in us-east-1, us-east-2, us-west-2
or eu-north-1 on 2026-11-04; eu-west-2 had it at $8.94/h
(`AWS_REGION=eu-west-2 CAP_USD=300 pod/bounds_pod.sh up p5.4xlarge TTL`).
On the pod, the certifier factors on one thread by design, so a 10λ proof
takes several minutes. Never `pkill -f` a pattern that appears in your own
ssh command; use `pkill -x certify` or a `[f]ast.py` style pattern. The
session's queue runner, job generator, checkpoint certifier, spec scripts
and phase table are in runs/20261104T0345Z-H100-metrics/scripts/.

## Runs and spend

- runs/20261104T0345Z-H100-gcdfast-L4-e{5,6,7}-k600,
  -gcdfast-L10-e7-k1000 (and -ckpt12, -ckpt19), -gcdfast-L10-e5-warm (and
  -ckpt7), -completion-L161m-gate, -completion-L161m-fixcheck,
  -completion-L281m-time4 (out of memory), -completion-L281m-b2048-time3,
  and -metrics (gpu.csv, host.txt, runner.log, setup logs).
- Pod slot `week`, i-06e266599d6a337e5, eu-west-2, 03:38–05:17Z, 1.65 h,
  $14.81. The ledger pod total is $207.22 of the $300 cap.
