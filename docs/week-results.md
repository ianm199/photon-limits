# Week results: one warm H100, 2026-11-04

One p5.4xlarge (H100 80 GB) ran a job queue for 1.65 h and cost $14.81. Ian
capped this session at about 2 hours, so the full tight 7λ run is deferred.
The session measured what it costs instead. p5.4xlarge had no capacity in
us-east-1, us-east-2, us-west-2 or eu-north-1, so the pod ran in eu-west-2 at
$8.94/h. Every certified number below comes from `certify sparse-ldos` built
on the pod from the committed certifier (source sha256 5ef66954…).

Results:

- **Fast GCD's ε is the cheap lever at 4λ.** In the same 240 s, ε 1e-7
  certifies 27.614351, 0.046% above the tight certificate 27.601784. The
  previous best fast-GCD certificate was 27.703616 (+0.37%).
- **No sharper 10λ value is certified.** ε 1e-7 reached a GCD value of 55.842
  and ε 1e-5 (warm) reached 56.193, against the certified 59.632. Neither
  dual passes the certifier's binary64 inertia count. The 10λ section
  explains why.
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
- What would unlock a sharper 10λ: a shift search whose inertia count runs in
  double-double, or ε between 1e-5 and 1e-4 run cold. This is a certifier
  change, so it belongs to whoever owns certifier/.

## Tight 7λ: timing and memory

Instance: field-sym-L281-imchi2 (281 cells, `--source-row axis`, N = 78,961,
Im χ 1e-2), with placeholder normalization because no dense spec exists at
7λ. It needs `ldos_field_spec.py` before a run can certify. Flags: `--eps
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
headroom, because later iterations add refinement passes. Build the
certifiable 7λ spec first.

## 4λ mirror gate

field-sym-L161-imchi2 with the 7λ flags at `--block 4096`: 78 iterations,
1,041 s, stopped on the primal guard. It certifies **27.747845524**
(σ 1.14e-8, proof error 2.56e-13, no correction). The 2026-11-03 run without
`--inplace-schur` certified 27.747845524 in 78 iterations and 1,146 s. The
raw duals agree to 5e-12 relative. The positions fix reproduces iterations 0
and 1 of this gate to 1e-11 in step length.

## Other findings

- builder/ldos_field.py took 1,085 s on about 15 desktop cores for the 7λ
  mirror instance, against 2.3 s at 4λ. That is far worse than its N
  scaling. It needs the same kind of profiling as positions().
- pod/bounds_pod.sh priced p5.4xlarge at $0.00/h. The AWS Pricing API
  returns a Capacity Block entry at $0 before the on-demand $6.88 entry, and
  the script took the first one. The lookup now filters on
  marketoption=OnDemand.

## Runs and spend

- runs/20261104T0345Z-H100-gcdfast-L4-e{5,6,7}-k600,
  -gcdfast-L10-e7-k1000 (and -ckpt12, -ckpt19), -gcdfast-L10-e5-warm (and
  -ckpt7), -completion-L161m-gate, -completion-L161m-fixcheck,
  -completion-L281m-time4 (out of memory), -completion-L281m-b2048-time3,
  and -metrics (gpu.csv, host.txt, runner.log, setup logs).
- Pod slot `week`, i-06e266599d6a337e5, eu-west-2, 03:38–05:17Z, 1.65 h,
  $14.81. The ledger pod total is $207.22 of the $300 cap.
