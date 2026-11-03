# G3: does a faster GPU speed up cuLoRADS?

Question: does a faster GPU speed up cuLoRADS on our problems, and does memory bandwidth or fp64
throughput limit it?

Short answer:

- On the 801 x 801 problems (G1, G4 at 0.5 lambda), no. The L40S is 1.3x faster than the L4 and costs 2.3x
  more per hour, so a solve costs 1.7x more. Neither bandwidth nor fp64 limits these runs.
- On the 3201 x 3201 problem (`g1-modeconv-120x192`, the G5a size), yes. The L40S runs 2.5x faster than the L4
  at 7% lower cost per iteration. The A10G runs 1.26x faster at the same cost per iteration.
- The three cards cannot separate bandwidth from fp64. Their ratios move together (see below).

## Setup

- Instance `g1-modeconv-60x96.dat-s` (sha256 `478da787...`), `cuLoRADS-1.1.0 --phase2Tol 1e-10`, the same arguments
  as the G2 L4 run. Every dual is rescaled by 1/1000 and certified with `certifier/bin/certify`
  (`archive/culorads/g2a/certify_run.py`).
- Instance `g1-modeconv-120x192.dat-s` (n = 3201, 781 MB), `--phase2Tol 1e-7 --timeSecLimit 300`. These runs
  measure speed only. The solver stops early, so they have no bound and no certificate.
- `nvidia-smi --query-gpu=utilization.gpu,utilization.memory,memory.used,power.draw,clocks.sm -l 2` ran next to
  each solve (`archive/culorads/g3/run_sampled.sh`, `gpu-util-mem.csv` in each run folder). `utilization.gpu` is the percent of time
  a kernel was running. `utilization.memory` is the percent of time the memory interface was reading or writing.
  Both are time fractions and say nothing about how much of peak throughput a kernel reached.
- Pods: L4 on g6.xlarge ($0.8048/h, EPYC 7R13), L40S on g6e.xlarge ($1.861/h, EPYC 7R13), A10G on g5.xlarge
  ($1.006/h, EPYC 7R32). Each has 4 vCPUs. g6e.xlarge had no capacity in any us-east-1 zone, so the L40S pods ran in
  us-east-2.

Hardware ratios against the L4 (published datasheet numbers, not measured here):

| GPU | Bandwidth | vs L4 | fp64 | vs L4 | L2 cache | $/h | $/h vs L4 |
|---|---|---|---|---|---|---|---|
| L4 | 300 GB/s | 1.00 | 0.47 TFLOPS | 1.00 | 48 MB | 0.8048 | 1.00 |
| L40S | 864 GB/s | 2.88 | 1.43 TFLOPS | 3.04 | 96 MB | 1.861 | 2.31 |
| A10G | 600 GB/s | 2.00 | 0.98 TFLOPS | 2.09 | 6 MB | 1.006 | 1.25 |

The bandwidth ratio and the fp64 ratio differ by 6% or less on both comparisons. No speedup measured on these
three cards can tell which one limits the solver.

## n = 801: G1, phase2Tol 1e-10

One row per GPU. Ranges cover all runs on that GPU. Cost is wall time x instance price. It leaves out
the 10 to 15 minutes of boot, install and upload per pod (about $0.03 to $0.05).

| GPU | Runs | Solver time | Inner iterations | us per inner iteration | GPU util | Memory util | Power | Cost per solve |
|---|---|---|---|---|---|---|---|---|
| L4 | 3 | 361, 378, 438 s (mean 392) | 0.87M to 1.32M | 273 to 442 | 81 to 82% | 14 to 20% (2 runs) | 55 to 60 W | $0.085 to $0.103 (mean $0.092) |
| L40S | 2 | 257, 332 s (mean 294) | 1.01M to 1.21M | 254 to 275 | 72 to 74% | 2.1 to 2.2% | 106 to 110 W | $0.142 to $0.181 (mean $0.161) |
| A10G | 2 | 393, 450 s (mean 421) | 0.54M to 0.79M | 571 to 730 | 78 to 79% | 14.6 to 14.7% | 118 W | $0.116 to $0.132 (mean $0.124) |

One of the three L4 runs (437.9 s) stopped with "Problem Solved" at objective 0.3967 while the true value is 0.9786.
Its certified bound is 0.99157. The time column includes that run.

Findings:

- L40S time is 0.75x the L4 mean. The hardware ratios are 2.9x and 3.0x. The ranges do not overlap.
- A10G time is 1.07x the L4 mean. The ranges overlap, so the A10G is not faster.
- Time per inner iteration moves with the trajectory. The L4 alone spans 273 to 442 us across three identical commands,
  so a 25% difference between GPUs in this column does not resolve. Compare total time.
- Memory interface busy time is 2% on the L40S and 14 to 20% on the L4 and A10G. None is near saturation.
- `top -H` on the L40S pod showed the solver's main thread at 70 to 77% CPU and a second thread at 30%. One sample, 12 s long.

Certified bounds. The CSDP reference is 0.978645.

| Run | Raw c.y | Delta | Certified | vs L4 run C (0.9786656) |
|---|---|---|---|---|
| L4 run C (G2) | 0.97864405 | 9.0e-9 | 0.9786656 | 0 |
| L4 repeat 2 | 0.97864408 | 3.0e-8 | 0.9787150 | +4.9e-5 |
| L40S 1 | 0.97864405 | 8.1e-9 | 0.9786635 | -2.1e-6 |
| L40S 2 | 0.97864429 | 1.7e-8 | 0.9786835 | +1.8e-5 |
| A10G 1 | 0.97864433 | 1.3e-8 | 0.9786758 | +1.0e-5 |
| A10G 2 | 0.97864405 | 1.5e-8 | 0.9786802 | +1.5e-5 |

The raw dual objectives match to 3e-7 on every GPU. Of the five other certified runs, four lie within 2e-5 of the L4 run C value and one (L4 repeat 2) lies 4.9e-5 away. The third L4 repeat (false convergence, certified 0.99157) is left out. The spread comes from delta, the dual's infeasibility. R = 2300 multiplies it,
and delta changes from run to run (0.8e-8 to 3.0e-8). Run-to-run noise on one GPU is as large as the difference between
GPUs. The solver is not deterministic: the same command gave 0.87M to 1.32M inner iterations on the L4.

## n = 3201: g1-modeconv-120x192, 300 s speed test

The first log table follows the same trajectory on every GPU. The table compares the slope of log time over inner
iterations 4400 to 7700 (rows 9 to 13 of the first table).

| GPU | ms per inner iteration | Speedup vs L4 | Fraction of bandwidth ratio | Fraction of fp64 ratio | GPU util | Memory util | Power | Peak memory | $ per 1000 iterations |
|---|---|---|---|---|---|---|---|---|---|
| L4 | 25.8 | 1.00 | | | 96% | 46% | 70 W (cap 72 W) | 1858 MiB | $0.0058 |
| L40S | 10.3 | 2.50 | 0.87 | 0.82 | 96% | 30% | 188 W (cap 350 W) | 2059 MiB | $0.0053 |
| A10G | 20.5 | 1.26 | 0.63 | 0.60 | 88% | 28% | 165 W (cap 300 W) | 2027 MiB | $0.0057 |

One run per GPU, so the run-to-run spread is unmeasured. At n = 801 the spread on one GPU was 25%.

Findings:

- Speed now follows the hardware. The L40S gets 2.5x of a 2.9x to 3.0x ratio. The A10G gets 1.26x of 2.0x to 2.1x.
- The L4 runs at its 72 W power cap. The memory interface is busy 46% of the time on the L4 and 28 to 30% on the
  other two. If bandwidth were the only limit and traffic per iteration were equal, the L40S would show 46% x 2.5 / 2.88
  = 40% and the A10G 46% x 1.26 / 2.0 = 29%. The A10G matches. The L40S reads 10 points lower. The
  samples do not settle which resource limits.
- Per-iteration time grows from 0.27 to 0.44 ms (n = 801, whole run) to 25.8 ms (n = 3201, first table). Part of that
  gap is the table (the first logged table of the G1 L4 run shows 3.1 ms per inner iteration, ten times its whole-run average).
  The rest is size.

## What the data says about the limit

| Claim | Confidence | What would falsify it |
|---|---|---|
| At n = 801 neither DRAM bandwidth nor fp64 throughput limits cuLoRADS. | 85% | An Nsight Compute profile of steady-state kernels showing more than 60% of peak DRAM throughput or fp64 pipe utilization. |
| At n = 801 the limit is per-kernel latency and host-side work (many small dependent kernels, one busy host thread). | 55% | A timeline showing less than 30% of the iteration spent in launch gaps and host code, or a faster-clocked host CPU giving no speedup. |
| At n = 3201 the solver is limited by GPU throughput, not latency. | 80% | A third, faster card (A100 or H100 class) giving less than 1.5x over the L40S. |
| Bandwidth and fp64 cannot be separated with the L4, L40S and A10G. | 95% | None needed: the ratios are 2.88 vs 3.04 and 2.00 vs 2.09. |

To split bandwidth from fp64 we need either per-kernel counters or a card whose ratios differ. An A100 has 1555 GB/s and 9.7 TFLOPS fp64:
5.2x bandwidth and 20x fp64 against the L4. A speedup near 5x points to bandwidth, a speedup near 20x to fp64.
A V100-class card is cheaper but harder to get. Nsight Compute works on the pods (`/usr/local/cuda-13.2/bin/ncu`,
`--launch-count 30` profiled the first 30 kernels). With `--launch-skip` 4000 to 2,000,000 it hung (three times) or exited 1 (once) in four attempts, so the steady-state kernels remain unprofiled.

## Recommendation

- G4 and other n = 801 runs: stay on g6.xlarge (L4). A solve costs about $0.09 against $0.16 on the L40S. Time per
  solve is 4 to 7 minutes on either.
- G5a (n = 3201) and anything larger: use g6e.xlarge (L40S). Cost per iteration is 7% lower than the L4, and wall time is 2.5x lower
  (10.3 ms against 25.8 ms per iteration). Use `AWS_REGION=us-east-2` when us-east-1 reports no capacity.
- Skip g5.xlarge. The A10G is slower than the L4 on n = 801 and only 1.26x faster on n = 3201 at the same cost
  per iteration.
- G5b (n = 11201) is untested. The trend from 801 to 3201 says it is more throughput-bound still, which favors the L40S.
  Check the first 300 s the same way before committing a long run. The cost is about $0.25 with setup.

Expected cost per solve:

| Problem | Instance | Time | Cost |
|---|---|---|---|
| n = 801, phase2Tol 1e-10 | g6.xlarge | 361 to 438 s | $0.09 |
| n = 801, phase2Tol 1e-10 | g6e.xlarge | 257 to 332 s | $0.16 |
| n = 3201 | g6e.xlarge | iterations x 10.3 ms | iterations x $5.3e-6 |
| n = 3201 | g6.xlarge | iterations x 25.8 ms | iterations x $5.8e-6 |

No full n = 3201 solve of `g1-modeconv-120x192` exists yet, so the iteration count is unknown. The one finished
3201-sized cuLoRADS solve was the trace-bound auxiliary SDP `aux-120x192` (L4, 2286 s, $0.51, 2.1M logged inner
iterations). That is a different and easier problem, so read $0.5 as an order-of-magnitude anchor only.

## Observations that affect other work

- "Problem Solved" does not mean solved. One of 7 phase2Tol 1e-10 runs on G1 stopped at the wrong objective with DIMACS gap 2.8e-11.
  Certify every run.
- The certified bound has a run-to-run spread of 5e-5 from delta alone. A bound that must be reproducible to 1e-5 needs
  the polish step (`docs/g1-weighted-identity.md`, HANDOFF 2026-11-02 polish lines) or a smaller R.
- `bounds_pod.sh down` exits with "is shutting-down, not terminated" after its 5 minute wait on 3 of 4 pods here. The
  pod is already gone. Key pair, security group and ledger line remain undone. Re-run `down` with
  `END_TIME_OVERRIDE=<UTC time the terminate was issued>`. The default would bill to the TTL.
- `pkill -f` from a `bounds_pod.sh ssh` command line matches its own shell. `archive/culorads/g3/run_sampled.sh` stores a PID instead.

## Runs and spend

Run folders: `runs/20261102T040615Z-L40S-...`, `...T042739Z-L40S-...`, `...T044237Z-A10G-...`, `...T045111Z-A10G-...`,
`...T050642Z-L4-...`, `...T051431Z-L4-...` (n = 801); `...T052210Z-L4-g1-modeconv-120x192-...`,
`...T053640Z-L40S-...`, `...T055615Z-A10G-...` (n = 3201). `archive/culorads/g3/summarize.py` builds the first table.

Five pods in slot `g3`, $2.25 in total (L40S $1.07 and $0.41, L4 $0.32, A10G $0.30 and $0.15), against a $6 budget.
All terminated; no g3 key pairs or security groups remain in us-east-1 or us-east-2.
