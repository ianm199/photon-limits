# GPU spend audit: which pods needed a GPU

2026-11-04, written by a read-only audit of ledger.jsonl, HANDOFF.md, docs/ and runs/. The pod total
was $207.56 at the time.

## What the numbers mean

The audit splits the $125 spent on GPU pods by what each run needed. About $98 went to work that
needed a GPU: building and timing the GPU solvers, GPU-only code, and solves at 3λ and above. About
$26 went to algorithm questions that a CPU could answer.

The two numbers are not a GPU-against-CPU price for the same work. Running the $26 of work on a CPU
pod at the same sizes would have cost more: about $60–65 (estimate below). From 2λ up the H100 is
cheaper per answer than a CPU pod. A dense 2λ solve costs about $0.15 on an H100 and $3.30 on a
c8a.16xlarge.

The saving is in asking algorithm questions at 1λ on a CPU pod first. A 1λ solve takes minutes and
costs cents. The most that would have saved is about $26, and only where 1λ settles the question.
On 2026-11-04, 1λ CPU runs answered the main question twice: whether SDPT3's step rule cuts
iterations ("Step rule" in docs/l1-ldos-route.md), and what causes the low-loss crawl ("Low-loss
primal crawl"). One 2λ CPU run each then confirmed the result and found where refinement stops
working. HANDOFF "Loop discipline" now says to start there.

## Headline

- 62 GPU pods (every runpod row plus AWS g5/g6/g6e/p5), $125.33 of the $207.56 pod total. The other 41 pods ($82.23) are CPU.
- I grouped them into 43 slot rows. Whole-slot classes:

| Class | Slot rows | Pods | $ | Share of GPU $ |
|---|---:|---:|---:|---:|
| A needed GPU | 31 | 46 | 86.93 | 69% |
| B CPU would do | 5 | 7 | 10.70 | 9% |
| C mixed | 4 | 6 | 26.38 | 21% |
| U no experiment (failed or accidental launch) | 3 | 3 | 1.33 | 1% |

- Splitting each C row, and moving the minority shares inside A and B rows, gives roughly A $98 (78%), B $26 (20%), U $1.3. The split shares are my estimates from run-folder timestamps (see "Verified vs inferred").
- The B and C money is small because most GPU spend went into building the GPU solver itself (A: the deliverable was a GPU timing, memory fit, or a GPU-only code path), or into runs at 3λ and above where a 64-core CPU pod needs 8 to 70 hours per solve.
- Dollar caveat: where the dense IPM was the solver, the H100 was cheaper per answer than the c8a.16xlarge at every size from 2λ up (see CPU cost table). "CPU could answer it" and "CPU would have been cheaper" differ. The second holds only for the solver-rs rows and fast GCD, and for tiny sizes.

## How I classified

- A: the deliverable was a GPU measurement (time per iteration, profile, memory fit, TF32), a GPU-only code path (cuLoRADS, cuHALLaR, cuDSS, CuPy-only kernels), or a certified result where a CPU pod needs more than about 4 hours per solve or more than 128 GB.
- B: the question was iteration counts, convergence or stall behavior, certified values, solver A/B, or debugging, and the same code runs on CPU at a reasonable cost.
- C: both kinds of work in one pod. I name the split.
- U: the pod produced no experiment, or its purpose is unclear from the repo.
- A star on an estimate means the CPU pod would have cost more than the GPU pod did.

## CPU cost anchors (what each estimate is built from)

Verified in the repo:

- Dense tight IPM, 2λ, Im χ 1e-4, c8a.16xlarge CPU path: 3,434.7 s for 78 iterations = 44.0 s/iter, certified 205.1162945 (runs/20261104T033000Z-c8a.16xlarge-steprule-L2-imchi4-gpucpu-sdpt3-dstall/result.json). That is 57 min, about $3.3.
- Older measurement in docs/l1-ldos-route.md: 1λ 2.2 s/iter on 16 CPU threads, 2λ 24 s/iter on 46 threads. I use 24 to 44 s/iter at 2λ as the range.
- Same file, H100 SXM: 1λ 0.17, 2λ 1.46 (later 0.97), 3λ 11.9 then 3.6 s/iter after rounds 1 to 4. H200 4λ `--lowmem`: 18.5 s/iter at 134.6 GB peak.
- Completion IPM on CPU, c8a.16xlarge, 16 threads (docs/overnight-2026-11-03.md table): 1λ 3.4, 2λ 40, 3λ 198 s/iter. That doc projects 4λ at about 620 s/iter (45 GB) and 7λ at about 1.6 h/iter and over 200 GB. Those two are its projections, not measurements.
- Stock GCD on CPU, 2 threads (docs/gcd-fast.md, docs/gcd-calibration.md): 3λ 30 min, 4λ 25 min for +1.88%, projected 7λ 4.5 to 9.2 h and 10λ about 10 h for 70 iterations. CHOLMOD is 85 to 94% of the time. Batching does not pay on CPU (measured at 3λ).
- solver-rs on CPU (docs/archive/solver-rs-gpu.md, bench note in HANDOFF): f64 inner iteration 9.8 ms on one core at n 801 against 2.0 ms on an L4; 161 ms at n 3,201 (thread count not stated, probably one) against 45.8 ms on an L40S before the hot-row fix.

Estimates (mine):

- n = (40 L)² + 1: 0.5λ 401, 1λ 1,601, 2λ 6,401, 3λ 14,401, 4λ 25,601. Per-iteration cost scales n³ from the 2λ anchor.

| Dense IPM on CPU (c8a.16xlarge, $3.45/h), est. | s/iter | Iterations | One solve | $ |
|---|---:|---:|---|---:|
| 1λ | 1 to 3 | 60 to 90 | 1 to 5 min | under 0.3 |
| 2λ | 24 to 44 (measured) | 80 to 100 | 0.5 to 1.2 h | 1.7 to 4.1 |
| 3λ | 270 to 500 | 100 to 120 | 8 to 17 h | 26 to 58 |
| 4λ | 1,500 to 2,800 | 95 | 40 to 74 h, and 135+ GB does not fit in 128 GB | 140 to 255 |

On the GPU actually used: 2λ about 2 min, about $0.15; 3λ about 6 to 20 min, about $0.4 to $1.3.

## Per-slot table

Slot, hardware and $ come from ledger.jsonl. Purpose comes from HANDOFF.md log lines and the docs named in each row. "inferred" means I matched the pod to its work by timestamp, not by an explicit statement.

| # | Slot (pods) | Hardware | $ | What it was for | Class | CPU estimate and basis |
|---|---|---|---:|---|:-:|---|
| 1 | (no slot, G2a) | L4 g6.xlarge | 0.28 | Install cuLoRADS and cuHALLaR, run their examples, pin sign conventions on 3 toy max-eig SDPs | A | GPU-only solvers. No CPU equivalent of those binaries. |
| 2 | (no slot, G2) | L4 g6.xlarge | 0.69 | cuLoRADS on G1 (801 block), three runs, certified 0.978666 in 361 s | A | GPU-only code path. CSDP already certified the same bound (0.978645) on CPU in 19 min, $0. The GPU answer tested the GPU solver, not the physics. |
| 3 | gpu | L4 g6.xlarge | 1.49 | G4 GPU gate: cuLoRADS on four 0.5λ LDOS instances, 1,089 to 1,502 s each, plus an aux SDP | A | GPU-only code path. CSDP did the same four instances at 7 to 8 min each on a c8a.4xlarge, $0.34 total (HANDOFF). |
| 4 | g3 (5 pods) | g6e.xlarge x2 (L40S), g5.xlarge x2 (A10G), g6.xlarge (L4) | 2.25 | Does a faster GPU speed up cuLoRADS; FP64 vs bandwidth (docs/g3-gpu-type.md) | A | GPU measurement. No CPU equivalent. |
| 5 | g5b | L4 g6.xlarge | 1.64 | cuLoRADS on the G5b field-form files; all ended in "Numerical Error" | A | GPU-only code path. Outcome uninformative: the file defect was found by the certifier's y = 0 check on the desktop, and the ledger bills to TTL (upper bound). |
| 6 | scale (first pod) | L4 g6.2xlarge, 3.3 h | 3.26 | G5a: cuLoRADS aux SDPs at 1,600/1,560 px, a killed 31-min cuLoRADS main solve, a CSDP probe, design L-BFGS | A | GPU-only code path for most of it. The CSDP probe and design L-BFGS (about 10%) were CPU work on a GPU instance. |
| 7 | scale-e1, e2, e3 | L40S g6e.xlarge x3 (us-east-2) | 2.43 | G5a cuLoRADS 1,600 px and 1,560 px on L40S; one cancelled | A | GPU-only code path. cuLoRADS never certified 1,560 px; solver-rs did the 1,600 px bound. |
| 8 | solver-cl | L40S g6e.xlarge, 3.1 h | 5.88 | cuLoRADS on g5b-ldos-L1-imchi2 to test the rank hypothesis, 3 h limit | A | GPU-only code path. The run did not converge (primal 0.31 to 1.89, true value 3.81, docs/inner-solve-prior-art.md). The structured IPM later solved this instance in 180 s on 16 CPU threads. |
| 9 | solver (03:39 pod, inferred from HANDOFF "task 3") | L4 g6.xlarge | 1.23 | solver-rs GPU port: device f32 operator, warp-per-row SpMV, G1 inner iteration 0.90 ms | A | GPU kernel measurement. HANDOFF says the work took about 16 min and the ledger bills the 90-min TTL, so about $1.0 is overstated. |
| 10 | solver (04:07 pod, inferred) | L4 g6.xlarge | 0.43 | In-solve GPU overhead hunt: clock ramp, per-kernel syncs, per-call allocation (5.3 vs 0.9 ms per inner) | A | GPU-only measurement. |
| 11 | solver2 (inferred) | L4 g6.xlarge | 0.29 | G5b "race": solver-rs f64 on four G5b files, rho0 1/100/1000; divergence found | B | Algorithmic (does solver-rs converge). Est. 1 to 3 h on a c8a.4xlarge ($0.88/h), about $1 to 3, low confidence. * |
| 12 | scale-rs, -rs2, -rs3 | L4 g6.xlarge x2, g6.2xlarge | 0.92 | First solver-rs runs at 1,600/1,560/3,660 px; found the single-thread host Lanczos (50 s of each outer at n 3,201) and the 500-step inner cap | C | A part (about half): device kernel time per outer (about 3 s at n 3,201). B part: the host eigensolve diagnosis, which a CPU run shows equally. B-part CPU est. 1 to 2 h per run on one core, about $0.3 total. |
| 13 | scale-rs-e1, -rs-e2 (3 pods) | L40S g6e.xlarge | 2.48 | solver-rs with the new eigensolve: certified 1,600 px 0.97479461 (warm, 900 s), 1,560 px attempts | B | Solver behavior and certified value at n 3,201. Est. 1 to 2 h per run at 161 ms/inner on one core, about $0.7 to 1.3 total on a c8a.xlarge ($0.2155/h). Slower wall time, cheaper than the GPU. |
| 14 | scale (second pod) | L40S g6e.xlarge, 1.56 h | 2.92 | Cold 1,560 px solver-rs run with V checkpoints, each recovered and certified on the desktop; no certificate | B | Convergence behavior. Est. 4 to 5 h on one core (45.8 vs 161 ms/inner), about $1. |
| 15 | rd1560 | L40S g6e.xlarge, 1.36 h | 2.55 | Same 1,560 px question with the recovery-residual kill rule; same failure | B | Same estimate as row 14, about $1. |
| 16 | smoke (3 pods) | RTX 2000 Ada x2, RTX 5090 | 0.10 | Test pod/runpod_pod.sh: arm check, nvidia-smi, nvcc/NVRTC, TTL self-delete | A | Infrastructure test of the Runpod GPU path, trivial cost. Could only be done on a Runpod pod. |
| 17 | bench-h100, -a100, -l40s | H100, A100, L40S (Runpod) | 1.86 | Same 300 s solver-rs solve on three GPUs; found the hot row (99% of kernel time) | A | GPU measurement. |
| 18 | gpu-research (3 pods) | H100, A100, RTX PRO 6000 | 0.64 | DGEMM, cuSPARSE, fp64 emulation and cuFFT microbenchmarks (docs/archive/gpu-performance-plan.md) | A | GPU measurement. |
| 19 | ipm-gpu | H100 SXM, 2.12 h | 8.48 | CuPy port of the dense IPM: gates at 1λ/2λ, 3λ Im χ 1e-2 certified 20.694913, 3λ Im χ 1e-4 stall, nsys profile, many 2λ x0/start experiments | C | About 60% A ($5): two 3λ solves, the nsys profile, 3λ re-runs. CPU est. for those: 8 to 17 h each, $26 to $58 each. About 40% B ($3.4): 1λ/2λ gates and 2λ low-loss start experiments (about 9 solves at 2λ), CPU est. 5 to 10 h, $17 to $35. * |
| 20 | ipm-waste | H100 NVL, 0.77 h | 2.46 | Waste audit: start-point and centering variants at 2λ (8 runs) and one 3λ run, FFT product benchmark | B | Mostly iteration counts. CPU est. about 4 full 2λ solves ($14) plus a 3λ run at 8 to 14 h ($26 to $48): about $40 to $60. The 3λ confirmation is where CPU gets expensive; 1λ would have answered at under $1. The FFT benchmark (about 15%) is a GPU measurement. * |
| 21 | ipm-4l | H200, 2.9 h | 15.37 | 4λ Im χ 1e-2 certified 27.601784; 83 s/iter, 95 iterations, `--lowmem` 140 GB | A | Size. CPU est. 40 to 74 h, and 135+ GB does not fit a 128 GB pod. |
| 22 | lowloss | H100 SXM, 0.73 h | 2.94 | Low-loss re-solves at small ε: 2λ 205.11629 (135 s), 3λ 687.16316 (1,165 s) | A | The 3λ run needs 9 to 17 h on CPU, $31 to $58. The 2λ run (about 10% of the pod) is B: 57 min, $3.3 measured. |
| 23 | ipm-fft | H100 SXM, 0.94 h | 3.75 | FFT K products in the solver; 3λ from 9.05 to 4.62 s/iter | A | GPU measurement and CuPy FFT path. |
| 24 | ipm-fft2 | H100 NVL | 2.64 | Round 2: fp64 cleanup, early TF32 (`--mp-gap`), 3λ 4.21 and 2.91 s/iter | A | GPU measurement and TF32 behavior. |
| 25 | ipm-fft3 | H100 SXM | 0.67 | Round 2 gates on the real 3λ G | A | GPU measurement. |
| 26 | ipm-fft4 | H100 SXM | 1.23 | Round 3: own Lanczos, fp32 FFTs, 3λ 3.90 and 2.45 s/iter | A | GPU measurement. |
| 27 | ipm-4l2 | H200 | 1.68 | Round 3 check: 4λ `--lowmem` 20.3 s/iter, 134.6 GB peak | A | GPU memory fit and timing. |
| 28 | sym-a | H100 SXM, 0.78 h | 3.12 | Mirror-symmetry GPU IPM: iterate-match at 41/81 cells, 3λ certified 20.868937293, 3λ timing 3.86 vs 2.04 s/iter | A | About 75% A (3λ run and timing; full-solve CPU est. 8 to 14 h). About 25% B: iterate-match at 21 to 81 cells, which HANDOFF says already ran on the desktop CPU at 21 cells. |
| 29 | gcdgpu | H100 SXM, 2.29 h | 9.17 | Fast GCD on cuDSS: 2λ/3λ/4λ k and batch variants, first 7λ attempts | C | About 40% A (cuDSS backend, hang debugging, which exist only on GPU). About 60% B: 3λ/4λ settings sweeps, CPU est. 2 to 4 h per run on 2 threads, about $1 to 2 per run (batching does not pay on CPU, so quality per hour is worse). |
| 30 | gcdgpu2 | H100 SXM, 1.95 h | 7.80 | Fast GCD 7λ (46.332069 certified) and 10λ solves; cuDSS hang repro | C | About 70% A: CPU est. 4.5 to 10 h per run on 2 threads at 7λ/10λ ($2 to 4 per run), 5 to 15x the wall time. About 30% B: ε and k choices. |
| 31 | completion-gpu (4 pods) | H100 SXM | 9.07 | Completion IPM GPU port: 0.5λ match, 4λ probes, wide-extension crawl diagnosis, 4λ certified 27.601783903 (68 it, 2,908 s) | A | GPU code path (CuPy devops). CPU est. for the 4λ solve: about 620 s/iter x 68 = 11.7 h at 16 threads, about $40 (a projection in docs/overnight-2026-11-03.md). The 2λ crawl check could have run on CPU (40 s/iter). * |
| 32 | gemm-align | H100 SXM | 0.39 | ZGEMM at odd rows: 60% to 72% of fp64 peak | A | GPU measurement. |
| 33 | align4 | H100 SXM | 0.36 | Round 4 kernel check | A | GPU measurement. |
| 34 | r4-h200 | H200 | 1.47 | Round 4: 4λ 18.5 s/iter fp64, 12.15 TF32 at 134.5 GB | A | GPU measurement and memory fit. |
| 35 | r4-sxm | H100 SXM | 1.14 | Round 4: 3λ 3.60 and 2.35 s/iter, gates | A | GPU measurement. |
| 36 | cext-gpu | H100 SXM, 0.62 h | 2.49 | Completion IPM `--batch-solves` timing and 4λ mirror certified 27.747845524 (78 it, 19 min) | A | Batching trade-off is GPU-specific (loses on CPU and A10G). The 4λ mirror solve is est. 7.5 to 13 h on CPU. |
| 37 | cext-l4 | A10G g5.xlarge | 0.22 | CuPy-only behavior check of the completion GPU path on a cheap GPU | A | GPU-only code path (the repo's own test ladder). |
| 38 | cext-4090 | RTX 4090 (Runpod) | 0.69 | Created by a launch Ian rejected; billed 0.76 h before it was found (HANDOFF) | U | No experiment. |
| 39 | cext-h2 | H100 SXM | 0.60 | Intended H100 pod for completion work; never got an ssh port | U | No result. Intended class is unclear; I did not find its goal stated. |
| 40 | cext-a10 | A10G g5.2xlarge, 2.52 h | 3.09 | 4λ low-loss completion mirror at about 110 s/iter; stopped at iteration 72; not certified | A | Size. CPU est. 7 to 12 h (72+ iterations at 350 to 620 s), $24 to $42. Result missing: needs a rerun at ε 2e-11. |
| 41 | week (p5.4xlarge, eu-west-2) | H100, 1.65 h | 14.81 | 4λ fast-GCD ε sweep (3 x 240 s), 10λ GCD (2 runs, 76 s/iter), 4λ mirror gate, 7λ tight completion timing and memory (65 s/iter, 78.8 GB) | A | About 85% A: 7λ memory fit and timing (CPU 1.6 h/iter and over 200 GB, est.), 10λ GCD. About 15% B ($2): the 4λ ε sweep, CPU est. 1 to 2 h per ε on 2 threads. |
| 42 | ooc-gpu | L4 g6.xlarge | 0.04 | First launch went to the wrong AWS account by mistake; 3 min (ooc-schur.md) | U | No experiment. |
| 43 | ooc-gpu2 | L4 g6.xlarge | 0.31 | Out-of-core Schur Cholesky correctness on a GPU; found the CuPy stream bug; 23 of 23 checks | A | GPU-only code path. CPU run of the same checks already existed (23 checks). |
| | **Total** | | **125.33** | | | |

Row sums by workstream, checked against the ledger with jq: 17.92 (cuLoRADS, rows 1 to 8) + 10.82 (solver-rs, rows 9 to 15) + 2.60 (smoke and GPU benchmarks, rows 16 to 18) + 45.70 (dense IPM, rows 19 to 28 and 32 to 35) + 15.18 (completion IPM, rows 31, 36, 37, 40, 43) + 14.81 (week, row 41) + 16.97 (fast GCD, rows 29 and 30) + 1.33 (U, rows 38, 39, 42) = 125.33.

## Totals per class

Whole-slot (each row gets one class):

| Class | Rows | Pods | $ |
|---|---:|---:|---:|
| A | 31 | 46 | 86.93 |
| B | 5 | 7 | 10.70 |
| C | 4 | 6 | 26.38 |
| U | 3 | 3 | 1.33 |

Refined (C rows split by the shares above, and minority shares inside A and B rows moved across; shares are estimates):

| Class | $ | Share |
|---|---:|---:|
| A needed GPU | about 98 | 78% |
| B CPU would do | about 26 | 20% |
| U | 1.3 | 1% |

What CPU would have cost for the B work (est.): about $60 to 65 for the five B rows, of which $40 to 60 is the single ipm-waste row (3λ and 2λ solves). The other four B rows would cost about $3 to 6 on CPU against $8.2 on GPU, but take 3 to 5x longer in wall time.

## Patterns

- **cuLoRADS and other first-order GPU solvers: $17.92 on cuLoRADS (rows 1 to 8), $10.82 on solver-rs GPU runs.** Rows 1 to 8 are A by definition (GPU-only code path), but every physics bound they produced was already on CPU (CSDP on G1 and G4) or came from CPU later (the IPM solved the 1λ instance cuLoRADS crawled on for 3 h, in 180 s on 16 threads). cuLoRADS is archived. The solver-rs rows stalled for algorithmic reasons, and HANDOFF shows the GPU runs were host-bound: single-thread Lanczos 50 s per outer against 3 s of device time, and host L-BFGS 5.7 ms per inner against 1.3 to 2.6 ms on the device. Rows 14 and 15 would have run on one CPU core for about $1 each, and row 13 for about $1 in total, at 3 to 5 times the wall time.
- **Dense IPM from 3λ up needed the GPU on both time and cost.** At 2λ the c8a.16xlarge needs 57 min ($3.3, measured) against about 2 min and $0.15 on the H100. At 3λ it needs 8 to 17 h ($26 to $58, est.) and at 4λ it does not fit in memory. So rows 21, 22, 27, 34 and the 3λ parts of rows 19 and 28 are real A. The GPU also won on dollars, so the CPU pod is the right tool only at 2λ and below.
- **Algorithmic experiments went to the GPU because the warm worker was already there.** Start-point, centering, x0 and ε variants at 2λ and 3λ ran on the H100 (rows 19, 20, 22, parts of 28). 1λ takes 1 to 5 min per solve on a CPU pod, and no experiment was scaled down to 1λ first. HANDOFF's "Shrink before scaling" rule dates from 2026-11-03, after most of these. The cheapest fix is a 1λ CPU run before every H100 launch for any iteration-count question.
- **Fast GCD ran on H100 pods but CPU is cheap for it.** A 2-thread CPU job costs about $0.43/h, so the 3λ and 4λ runs (rows 29 and 41) would cost $1 to 2 each on CPU, taking 2 to 4 h. Only 7λ and 10λ (4.5 to 10 h per run, est.) and the cuDSS backend itself (rows 30, 29) need the GPU for wall time.
- **Waste.** $1.33 on three pods with no experiment (rows 38, 39, 42: a rejected 4090 launch, an H100 that never got ssh, a launch into the wrong AWS account). Also the ledger overstates some lines: row 9 bills a 90-min TTL for about 16 min of work, and row 5 bills to TTL as an upper bound. I did not recompute those.

## Verified vs inferred

Verified from ledger.jsonl, HANDOFF.md and docs:

- Pod hardware, hours and dollars for all 62 GPU pods, and the $125.33 / $207.56 totals (checked with jq).
- Purpose of every row except 10, 11 and 39, from explicit HANDOFF or doc lines naming the slot, hardware or dollars (for example G2a $0.28 and G2 $0.69, `scale` and `scale-rs*` in docs/g5a-stanford-scaling.md, the overnight doc's "four H100 sessions $0.56 + $1.04 + $4.09 + $3.38", week-results.md for `week`).
- The 2λ CPU anchor (44.0 s/iter, 57 min, certified 205.1162945), the completion-IPM CPU table, and the GCD CPU timings.

Inferred (check before quoting):

- Rows 10 and 11: which of the two g6.xlarge pods ran the GPU-overhead work and which ran the G5b race. I matched them by run-folder timestamps (04:11 and 04:17 to 04:30Z). The two pods overlap, and run folders do not record an instance id.
- Row 39 (cext-h2): no stated goal beyond "never got an ssh port".
- Every A/B split inside a C row, and the minority shares inside A and B rows (10% to 40%): my estimate from run-folder start times, not logged pod time.
- All CPU estimates. They extrapolate n³ from the 2λ anchor, scale the solver-rs CPU figure (161 ms/inner, thread count unstated), or reuse the GCD calibration's 2-thread timings. Treat the 3λ and 4λ CPU numbers as within a factor of two, and the solver-rs and fast-GCD CPU numbers as within a factor of three.
- Memory claim for 4λ on CPU (does not fit in 128 GB) rests on the H200 `--lowmem` peak of 134.6 GB; a CPU build might use different buffers.
- I did not check whether the CPU c8a.16xlarge could be driven faster than 44 s/iter at 2λ with different thread settings. The older docs figure of 24 s/iter on 46 threads suggests it might.
