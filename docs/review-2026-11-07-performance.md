1. **The large certifier belongs on an FP64 GPU after a port and timing gate.**

   Observation. The next step is already partly measured. `runs/20261107T175831Z-x3d-cert-n32-l64-stream/{config.json,trace.jsonl}` records 16 threads, cores 0–15, and 887.238 s for two backoffs. Its 65 blocks take 403.26 and 402.36 s per point. At m = 0, n = 6,176, each block takes about 20 s. At m = 1, n = 6,144, it takes 33–34 s. The pulled l_max 96 trace is incomplete. Its first blocks take 60 s at n = 9,248 and 79–81 s at excited m = 1. These are useful timings, not a completed certificate.

   The size formula comes from `sphere_zones.angular_index`: n₀ = (3L + 1)r and nₘ = 3(L − m + 1)r for m ≥ 1. Thus total dense work scales approximately as r³L⁴, not L³. At r = 32, sum(nₘ³) is 4.063e12, 1.997e13 and 6.217e13 for L = 64, 96 and 128. L = 128 is 15.30 times L = 64. It is 10.52 times the L = 24, r = 128 model. The README's “about 13×” is a rough estimate, not a timing fit.

   CPU projections below bracket two anchors. One is the 403 s L = 64 pass on 16 threads. The other is the 364 s L = 24, r = 128 pass on 30 threads in `20261106T221835Z-x3d-xfer-n64-to-n128-edge`, `cert-point` records. The partial L = 96 blocks fall between these extrapolations. Allow extra time for builds and hashing. Three successful backoffs are assumed throughout this table.

   | 32-cell model | Blocks; largest n | One complex matrix; all U blocks | CPU wall | CPU instance cost | One H100 SXM wall; cost | One H200 SXM wall; cost |
   |---|---:|---:|---:|---:|---:|---:|
   | L = 64 | 65; 6,176 | 0.61 GB; 13.80 GB | 20–23 min | $0.57–0.66 | 2–5 min; $0.13–0.33 | 2–5 min; $0.18–0.44 |
   | L = 96 | 97; 9,248 | 1.37 GB; 45.54 GB | 65–110 min | $1.87–3.16 | 5–14 min; $0.33–0.93 | 4–12 min; $0.35–1.06 |
   | L = 128 | 129; 12,320 | 2.43 GB; 106.72 GB | 3.2–5.3 h | $5.52–9.14 | 12–35 min; $0.80–2.33 | 10–30 min; $0.88–2.65 |

   Prices exclude startup and storage. CPU dollars charge a whole c8a.8xlarge at the ledger rate of $1.7243/h, even when only 16 threads run. Fully packing two 16-thread lanes could roughly halve that cost per result. H100 uses the project's actual $3.99/h rate. H200 uses the published $5.29/h Secure Cloud rate. These are distinct budgets in `docs/3d-plan.md`. The active November 7 x3d pod has no closed ledger entry; its price is not inferred from its core masks. [Runpod pricing](https://www.runpod.io/pricing).

   The GPU times are engineering estimates, not benchmarks. The present checker performs about 34 sum(n³) real FLOPs in matrix products alone per successful pass: 24 in assembly and 10 in the Cholesky residual. Cholesky and eigensolving add work. Three L = 128 passes are roughly 7–10 PFLOPs including those operations. The estimate assumes roughly 5–15 TFLOP/s over the dense phases, plus CPU construction and transfers. It does not divide by an FP16 headline rate. H100 SXM and H200 SXM both have about 34 TFLOP/s ordinary FP64 and 67 TFLOP/s FP64 tensor peak. H200 mainly adds memory: 141 GB and 4.8 TB/s versus 80 GB and 3.35 TB/s. It is not automatically twice as fast. [H100 specifications](https://www.nvidia.com/en-us/data-center/h100/), [H200 specifications](https://www.nvidia.com/en-in/data-center/h200/).

   Fix. Keep one m block resident. Use explicit reusable buffers. Keep construction on CPU initially. Port the large real products, Cholesky and eigenvalue estimates. Budget roughly 30–50 GB of scratch at L = 128 until the actual allocation lifetime is measured. A 2.43 GB matrix is not the peak working set. Storing all U blocks already exceeds H100 memory. Streaming is already implemented; do not count it as a new speedup. `20261107T175641Z-x3d-check-scaled/stdout.log` reports successful L = 128 builds at m = 0, 1, 64, 127 and 128, in 5.3, 8.5, 1.7, 0 and 0 s. That check covers selected blocks, not a full certificate. The earlier Bessel overflow is already addressed by scaled construction.

   The arithmetic proof can survive this port. It does not survive an unchecked NumPy-to-GPU substitution. `zone_certify.py:24` assumes binary64, round to nearest, gradual underflow, bounded complex moduli, finite intermediates and explicit rounding allowances. Preserve the four real products at first. Use native FP64 throughout the checked products and bounds. Disable emulation and 3M; use a supported pedantic FP64 path. FMA and a different summation order are already allowed by the gamma bounds. Eigenvalues, Cholesky factors and solution vectors remain untrusted witnesses. The checked assembly and residuals establish validity. Keep exact `Fraction` accumulation and upward final rounding on CPU. Preserve and hash the CPU-built stored floats before transfer. Test GPU underflow, reductions, modulus accuracy and corrupted witnesses, including production-sized kernels. A self-test alone does not establish every library arithmetic assumption. [NVIDIA floating-point documentation](https://docs.nvidia.com/cuda/floating-point/index.html), [cuBLAS precision modes](https://docs.nvidia.com/cuda/cublas/).

   For the same roughly $6–9 as the projected three-point CPU L = 128 job, a reasonable GPU target is 32 cells at L ≈ 192. Largest n is 18,464. A conservative target is L = 160; L = 224 needs the favorable end of the timing range. At L = 192, dense work is 4.99 times L = 128, so a central 20-minute H100 L = 128 estimate becomes about 100 minutes, or $6.65. This requires buffer reuse: eight to ten complex-matrix equivalents consume 44–55 GB before solver scratch. H200 provides more headroom, but its hourly premium reduces the compute bought per dollar. L = 256 or 64 radial cells at L = 128 each requires nearly 9.7 GB per matrix and much more total work; neither is a defensible same-budget promise. Under the plan's roughly $10 GPU gate, L = 192 is a sensible provisional ceiling. There is no measured maximum yet.

   This buys a larger finite certificate, not automatically a continuum bound. The README's “three options” gives a reason to target L ≈ 128: a pointwise margin near 0.002, an angular commutator below half that near L = 128, and a 32-cell radial residue near 9e-4. Those are exploratory estimates. The Schur test at 128 radial cells still has scalar theta = 29.58 for m = 1 and a 32-cell base. Its exact correction is 0.14146, while the minimum-eigenvalue bound gives 2.74979, about 19× larger (`174734Z-x3d-schur-n128-lam1649`, `schur-block`). Resolve the weighted complement enclosure alongside the GPU work. More dense arithmetic alone does not repair that proof gap.

   Expected saving. Roughly 2.6–5 hours per three-point L = 128 result. The other certifier savings below overlap with this estimate; do not multiply them all together. Confidence: medium for CPU scaling; low to medium for GPU wall time and largest affordable model. No GPU benchmark or heavy local compute was run.

2. **Choose a backoff on the excited block before certifying every block.**

   Observation. `20261107T174736Z-x3d-cert-n32-l48-lam1649/trace.jsonl` certifies backoffs 0, 1e-6 and 3e-6 in 152.1, 151.0 and 149.6 s. Their bounds are 16.361208, 16.389125 and 16.448058. The last two passes cost 300.6 s and worsen the result. At L = 64, the second full pass costs 402.36 s and worsens 16.363379 to 16.371639. At 128 radial cells, three passes cost 1,091.8 s. Only m = 1 contributes to the objective in this orientation (`validate_block` and `quad_upper`). The other blocks establish feasibility.

   Fix. Evaluate the m = 1 objective and feasibility for candidate backoffs first. Rank candidates by their verified objective. Then check every remaining m for the best candidate; try the next candidate if another block refuses it. A result still requires every block. Cache completed block checks. Search near the measured feasibility threshold instead of blindly using the ten-point default. The earlier `xfer-l32-n32` spent 58.6 s refusing seven nearby points before its 52 s successful pass.

   Expected saving. About 40–65% for the measured two- and three-point sweeps; potentially 2–3 hours at L = 128. More if a long default backoff list is used. Confidence: high for the redundant passes already measured; medium for future candidates because a different m may reject the preferred point.

3. **Exploit the matrix structure before buying more dense arithmetic.**

   Observation. `zone_certify.assemble` materializes each L as sums of dense Kronecker matrices. Each of its two coefficient sets then performs four real products, one absolute-value product and one error-bound product. That is twelve full real matrix products per block and backoff. But `sphere_zones.block` stores U as independent l/sector radial blocks. L is diagonal in radial-cell indices. Most multiplied entries are exactly zero. At L = 128 this assembly alone represents about 1.49 PFLOPs per pass.

   Fix. Contract the angular and radial factors directly. For a fixed output angular column, U couples at most the local sector components; L's radial delta removes the radial summation. The nominal cubic assembly can become approximately quadratic work. Apply the same structure to absolute-value and error products, including their nonzero underflow slack. Cache the fixed overlap magnitudes and zone masks. Use Q(lambda + t d) = Q(lambda) + t ΔQ for backoff assembly, with rounding bounds for the actual stored candidate lambda. Do not assume ΔQ is exactly I; the anchor includes material/Green terms and stored overlap error.

   Also remove avoidable dense kernels. `lambda_min_lower:295` computes the full spectrum for one minimum and one scale. Use an inexpensive scale and a minimum-eigenvalue estimate, or first try a modest positive Cholesky shift. Keep the residual proof as the acceptance test. A selected dense `eigh` still pays for dense reduction, so it is not an asymptotic cure. `sphere_zones.walls:408` computes every eigenvector and retains six; request those six or use an iterative estimator with a feasibility fallback. `schur_probe` already uses selected eigenvalues. [SciPy selected eigensolver API](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigh.html).

   `quad_upper:351` runs six general `np.linalg.solve` calls on triangular factors: two for the initial solve and four for refinement. Use triangular solves or `cho_solve`. The same mistake appears in `sphere_zones.evaluate`, including the many-right-hand-side Hessian solve. NumPy uses general LAPACK `gesv`, so it refactorizes these inputs. The L = 64 excited block takes 33.97 s versus 20.43 s for the slightly larger m = 0 block; about 13 s is a useful upper envelope for its extra objective work, not a measured solve-only saving. [NumPy solve implementation](https://numpy.org/doc/stable/reference/generated/numpy.linalg.solve.html).

   `lambda_min_lower:299` allows five Cholesky attempts but stops on the first proven positive margin. Do not charge five attempts to every successful block. For a negative estimate, the current expression chooses the same shift on every iteration, so failures can repeat identical work five times. Log attempt counts and skip duplicate shifts. Four-real-product complex multiplication is deliberate proof machinery, not a free 4× speedup opportunity. Optimize layout and contiguous real buffers first; rederive the error bound before changing to complex GEMM, HERK or 3M.

   Expected saving. A plausible 30–60% of a dense certificate pass from structured assembly plus kernel cleanup. This needs phase timings; the logs do not separate eigensolve, assembly and residual time. The triangular fix alone mostly helps m = 1 and SQP. Confidence: high on redundant operations and structure; medium on wall savings.

4. **Stop SQP stagnation instead of spending hours below the useful accuracy.**

   Observation. In `20261106T083457Z-x3d-zones-rz32/trace.jsonl`, iteration 35 reaches 16.2899299997 at 1,537.037 s. Iteration 114 reaches 16.2899285676 at 9,078.601 s. The last 7,541.564 s buy only 1.43e-6 in the bound. The final accepted step is 3.73e-9 and the relative wall margin is 3.87e-14. The job is killed. It held only eight of the 32 cores. The whole pod cost $10.5769 (`ledger.jsonl:236`).

   Fix. Save every feasible incumbent. Stop after a short window of negligible realized decrease or tiny accepted steps. Return a stagnation status, not convergence. Warm-start nested sets and certify the incumbent before continuing. In `sphere_zones.py:548`, rejected trust-region attempts recompute `walls(lam, 6)` even when lambda has not changed; cache those walls and the accepted-point assembly. Check the most likely failing blocks first during line search, then all blocks before acceptance.

   Expected saving. About 2.1 hours on this run. Stopping near iteration 35 would retain essentially the same candidate bound. The later corrected-source, 12-iteration run `20261106T212633Z-x3d-opt32-short` takes 700.526 s and yields 16.121199; it is evidence that short useful solves exist, not a controlled comparison with the earlier model. Confidence: high for the observed stall; medium for a general stopping threshold.

5. **Schedule by free cores and dependencies; shut down when the queue empties.**

   Observation. The November 7 BOR pod bought 236.87 core-hours for $12.8227 (`ledger.jsonl:244`, 64 cores, 3.7011 h). Summing each job's logged duration times its pinned core range gives about 134.98 core-hours, or 57%. This measures reservations, not CPU utilization; actual busy time can be lower. The remaining capacity is worth at most $5.5, before dependency and memory limits.

   At 07:04:40, `20261107T070236Z-bor-bor-lay-spec` finished its 124 s spectrum. Its 40-core lane then had no recorded job until the 24-rank layered Meep run finished around 07:41:42. That leaves 40 of 64 cores free for about 37 minutes, about $1.33 of capacity. The independent r800 mask check was launched only at 07:43:34. It could have started in that lane, with its own rank count fitted to available cores. Earlier, band05 and band10 designs completed roughly 31–34 minutes before their validations were launched together at 06:13. Their validation and Meep stages could have started on released lanes.

   The strongest shutdown leak is `ledger.jsonl:239`: a 16-core x3d pod lived from 19:48:22 to 20:48:22 for $0.8782. Its last recorded job, `cert-xcheck-b8`, finished around 19:53:02; the last pull was 19:53:33. The unexplained tail is about 55 minutes, or $0.80. Other recent pods generally end within 11–90 s of their final recorded work. Do not label all their lifetime as idle. The November 6 morning pod also ran only the eight-core stalled SQP after the 24-core union job ended around 09:02, until about 11:06. That left 75% of its cores unassigned. This overlaps finding 4.

   Core collisions still occur. `bor-loop-log.jsonl` puts `s2-ms-f1-long` on 60–63 from 23:18:09 for about 2,432 s. Both commutator probes use those same cores at 23:32–23:52. Cores 56–59 have no recorded optimization in that batch. The earlier `zones-conv` and `zones-sym` both requested 8–31 only 68 s apart; `audit-3-2026-11-06.md:171` documents the collision. The good pattern already exists: the 15 BOR starts at 23:17–23:18 occupy 60 distinct cores. Preserve that packing.

   Fix. Add a local queue with disjoint core reservations, memory limits and completion dependencies. Trigger each validation as its design finishes. Let independent m blocks use available lanes instead of serializing all m within one process. Fit a few thread counts on a future pod; a configured thread count is not evidence of scaling. Use one BLAS thread per Meep MPI rank unless a measured hybrid layout wins. Early Meep configs say THREADS=32, but setup records show 4 or 12 MPI ranks; that does not prove 32 useful threads per rank. Recent runs correctly use THREADS=1.

   `loop.sh`, `bor_loop.sh` and `meep_loop.sh` still lack overlap enforcement and completion logging. Foreground `run` does not create a process group, while `kill` marks a job killed even if no group was stopped. Use the same process-group lifecycle for both launch modes. Verify death, pull results, then terminate an empty pod. TTL is a fallback, not a queue manager.

   Expected saving. Roughly 30–60 minutes on the November 7 result pipeline, plus the observed 55-minute idle tail on the separate pod. Two balanced m lanes can approach a 2× certificate throughput gain if memory permits. Confidence: high on reservations and gaps; medium on attainable speedup. There are no CPU sampling or RSS logs to prove busy-core utilization.

6. **Parallelize BOR frequencies and reuse symbolic sparse work.**

   Observation. `bor_design.Band.__call__:707` loops over frequencies serially. The three-frequency `20261107T044042Z-bor-band10-lay` takes 3,585.759 s on eight cores. Its first evaluations take about 7.4 s each, including 5.6 s of factorization across frequencies. The five-frequency `20261107T044048Z-bor-band20-lay` takes 5,529.462 s. Frequencies are independent until their values and gradients are reduced.

   `Solver` already shares one factorization between forward and adjoint. There is no second adjoint factorization to remove. However, each new epsilon creates a fresh `Factor`. `builder/ldos3d.py:123` calls PARDISO phase 12, repeating symbolic analysis and numerical factorization. The sparsity pattern is largely fixed across optimizer steps. Numeric factors themselves cannot be reused after changing epsilon.

   Fix. Use persistent frequency workers with capped BLAS threads. Keep their grids and design maps alive. Reuse symbolic ordering where valid, while retaining numerical pivoting, scaling and residual checks. Reduce all frequency gradients before the optimizer step. Parallelize validation frequencies and resolutions within a memory budget. One finest validation already reports 17.98 GiB factor memory (`061344Z-bor-val-band10-lay`, f = 1.01, s = 5), so unrestricted fan-out is unsafe.

   Expected saving. With spare cores, roughly 2–3× for a three-frequency result and 3–4× for five frequencies is a reasonable target. This would remove roughly 30–65 minutes per optimizer. It trades cores for latency; it does not give the same gain when every core is already occupied by independent starts. Symbolic reuse may save another 10–30%, but phase 11/22 timings are absent. Confidence: high on independence and repeated analysis; medium on parallel speedup; low on the symbolic percentage.

7. **Cache Meep vacuum references and avoid repeating expensive geometry checks on every rank.**

   Observation. The two r600 mask checks at `20261107T062109Z-bor-meep-b10-r600` and `062114Z-bor-meep-b20-r600` each run a vacuum simulation. Their vacuum times are 726.6 and 710.0 s; total times are 1,932.685 and 2,235.770 s. At r300, vacuum costs 242–244 s out of 741–856 s. At r800 it costs 591.6 s out of 2,085.380 s. These are 28–38% of each result.

   Fix. Cache vacuum flux and LDOS spectra by every relevant simulation setting: grid, cell, source position and waveform, m, PML, Courant factor, DFT frequencies, stopping rule, Meep version and decomposition where needed. The setup records confirm that the band10/band20 pair has identical arguments except mask at each resolution. Both use 65 frequencies across df = 0.16 and matching rank counts. Their second vacuum runs duplicate 954.1 job-seconds in total. Verify the complete key for other jobs. Continue using one broadband run for many frequencies; the 33- and 65-bin spectra already do that.

   `meep_eta.exact_material_volume` builds a 4,000 × 8,000 midpoint grid on every MPI rank before the resolution loop. That is 32 million samples per rank, or 2.05 billion repeated samples at 64 ranks. Compute once on the master, broadcast, and cache by geometry. Recorded setup is only about 1–3 s in recent mask jobs, so do not confuse that large operation count with the main elapsed-time bottleneck. Split independent resolutions into jobs when spare lanes exist.

   Expected saving. Roughly 4–12 minutes per repeated mask check, or 28–38%, when a matching vacuum reference exists. The first concurrent pair still waits for its shared reference; eliminating duplicate work then frees cores rather than removing the entire vacuum phase from elapsed time. Combining caching with scheduling can halve the validation pipeline. Confidence: high on measured vacuum shares and matching pairs; medium on pipeline savings.

8. **Cache invariant construction and make exploratory probes cheap.**

   Observation. `sphere_zones.block:235` rebuilds each radial l block for every m, although those Green blocks do not depend on m. At L = 128 there are 8,384 positive-l visits, but only 128 distinct l values per sector. Angular overlaps do depend on m and must not be shared indiscriminately. Repeated jobs also rebuild quadrature nodes and the same instances. The 128-cell certifier spends 49.5 s building its instance; L = 48 spends 38.7 s. In the L = 64 stream, 805.62 of 887.238 s are block checks, leaving about 81.6 s for construction, validation, hashing and initial scale work. Streaming still builds m = 1 once for qscale and again for certification.

   Fix. Cache radial M/N blocks by physical parameters and cell edges. Cache quadrature nodes and exact instance inputs by their hashes. Keep source correction and overlap quadrature settings in the key. Reuse the first m = 1 block. Do not cache the quadratic bound across changed multipliers.

   `commutator_probe.py:265` also forms a dense diagonal A and multiplies by it repeatedly. Replace A products by row/column scaling. Use selected extreme eigenvalues for J and J plus the positive term. The diagnostic spectral norm currently invokes a dense SVD. Run full diagnostic spectra only at designated check points. The 1,280-cell `20261106T233547Z-bor-probe-commutator2` takes 976.49 s, around 85.6 s for each late l value, while sharing four cores with an optimizer. Current `schur_probe.probe_block` uses the bounded-arithmetic assembly and discards its error matrix; give exploration a float-only structured assembler. It also recomputes Q for each coarse split.

   Schur streaming and selecting only requested m blocks were added during this review. The new `20261107T181804Z-x3d-schur-n256-m1/config.json` requests only m = 1 and 48 cores. Do not report the old all-block build as an unfixed cost for that new job. Its result is not yet available in the snapshot. The earlier Schur bundle is 1,213.26 s, not 1,003.77 s: it runs three Python processes and resets wall_s between them.

   Expected saving. Tens of seconds per certificate build; potentially several minutes and 2× or better for exploratory probes. Cache gains matter more after GPU acceleration. Confidence: high on invariants and discarded work; medium on total probe speedup.

9. **Preflight dependencies and input artifacts; separate plotting from validation success.**

   Observation. Fresh-pod `srcfix-opt4` and `srcfix-opt8` fail on missing Clarabel after 66.252 and 85.264 s (`20261106T17310{2,4}Z-*/stdout.log`, exit 1). The replacement jobs start about six minutes later. `pod_setup.sh` now installs and checks Clarabel, so that specific fix is already present.

   Missing matplotlib still turns successful numerical validation into process failure. The two `20261106T23590{4,8}Z-bor-val-s2-*` jobs finish summaries at 29.640 and 29.730 s, then crash. The three `20261107T06134{2,4,6}Z-bor-val-band*` jobs finish at 168.224, 167.504 and 284.755 s, then crash. Total completed numerical work is 679.853 job-seconds. The data are saved; the evidence does not show that all five jobs were rerun. Count these as failed result packaging, not 680 seconds of proven lost computation.

   Fix. Check required imports and declared input files before expensive construction. Push a manifest of lambda, mask and instance dependencies, with hashes, before launching on a fresh pod. `loop.sh:40` and `bor_loop.sh:40` push code but no run inputs. Meep setup copies one selected mask; later run commands can reference different masks. `zone_certify.main` loads lambda after instance construction in the stored path. Move that check ahead of the build. The supplied recent stdout and loop logs do not retain a missing-input failure with a recoverable duration, so its burned time cannot be priced from this evidence.

   Make plotting a separate step, or preflight matplotlib when --png is requested. Preserve numerical success separately from plot success. Propagate the command's exit status from the foreground wrapper; its final echo currently lets the wrapper return success even after recording a nonzero child exit. Add a Bash wait command with a timeout and completion record. `audit-3-2026-11-06.md:183` explicitly records zsh `$cmd` word-splitting failures, but provides no timed launch record. Do not invent a dollar figure for them.

   Expected saving. Avoid the measured 151.5 failed compute-seconds and roughly six-minute recovery delay on the Clarabel incident. Prevent unnecessary reruns of the 680 seconds of valid numerical output. Input and watcher savings remain unquantified. Confidence: high on recorded failures and runner behavior; low on unlogged incident cost.

10. **Replace ad hoc predictions and incomplete timing records with measured per-stage estimates.**

    Observation. The ledger contains 123 closed pods costing $285.7236: $187.7201 AWS and $98.0035 Runpod. The nine pods launched on November 6–7 and already closed cost $33.9038. Open pods are absent until `bounds_pod.sh down` writes their ledger entry. Those totals are not the current live bill.

    The local snapshot contains 149 recent configs, including two unfinished runs. Twenty-two predictions are null. Underestimates include `zones-barrier`, 300 → 776.21 s before termination, or 2.59×; `zones-conv2`, 2,400 → at least 3,940.429 s, or 1.64×; `zones-rz32`, 5,400 → at least 9,078.601 s, or 1.68×; `cert-n32-l48`, 300 → 499.774 s, or 1.67×; and `meep-lay-spec`, 1,500 → 2,359.192 s, or 1.57×. Overestimates are also large: `cert-b8`, 900 → 30.344 s, about 30×; `layered-R03-wide`, 900 → 14.210 s, about 63×; `xfer-l32-n32`, 2,400 → 131.025 s, about 18×. Failed or killed runs are not valid calibration samples for a completed solve.

    The two large recent predictions are much better: 1,200 → 1,177.024 s for the 128-cell transfer, and 1,000 → 887.238 s for L = 64. The L = 96 prediction of 4,800 s cannot yet be scored. Its early blocks support a several-thousand-second job, not the 1,276.6 s partial trace as a final runtime.

    Push/pull traffic is not the main target. For November 6–7 through the initial 18:15 pull, the three loop logs record 205 pushes totaling 96.96 s and 125 pulls totaling 59.34 s. The largest push is 4.30 s; largest pull is 2.35 s. Detached bg-start records have seconds = 0 by construction. They do not measure execution. Later pulls add only seconds to this accounting.

    Fix. Log monotonic start/end and exit events for every job and child process. Record instance ID, actual MPI ranks, BLAS library/thread count, peak RSS, build time, assembly time, eigenvalue time, Cholesky attempts and residual time. Fit certificates by sum(n³), successful/failed backoffs and thread layout. Fit BOR by number of frequency evaluations and factor phases. Fit Meep by grid, timesteps, ranks and vacuum/structure phases. Save the prediction model and uncertainty. In streamed certificates, cert-point seconds = 0 and cert-instance seconds includes checking; these fields currently mean different things from the stored path.

    Expected saving. Better scheduling and fewer abandoned jobs. No direct 2× gain from shaving subsecond transfers. Confidence: high on timing discrepancies; medium on scheduling benefit.

    Per-run timing audit follows. Each run ID names `runs/<ID>/config.json`, with evidence in its trace, stdout and exit_code. Times are seconds. R is the synchronous loop-log duration. T is the last trace wall time, summed across detected process resets. S is a stdout-only reported phase time. T and S omit unlogged startup or shutdown; S can omit other phases. A tilde marks approximate completed work. A ≥ marks incomplete or phase-only evidence. Killed jobs may have run much longer after their last record. “Open” means no local exit_code, not verified live pod status. This is the local snapshot through about 18:20 UTC; it is not a remote status check.

    | Run ID | Predicted s | Observed s; source | Exit |
    |---|---:|---:|---|
    | 20261106T050548Z-x3d-a2r24-inside | 3200 | ≥1410.3 S | 0 |
    | 20261106T050550Z-x3d-a2r24-centroid | 4500 | ≥1617.0 S | 0 |
    | 20261106T052006Z-x3d-sphere-smoke | 60 | 2.5 R | 0 |
    | 20261106T052107Z-x3d-sphere-smoke | 30 | 2.4 R | 0 |
    | 20261106T052152Z-x3d-sphere-scan | 120 | 31.1 R | 0 |
    | 20261106T052315Z-x3d-herm-spec | 120 | 3.0 R | 0 |
    | 20261106T052349Z-x3d-sphere-smoke | 60 | 4.1 R | 0 |
    | 20261106T052408Z-x3d-sphere-R03 | 300 | 13.0 R | 0 |
    | 20261106T052455Z-x3d-cert-tight | 300 | 18.6 R | 0 |
    | 20261106T052647Z-x3d-sphere-shells8 | 300 | 5.0 R | 0 |
    | 20261106T052704Z-x3d-sphere-percell | 600 | 16.6 R | 0 |
    | 20261106T053116Z-x3d-zones-checks | 60 | 0.9 R | 0 |
    | 20261106T053130Z-x3d-zones-b1b4 | 300 | 38.6 R | 0 |
    | 20261106T053224Z-x3d-zones-b4 | 300 | 88.5 R | 0 |
    | 20261106T053441Z-x3d-zones-diag | 120 | 34.3 R | 0 |
    | 20261106T053631Z-x3d-zones-barrier | 300 | 776.2 R | 143 |
    | 20261106T054750Z-x3d-zones-sqp | 400 | ~147.1 T | 0 |
    | 20261106T061007Z-x3d-zones-sweepA | 900 | ~147.8 T | 0 |
    | 20261106T061009Z-x3d-zones-sweepB | 1500 | ~1254.9 T | 0 |
    | 20261106T063234Z-x3d-design-R03 | 900 | ~361.2 T | 0 |
    | 20261106T063236Z-x3d-zones-conv | 3600 | ≥59.1 T | killed |
    | 20261106T063345Z-x3d-zones-sym | 1500 | ≥1195.8 T | killed |
    | 20261106T064239Z-x3d-lam-transfer | 900 | ~109.2 T | 0 |
    | 20261106T064507Z-x3d-lam-transfer2 | 1800 | ~467.7 T | 0 |
    | 20261106T065330Z-x3d-zones-conv2 | 2400 | ~3940.4 T | 0 |
    | 20261106T065404Z-x3d-zones-chain | 3600 | ~167.1 T | 1 |
    | 20261106T070610Z-x3d-zones-chain2 | 3600 | ~2016.3 T | 0 |
    | 20261106T075948Z-x3d-zones-union | 2400 | ~3758.1 T | 0 |
    | 20261106T080055Z-x3d-zones-ipm | 900 | ≥157.0 T | killed |
    | 20261106T080401Z-x3d-zones-ipm2 | 1200 | ≥1760.3 T | killed |
    | 20261106T083457Z-x3d-zones-rz32 | 5400 | ≥9078.6 T | killed |
    | 20261106T173058Z-x3d-srcfix-rescore | 1800 | ~299.6 T | 0 |
    | 20261106T173102Z-x3d-srcfix-opt4 | 2400 | ~66.3 T | 1 |
    | 20261106T173104Z-x3d-srcfix-opt8 | 3600 | ~85.3 T | 1 |
    | 20261106T173106Z-x3d-srcfix-design | 900 | ~77.5 T | 0 |
    | 20261106T173727Z-x3d-srcfix-opt4b | 2400 | ~431.0 T | 0 |
    | 20261106T173728Z-x3d-srcfix-opt8b | 3600 | ~1153.8 T | 0 |
    | 20261106T181026Z-x3d-layered-smoke | 60 | 1.4 R | 0 |
    | 20261106T181059Z-x3d-layered-R03 | 600 | ~13.7 T | 0 |
    | 20261106T181101Z-x3d-layered-R03-wide | 900 | ~14.2 T | 0 |
    | 20261106T181103Z-x3d-layered-R02 | 600 | ~12.9 T | 0 |
    | 20261106T181212Z-x3d-layered-R03-s2 | 300 | ~7.6 T | 0 |
    | 20261106T181220Z-x3d-layered-R03-s3 | 300 | ~47.3 T | 0 |
    | 20261106T195033Z-x3d-cert-selftest | 120 | 2.9 R | 0 |
    | 20261106T195046Z-x3d-cert-b4 | 600 | ~25.3 T | 0 |
    | 20261106T195048Z-x3d-cert-b8 | 900 | ~30.3 T | 0 |
    | 20261106T195248Z-x3d-cert-xcheck-b4 | 60 | ~9.8 T | 0 |
    | 20261106T195250Z-x3d-cert-xcheck-b8 | 60 | ~11.9 T | 0 |
    | 20261106T211602Z-x3d-xfer-l24-n32 | 900 | ~60.5 T | 0 |
    | 20261106T211800Z-x3d-opt32 | 3600 | ≥1363.3 T | killed |
    | 20261106T211930Z-x3d-xfer-l32-n16 | 600 | ~48.1 T | 0 |
    | 20261106T211933Z-x3d-xfer-l32-n32 | 2400 | ~131.0 T | 0 |
    | 20261106T212056Z-x3d-xfer-l24-n32-fine2 | 300 | ~72.4 T | 0 |
    | 20261106T212059Z-x3d-xfer-l32-n16-fine | 300 | ~37.6 T | 0 |
    | 20261106T212247Z-x3d-xfer-l24-n32-diag | 120 | 60.0 R | 0 |
    | 20261106T212428Z-x3d-cert-selftest3 | 60 | 3.1 R | 0 |
    | 20261106T212434Z-x3d-cert4-b4 | 120 | ~35.1 T | 0 |
    | 20261106T212436Z-x3d-cert4-b8 | 120 | 39.0 R | 0 |
    | 20261106T212515Z-bor-checks | 120 | 2.3 R | 0 |
    | 20261106T212526Z-bor-gate-R03 | 600 | 41.8 R | 0 |
    | 20261106T212633Z-x3d-opt32-short | 2400 | ~700.5 T | 0 |
    | 20261106T212656Z-bor-opt-p200-layered | 1800 | ~1293.1 T | 0 |
    | 20261106T212659Z-bor-opt-p200-half | 1800 | ~1261.5 T | 0 |
    | 20261106T212701Z-bor-opt-p200-rand1 | 1800 | ~1240.2 T | 0 |
    | 20261106T212703Z-bor-opt-p200-full | 1800 | ~1354.2 T | 0 |
    | 20261106T213538Z-bor-gate-domain | — | 34.1 R | 0 |
    | 20261106T213615Z-bor-gate-nsub32 | — | 16.8 R | 0 |
    | 20261106T213854Z-x3d-cert-n32 | 300 | 113.2 R | 0 |
    | 20261106T214107Z-x3d-xfer-n32-to-n64 | 1500 | ≥279.2 T | killed |
    | 20261106T214111Z-x3d-xfer-n32-to-l32 | 400 | ~189.4 T | 0 |
    | 20261106T214558Z-x3d-xfer-n16-to-n32-fine | 300 | ~63.1 T | 0 |
    | 20261106T215205Z-bor-val-layered | 300 | 36.9 R | 0 |
    | 20261106T215320Z-bor-opt-p200-R03-layered-f15 | 1800 | ~1837.0 T | 0 |
    | 20261106T215323Z-bor-opt-p200-R03-rand2 | 1800 | ~1237.1 T | 0 |
    | 20261106T215325Z-bor-opt-p200-R02-full | 1800 | ~742.7 T | 0 |
    | 20261106T215328Z-bor-opt-p200-R02-half | 1800 | ~1190.2 T | 0 |
    | 20261106T215542Z-x3d-xfer-n32-to-n64-fine | 600 | ~169.8 T | 0 |
    | 20261106T215847Z-x3d-xfer-n32-to-n64-edge | 300 | 208.9 R | 0 |
    | 20261106T220249Z-x3d-xfer-n64-to-n128 | 2400 | ≥684.1 T | killed |
    | 20261106T221430Z-bor-gate-R02 | 300 | ~44.0 T | 0 |
    | 20261106T221432Z-bor-opt-p200-R02-rand1 | 1500 | ~1226.6 T | 0 |
    | 20261106T221435Z-bor-opt-p200-R02-half-f15 | 1500 | ~1802.0 T | 0 |
    | 20261106T221835Z-x3d-xfer-n64-to-n128-edge | 1200 | ~1177.0 T | 0 |
    | 20261106T222418Z-bor-val-R03-f15 | 200 | 53.9 R | 0 |
    | 20261106T222528Z-bor-val-R03-f15-inner | 200 | 51.9 R | 0 |
    | 20261106T222653Z-bor-opt-p200-R03-refine | 1200 | ~680.3 T | 0 |
    | 20261106T223657Z-bor-val-R02-half | 300 | 85.6 R | 0 |
    | 20261106T224453Z-bor-val-R03-refine | 120 | 36.6 R | 0 |
    | 20261106T231733Z-bor-s2-ms-n3-s1 | 2400 | ~1783.4 T | 0 |
    | 20261106T231735Z-bor-s2-ms-n3-s2 | 2400 | ~1803.3 T | 0 |
    | 20261106T231737Z-bor-s2-ms-n5-s3 | 2400 | ~1769.0 T | 0 |
    | 20261106T231739Z-bor-s2-ms-n5-s4 | 2400 | ~1813.3 T | 0 |
    | 20261106T231742Z-bor-s2-ms-n8-s5 | 2400 | ~1766.2 T | 0 |
    | 20261106T231744Z-bor-s2-ms-n8-s6 | 2400 | ~1779.4 T | 0 |
    | 20261106T231746Z-bor-s2-lay-f1 | 2400 | ~2097.1 T | 0 |
    | 20261106T231749Z-bor-s2-lay-f3 | 2400 | ~2088.1 T | 0 |
    | 20261106T231751Z-bor-s2-lay-n4-s7 | 2400 | ~2084.4 T | 0 |
    | 20261106T231753Z-bor-s2-lay-n4-s8 | 2400 | ~2138.1 T | 0 |
    | 20261106T231756Z-bor-s2-full-f15 | 2400 | ~2176.7 T | 0 |
    | 20261106T231758Z-bor-s2-full-f3 | 2400 | ~2121.4 T | 0 |
    | 20261106T231800Z-bor-s2-full-n4-s9 | 2400 | ~2024.1 T | 0 |
    | 20261106T231803Z-bor-s2-rand3-f3 | 2400 | ~1985.5 T | 0 |
    | 20261106T231808Z-bor-s2-ms-f1-long | 2400 | ~2431.5 T | 0 |
    | 20261106T232945Z-meep-vac-pml1.0 | — | ~5.1 T | 0 |
    | 20261106T232947Z-meep-vac-pml1.5 | — | ~9.0 T | 0 |
    | 20261106T232950Z-meep-vac-pml2.0 | — | ~15.4 T | 0 |
    | 20261106T232952Z-meep-vac-pad | — | ~13.3 T | 0 |
    | 20261106T233226Z-bor-probe-commutator | 300 | 143.2 R | 0 |
    | 20261106T233404Z-meep-mask-flipz-r200 | — | ~436.4 T | 0 |
    | 20261106T233406Z-meep-mask-r200-pml1 | — | ~689.1 T | 0 |
    | 20261106T233409Z-meep-lay-pml1 | — | ~2536.2 T | 0 |
    | 20261106T233411Z-meep-mie-pml1 | — | ≥191.8 T | killed |
    | 20261106T233547Z-bor-probe-commutator2 | 600 | 976.5 R | 0 |
    | 20261106T234224Z-meep-mask-r400-pml1 | — | ≥348.7 T | killed |
    | 20261106T234226Z-meep-mask-r300-pml1 | — | ≥380.0 T | killed |
    | 20261106T234633Z-meep-mask-spec-r200 | — | ~532.8 T | 0 |
    | 20261106T235617Z-meep-mask-spec-r400 | — | ~1351.5 T | 0 |
    | 20261106T235619Z-meep-mask-spec-r300 | — | ~961.4 T | 0 |
    | 20261106T235904Z-bor-val-s2-lay-f3 | 200 | ~29.6 T | 1 |
    | 20261106T235908Z-bor-val-s2-ms-n8-s6 | 200 | ~29.7 T | 1 |
    | 20261107T001931Z-meep-mask-spec-r600-800 | — | ≥1732.9 T | killed |
    | 20261107T043918Z-bor-smoke-band | — | 4.3 R | 0 |
    | 20261107T043936Z-bor-gradcheck-band | — | 2.1 R | 0 |
    | 20261107T043936Z-bor-spectrum-f3 | — | 21.1 R | 0 |
    | 20261107T044039Z-bor-band05-lay | 4500 | ~3736.7 T | 0 |
    | 20261107T044041Z-bor-band05-f3 | 4500 | ~2184.9 T | 0 |
    | 20261107T044042Z-bor-band10-lay | 4500 | ~3585.8 T | 0 |
    | 20261107T044044Z-bor-band10-f3 | 4500 | ~2173.8 T | 0 |
    | 20261107T044046Z-bor-band10-half | 4500 | ~3145.4 T | 0 |
    | 20261107T044048Z-bor-band20-lay | 7500 | ~5529.5 T | 0 |
    | 20261107T044829Z-bor-probe-margin | — | 0.9 R | 0 |
    | 20261107T044909Z-bor-probe-taufamily | — | 34.4 R | 0 |
    | 20261107T045013Z-bor-probe-complement | — | 9.0 R | 0 |
    | 20261107T061342Z-bor-val-band05-lay | 1200 | ~168.2 T | 1 |
    | 20261107T061344Z-bor-val-band10-lay | 1200 | ~167.5 T | 1 |
    | 20261107T061346Z-bor-val-band20-lay | 2000 | ~284.8 T | 1 |
    | 20261107T062108Z-bor-meep-b10-r300 | 1500 | ~740.9 T | 0 |
    | 20261107T062109Z-bor-meep-b10-r600 | 2600 | ~1932.7 T | 0 |
    | 20261107T062111Z-bor-meep-b20-r300 | 1500 | ~856.4 T | 0 |
    | 20261107T062114Z-bor-meep-b20-r600 | 2600 | ~2235.8 T | 0 |
    | 20261107T070223Z-bor-meep-lay-spec | 1500 | ~2359.2 T | 0 |
    | 20261107T070236Z-bor-bor-lay-spec | 900 | ~124.0 T | 0 |
    | 20261107T074334Z-bor-meep-b10-r800 | 2100 | ~2085.4 T | 0 |
    | 20261107T174734Z-x3d-schur-n128-lam1649 | 2400 | ~1213.3 T | 0 |
    | 20261107T174736Z-x3d-cert-n32-l48-lam1649 | 300 | ~499.8 T | 0 |
    | 20261107T175641Z-x3d-check-scaled | 600 | ≥76.0 S | 0 |
    | 20261107T175831Z-x3d-cert-n32-l64-stream | 1000 | ~887.2 T | 0 |
    | 20261107T175839Z-x3d-cert-n32-l96-stream | 4800 | ≥1276.6 T | open |
    | 20261107T181804Z-x3d-schur-n256-m1 | 1800 | unknown | open |

The three changes I would make first:

- Screen backoffs on m = 1, certify one selected point on every m, and replace general solves on triangular factors.
- Add core reservations, completion-triggered validation, stagnation limits and shutdown on an empty queue.
- Port one representative large block to checked FP64 GPU arithmetic, measure time and peak memory, then price the full L = 128 certificate against the $10 gate.
