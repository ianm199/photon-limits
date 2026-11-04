# Out-of-core Schur matrix for the completion IPM

At 10λ with `--mirror`, the completion IPM's Schur matrix M has m = 2·80,601 + 1 = 161,203 rows. Dense M is 208 GB, and one H100 has 80 GB. This work keeps M in host memory as tiles and streams panels through the GPU. The Schur build, the Cholesky and the solves never hold M on the device. A p5.4xlarge (one H100, 256 GB RAM) is the target.

## Summary

- `completion/ooc_cholesky.py` stores the lower triangle of M in host tile-column panels (105 GB at 10λ) and factors it left-looking by super-panels on the GPU. A numpy backend runs the same algorithm, so it is tested on the CPU.
- `completion/cipm.py --schur-ooc` builds M straight into the host tiles, factors in place and solves out of core. The flag is off by default.
- Correctness on the CPU with tiny tiles: all 23 checks of `completion/check_ooc.py` pass. The tiled Schur build equals the in-core build bit for bit, for one block and for the two mirror blocks. End to end, 0.5λ certifies 1.6465721696 and 1λ certifies 3.8100939958 (`certify sparse-ldos`, no correction).
- The 10λ factorization models at 41 s on the H100, against 37 s in core at the measured 38 TFLOPS. It stays compute-bound at any device budget from 20 to 60 GB. Each Schur solve streams the factor twice and models at 4 to 7 s.
- The 10λ iteration models at 210 to 310 s, which is 4 to 9.5 hours and $28 to $65 for a full run on one p5.4xlarge. The GPU path passes its correctness checks on an L4 (Progress, 2026-11-04 06:25Z). It has not run on an H100.

## Facts this rests on

- 7λ mirror on one H100, measured tonight (`docs/week-results.md`): 65 s per iteration at `--block 2048`. The Schur build takes 13.4 s, and the in-place Cholesky takes 4.4 s. Peak device memory is 78.8 GB, of which M is 49.5 GB. `--block 4096` runs out of memory.
- dpotrf at m = 79,243 does m³/3 = 1.66e14 flops in 4.36 s, which is 38 TFLOPS. The model uses 38 TFLOPS, with 50 as the optimistic case.
- The 4λ traces average 2.7 Schur solves per iteration (mirror gate) and 2.8 (plain): the predictor, the corrector and 0 to 3 refinement steps. The Schur regularization retry never fired in the 0.5λ, 1λ and 4λ runs (`schur_reg` is 0 in every iteration).
- The host link of p5.4xlarge has not been measured. P5 instances use 3rd-generation AMD EPYC (Milan), per the AWS P5 launch post. Milan has PCIe Gen4, so the H100's host link is at most Gen4 x16: 32 GB/s theoretical, typically 22 to 26 GB/s with pinned memory. The model uses 25 GB/s per direction. The instance has 16 vCPUs (8 cores) and 256 GiB.

## Design

### Storage

The tile bounds follow the Schur build's pixel blocks of b columns (`schur_bounds(N, b)`). The Re tiles are [j0, j0 + b), and the Im tiles are [N + j0, N + j0 + b). The last Im tile also holds row and column 2N, the normalization multiplier. Panel j holds rows t_j..m of tile column j, column-major, in pinned host memory. Only the lower triangle is stored, with zeros above the diagonal of each diagonal tile. At 10λ and b = 2048 there are 80 panels and 105.3 GB.

### Build

The build computes M one pixel slab at a time, as it does in core (`DevOps._schur_slab`, shared by both paths). For each slab j0..j1 it forms two device panels. The Re panel holds rows j0..2N of the [A; D; row 2N] blocks, and the Im panel holds rows N + j0..2N of [B; row 2N]. With `--mirror`, the even and odd blocks' slabs are summed on the device before the write. Each panel then goes to the host on its own copy stream, and the device array is held until its copy finishes.

At 10λ the build writes 105 GB to the host, 4.2 s at 25 GB/s. That traffic overlaps a build that takes 38 to 55 s, and the device never holds more than two slabs of output.

### Factorization: left-looking by super-panels

1. Group consecutive panels k0..k1 into a super-panel P that is as wide as the device budget allows for its height m − t_k0. At 10λ with 60 GB there are three super-panels, 45,056, 60,121 and 56,026 columns wide.
2. Upload P's own panels.
3. Stream every factored panel left of P, in chunks of 8,192 rows, through two buffers on a copy stream. Each panel's head rows update P's top W × W block with one SYRK. Its chunks below update the rest of P with GEMMs. The next chunk's copy overlaps the current GEMM.
4. Factor P in core, one tile column at a time: POTRF, TRSM, then SYRK and GEMM on the rest of P. Each finished panel goes back to the host on a second copy stream while the next one is factored.
5. Keep the last super-panel on the device after the factorization for the solves.

Left-looking reads each factored panel and writes each panel once. A right-looking variant would read and write the trailing matrix at every step, which doubles the traffic.

**Counts.** The factorization does m³/3 flops: 1.40e15 at 10λ and 1.66e14 at 7λ. Host-to-device traffic is the panels themselves plus each super-panel's left part. That totals about 8m³/(6W) bytes, so the intensity is about W/4 flops per byte. At W = 45,000 the intensity is about 11,000 flops per byte. The H100 balances at 38e12 / 25e9 = 1,520 flops per byte, so the GEMMs have a 7-fold margin over the link. At 10λ with 60 GB, the factorization moves 194 GB host to device and 105 GB device to host.

### Solves

Each solve runs a forward and a backward sweep over the panels, with one TRSM on the diagonal tile and one GEMM below it. Panels that are not on the device either stream to it through two buffers (`--ooc-solve device`), or the host BLAS applies them in place (`--ooc-solve hybrid`). `--ooc-cache-gb` keeps more panels on the device after the first sweep.

Each solve moves the non-resident part of the factor twice. At 10λ the last super-panel's 13 GB stays resident by default, so each solve streams 2 × 92 GB.

### What a failure does

A diagonal tile that is not positive definite stops the run with `schur_not_pd`. By then M is partly overwritten, so there is no regularized retry. `--inplace-schur` behaves the same way.

## Time model

`completion/run.sh completion/ooc_cholesky.py model --N 80601 --block 2048 --device-gb 60 --tflops 38`

The model charges each super-panel its own upload. The left-update GEMMs overlap the left-panel stream, and the in-core factor overlaps the downloads.

**Factorization**

| Size | Factor host | Device budget | Super-panels | Host to device | Modeled | In core |
|---|---:|---:|---:|---:|---:|---:|
| 7λ mirror (m 79,243) | 25.8 GB | 30 GB | 2 | 38 GB | 5.4 s | 4.4 s |
| 10λ mirror (m 161,203) | 105.3 GB | 60 GB | 3 | 194 GB | 41.0 s (32.1 at 50 TFLOPS) | 36.7 s (does not fit) |
| 10λ mirror | 105.3 GB | 40 GB | 4 | 229 GB | 41.0 s | |
| 10λ mirror | 105.3 GB | 20 GB | 7 | 336 GB | 41.0 s | |
| 10λ mirror, 12 GB/s link | 105.3 GB | 60 GB | 3 | 194 GB | 45.5 s | |

**One Schur solve at 10λ**

| Placement | Modeled |
|---|---:|
| Stream all but the last super-panel (13 GB resident) | 7.4 s |
| Plus 20 GB of cached panels | 5.8 s |
| Plus 40 GB of cached panels | 4.2 s |
| Hybrid, host BLAS at 50 GB/s | 3.7 s |
| Hybrid, host BLAS at 25 GB/s | 7.4 s |

**One 10λ iteration** (confidence 0.5 within 1.5×)

- Phases other than the Schur build and Cholesky take 47.2 s at 7λ. Scaled from 7λ to 10λ, they take 132 to 194 s. The low end uses the 4λ-to-7λ growth exponent of 1.43 in N, and the high end uses the CPU ladder's 2.0.
- The Schur build takes 38 to 55 s, scaled the same way.
- The out-of-core factorization takes 32 to 41 s.
- The solves take 10 to 20 s: 2.75 solves at 3.7 to 7.4 s each.
- The total is 212 to 310 s. The same work in core, if M fit, would take 198 to 286 s, so out of core adds about 7%.

**Full 10λ run.** 70 to 110 iterations take 4.1 to 9.5 hours. On one p5.4xlarge that costs $28 to $65 at $6.88/h in us-east-1, or $37 to $85 at $8.94/h in eu-west-2. This is past the project budget under Ian's 2026-11-03 direction ("no 10λ tight runs on the project budget"), so the full run needs his approval.

**Memory at 10λ.** The host holds 105 GB of pinned tiles plus about 20 GB of process memory (7λ: 8.8 GB RSS), out of 256 GB. On the device, everything except M took 29.3 GB at 7λ and block 2048. The N-sized arrays roughly double at 10λ, so the build likely needs `--block 1024` to stay under about 40 GB. The persistent device state at 10λ has not been measured, and it sets the Cholesky budget. This is the main open risk.

## GPU plan for the next session

Step A ran on 2026-11-04 (Progress). The order is cheapest first, and each step gates the next.

**Step A: CuPy correctness on a small GPU** (g6.xlarge L4 or g5.xlarge A10G, about 20 minutes, under $1).

- `completion/run.sh completion/check_ooc.py --gpu`. All checks must pass. This catches raw cuBLAS/cuSOLVER pointer bugs, stream races and pinned-memory issues.
- `cipm.py --device gpu --schur-ooc` at 0.5λ (`--block 48 --ooc-device-gb 0.001`) and on field-sym-L21. They must certify 1.6465721696 and 1.6830279114.
- No-go: any check fails, or a run is not bit-stable across two repeats.

**Step B: the H100 numbers** (one p5.4xlarge in us-east-1, warm worker, about 1.5 hours, about $10).

1. Microbenchmarks, under 5 minutes. Measure pinned H2D and D2H bandwidth with one 2 GB copy each way. Measure host BLAS dgemv bandwidth on a 20 GB matrix, which decides between hybrid and device solves.
2. `ooc_cholesky.py bench --m 79243 --tile 2048 --device-gb 20 --incore`, the 7λ size with three or more super-panels. Predicted: factor 5.4 s, in-core potrf 4.4 s, solve errors under 1e-12.
3. `ooc_cholesky.py bench --m 161203 --tile 2048 --device-gb 60 --solves 3`, the 10λ size with 105 GB pinned. Predicted: factor 41 s (32 s at 50 TFLOPS), solves 7.4 s each. Then repeat with `--solve hybrid`.
4. 7λ end to end: field-sym-L281 with the 7λ flags plus `--schur-ooc --ooc-device-gb 30 --block 2048 --max-iter 4`, then the same with `--block 4096`, which only fits out of core. The 30 GB budget keeps 9 GB of factor on the device between the factorization and the next build. The `--block 2048` run must iterate-match tonight's in-core trace (step lengths to 1e-6 over 3 iterations). Predicted: 65 s plus 1 s of factorization plus 2.75 solves at 1.7 s, about 71 s per iteration.
5. 10λ, 3 iterations, if steps 2 and 3 pass. First build field-sym-L401 and its sparse spec on a CPU pod. The 7λ field build took 1,085 s on 15 desktop cores, so 10λ should take about 1 to 1.5 hours on a c8a.16xlarge, about $4. Then run with `--schur-ooc --block 1024`. Predicted: 210 to 310 s per iteration. Record peak device and host memory.

**Go/no-go for a full 10λ run** (needs Ian's approval of $30 to $65):

- Go when the 10λ-size factorization takes 55 s or less (1.5× the in-core model), pinned bandwidth is at least 20 GB/s, the 7λ iterate-match passes, a 10λ iteration takes 350 s or less, and peak memory stays at or below 76 GB on the device and 200 GB on the host.
- No-go when the out-of-core factorization runs at less than half of in-core speed (over 75 s at 10λ). That is the falsifier from `docs/schur-step-lab.md`. Also no-go when the build at `--block 1024` does not fit beside the persistent state.
- Redesign when solves exceed 10 s each. The fixes are a larger cache, hybrid solves, or fusing the predictor's forward sweep into the factorization.

## Not done

- The GPU backend has run only at tiny sizes on an L4. Its speed and the host link are unmeasured.
- The forward sweep of the first solve could run inside the factorization, saving one sweep per iteration (about 2 to 4 s at 10λ).
- The download of each super-panel's last panel and its own upload are not overlapped with compute. The model charges them, about 4 s at 10λ.

## Reproduce

    completion/run.sh completion/check_ooc.py                    # 23 CPU checks, about 4 s
    completion/run.sh completion/ooc_cholesky.py bench --m 3000 --tile 128 --backend cpu --device-gb 0.01 --chunk-rows 300 --incore
    completion/run.sh completion/cipm.py --inst instances/field/field-L0p5-imchi2.json --eps 1e-10 --x0 1000 --s0 1000 \
        --block 48 --schur-ooc --ooc-device-gb 0.001 --ooc-chunk-rows 64 --ooc-cache-gb 0.0003 --out RUN
    certifier/bin/certify sparse-ldos --spec instances/field/field-L0p5-imchi2.sparse-spec.json --y RUN/y.npy

## Progress

- 2026-11-04 05:30Z: `completion/check_ooc.py`, CPU, 4 threads, 3.5 s, all 23 checks pass. On random SPD matrices (m 1,000, 37-column tiles, 1 to 19 super-panels; m 801 in Schur tiles), the factor is within 8e-14 of `numpy.linalg.cholesky`, and the backward error is 4e-16 to 5e-16. On the saved Schur matrices at 0.5λ and 1λ (iterations 1 and final, cond up to about 1e15), the backward error and the solve residual equal numpy's and scipy's (3e-13 and 4e-15 at 1λ final). A matrix that is not positive definite is reported. The tiled Schur build equals the in-core build bit for bit, and so does A(W), for field-L0p5 (1 block) and field-sym-L21 (2 mirror blocks).
- 2026-11-04 05:33Z: 0.5λ end to end with `--schur-ooc --block 48 --ooc-device-gb 0.001` (5 super-panels): 40 iterations, certified **1.6465721695557** (`certify sparse-ldos`, certifier 5ef66954, no correction). The in-core control at `--block 48` also takes 40 iterations and certifies the same value. field-sym-L21 (mirror, hybrid solves): 38 iterations, certified 1.6830279113586. Runs: runs/20261104T0532Z-desktop-ooc-*.
- 2026-11-04 05:40Z: 1λ end to end with `--schur-ooc --block 128 --ooc-device-gb 0.012` (6 super-panels), two resumed chunks: 50 iterations, certified **3.8100939958460**, no correction. Run: runs/20261104T0532Z-desktop-ooc-L1-imchi2-b128.
- 2026-11-04 05:55Z: the 1λ in-core control at `--block 128` takes 49 iterations and certifies 3.8100939958390. The OOC run's step lengths match the control to about 1e-9 through iteration 30. They first differ by more than 1e-6 at iteration 35 (gap 0.2), where roundoff grows along the path, as in the GPU-against-CPU match at 0.5λ. `./check.sh` passes 11 of 11 with the refactored Schur build, and the completion 1λ iterate-match is exact. Code: commit cba9ca9. Desktop only, no pods, $0.
- 2026-11-04 06:25Z, Step A on one AWS g6.xlarge (L4, CuPy 14.2.0), 22 minutes, $0.31. **Bug found and fixed:** CuPy's cuBLAS and cuSOLVER wrappers bind the handle to CuPy's current stream on every call, so the backend's `setStream` to its compute stream had no effect. Every GEMM, SYRK, TRSM and POTRF ran on the legacy default stream, unordered against the non-blocking copy streams. A probe on the pod showed the handle's stream equal to the current stream after a `dgemm` issued with the compute stream set. At commit e5296ef, `check_ooc.py --gpu` failed its first matrix: the factorization reported not positive definite. The fix issues each library call inside `with s:`. It also orders the copy and compute streams after CuPy's current stream at the start of `factor()` and `solve()`, because device buffers come from that stream's memory pool.
- 2026-11-04 06:25Z: after the fix, `check_ooc.py --gpu` passes 23 of 23 in 14 s. Factor errors, backward errors and solve residuals match the CPU run (backward error 4e-16 to 3e-13, equal to numpy's on the saved Schur matrices). The two build checks needed a GPU tolerance. The in-core GPU Schur build is not bit-stable against itself: three repeats differ by up to 1.2e-17 of max |M| at 0.5λ. The tiled build differs from the in-core build by the same amount (1.2e-17 at 0.5λ, 9e-21 at 21 cells), so on the GPU the check now requires agreement to 1e-15 of the largest entry. The CPU check still requires bit equality. `check_ooc.py` passes 23 of 23 on the CPU, and `./check.sh` passes 11 of 11.
- 2026-11-04 06:25Z: end to end on the L4 with `--device gpu --schur-ooc`, certified with `certify sparse-ldos` on the desktop (certifier source f4f4a005, no correction in any run). 0.5λ, `--block 48 --ooc-device-gb 0.001 --ooc-chunk-rows 64 --ooc-cache-gb 0.0003` (5 super-panels, streamed and cached device solves), two repeats: 40 iterations each, certified **1.6465721695557** and 1.6465721695556. field-sym-L21 mirror, `--block 40 --ooc-device-gb 0.0006 --ooc-chunk-rows 50` (3 super-panels): two repeats with `--ooc-cache-gb 0.0002` device solves, and one with `--ooc-solve hybrid`. All three take 38 iterations and certify **1.6830279113586**. Both values match the CPU runs to 1e-13.
- 2026-11-04 06:25Z: the GPU runs are not bit-stable across repeats (different y sha256), so the literal Step A no-go fires. The cause is upstream of the OOC code: the in-core GPU Schur build differs between repeats, as above. Repeat-to-repeat step lengths first differ by 1e-9 at iterations 9 to 14 and by 1e-6 at iterations 31 to 36. That matches the GPU-against-CPU drift here (1e-6 at iterations 35 and 36) and the 1λ OOC-against-control drift on the CPU (iteration 35). Bit stability is therefore not a usable gate on the GPU. Step B's iterate-match tolerance (1e-6 over 3 iterations) still is. Runs: runs/20261104T06Z-L4-ooc-*.
- 2026-11-04: a first launch went to the wrong AWS account. The shell had `AWS_PROFILE=dev`, and `bounds_pod.sh` used an inherited profile. That pod ran 3 minutes ($0.04) and was taken down with its key pair and security group. `bounds_pod.sh` now uses the sandbox profile unless `BOUNDS_AWS_PROFILE` names another, and saves the profile in the slot's state file. `gpu_pod.sh setup` now waits up to 10 minutes for the dpkg lock, which unattended-upgrades holds on a fresh AMI.
