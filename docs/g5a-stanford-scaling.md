# G5a: the Stanford mode converter past 400 pixels

2026-11-02. Instances from `builder/modeconv_scale.py`, designs from
`builder/modeconv_scale_design.py`, certificates from `certifier/bin/certify`.
Every bound below is certified unless a row says otherwise.

## Results first

**The bound is not converged in grid resolution.** At twice the grid density
over the same 1/3 λ design square, the certified purity bound drops from
0.97864 to 0.97479. The 1,600-pixel relaxation value lies between about
0.97436 (solver-rs primal) and 0.97479 (certified). So refining h from λ/60 to
λ/120 lowers the bound by 0.0038 to 0.0043. The best design drops more, from
0.9659 to 0.9431. The 400-pixel numbers are therefore discretization-dependent
at the 0.4% level for the bound and the 2% level for the design.

**A larger design square raises the ceiling, by design alone.** Our L-BFGS-B
designs reach purity 0.9928 in a 2/3 λ square (1,560 pixels) and 0.9987 in a
1 λ square (3,660 pixels). These are grayscale. Binarized (threshold plus a
penalty continuation), they keep 0.9812 and 0.9964. Both sit above the certified 400-pixel bound of
0.97864. The design purities come from forward solves at the same
discretization, so they are evaluations, not bounds. No larger-square bound is certified yet (see "Larger squares").

**The trace bound R does not survive larger squares.** A physical design can
block the waveguide and drive the output power toward zero. At unit output
power its trace then grows without limit. Blocker designs push tr(MX) to
1.0e5 at 1,560 pixels. That value is a rigorous lower bound on R, against 14
at 400 pixels. The strictly feasible route (`docs/r-reduction.md`) removes R
from certification. With the trace multiplier pinned at 0, it certifies G1 at
0.97864408 and the 1,600-pixel instance at 0.97479461, both with
`correction.applied = false`.

**Per-iteration cost grows like n^2.2 to n^2.4. The iteration count does
not grow.** solver-rs needed about 45 outer and 18,500 inner iterations at
n = 3201 (stopped at gap 1.1e-4), against 47 and 15,900 at n = 801
(converged). Device cost per inner iteration grew 27.8× for a 4× larger
block. The fit is in "Timing".

**Is "larger than the published 400-pixel region" now a certified,
resolution-checked claim?** Partly. A 1,600-pixel bound at 2× resolution is
certified at 0.97479, and it shows the 400-pixel bound moves by about 0.4%
under refinement. No larger-region bound is certified yet. The claim that a
larger square beats the 400-pixel bound rests on forward-simulated designs,
at one resolution.

## Instances

All share the corrected G1 physics (b_factor 1): domain 1 × 1.6 λ, waveguide
contrast 10, mode 1 in, purity into mode 2 on the line x = 1.6. They differ
only in grid density n and design-square side. b_scale is 512 for the new
cases (256 for G1). It keeps ||b_target||·b_scale near 0.42; the SDP value
does not depend on it, but R does.

| Case | Pixels | SDP block n | File | Entries | R | Build |
|---|---:|---:|---:|---:|---|---:|
| g1-modeconv-60x96 (G1) | 400 | 801 | 45 MB | 1.29M | 2300 | 3 s |
| g1-modeconv-120x192, 2× resolution | 1,600 | 3201 | 781 MB | 20.5M | 3100 | 58-108 s |
| g1-modeconv-60x96-d2-timing, 2× side | 1,560 | 3121 | 733 MB | 19.5M | none valid (≥ 1.0e5) | 35 s |
| g1-modeconv-60x96-d3-timing, 3× side | 3,660 | 7321 | 4.09 GB | 107.2M | none valid | 208 s |

- The builder reproduces `g1-modeconv-60x96.dat-s` and the lp_weight 1e-3
  aux file byte for byte, and a rebuild of the 1,600-pixel file was
  identical. The .dat-s files are gitignored under `instances/g1-*.dat-s`.
- R at 1,600 pixels: the auxiliary SDP solved by cuLoRADS on an L4 (2,287 s,
  `--phase2Tol 1e-7`), certified by `modeconv_scale.py aux-certify` at
  3014.73 (eps 4e-8), rounded up to 3100.
- R at 1,560 pixels: the auxiliary SDP ran 7,200 s without converging, with
  objective near 1.9e10. The `-timing` files carry a placeholder R = 1e4. A
  certificate on them is a bound only when y_ν = 0 and
  `correction.applied = false`. The JSON says so.
- CSDP reference: none above 400 pixels. CSDP 6.2 finished no second
  iteration in 24.5 min on the 1,600-pixel aux SDP. G1 shows elements time
  growing like n⁴, so a solve would take days.

## Per-instance results

| Pixels | n | Solver, GPU | Solver time | Outer / inner | Rank | Peak GPU mem | Certified (R route) | Certified (strict, μ = 0) | Polish | Reference |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 400 | 801 | cuLoRADS 1e-10, L4 | 361 s | 124 / 1.32M | 41 | 386 MiB | 0.978666 | **0.97864408** | 2 s | CSDP 0.978645 |
| 400 | 801 | solver-rs f64, L4 | 55 s | 47 / 15,907 | 41 | — | 0.9786475 | — | — | CSDP 0.978645 |
| 1,600 | 3201 | solver-rs f64, L4 (old eigensolve), cold | 712 s, stopped | 21 / 2,356 | 51 | 1.0 GB | 0.990205 | — | — | none |
| 1,600 | 3201 | solver-rs f64, L40S, warm from the run above | 900 s, limit | 24 / 16,187 | 81 | 1.2 GB | 0.9748849 | **0.97479461** | 24 s | none |
| 1,600 | 3201 | cuLoRADS 1e-10, L40S | 1,841 s, limit | 74 / 306k | 81 | 2.1 GB | 0.978235 | 0.978233 | 32 s | none |
| 1,560 | 3121 | cuLoRADS 1e-10, L40S | 1,843 s, limit | 66 / 180k | 80 | 2.1 GB | no valid R | not certified (see below) | failed | none |
| 1,560 | 3121 | solver-rs f64, L40S, cold | 900 s, limit | 16 / 19,779 | 53 | 1.2 GB | no valid R | gap 0.49, not tried | — | none |
| 1,560 | 3121 | solver-rs f64, L40S, warm from cuLoRADS dual | 387 s, stopped | 12 / 7,509 | 80 | — | no valid R | gap 0.35, not tried | — | none |
| 1,560 | 3121 | solver-rs f64, L40S (HEAD 5edea42), cold | 4,671 s, stopped | 37 / 107,779 | 53 | — | no valid R | failed: k 1,362-1,584 at every checkpoint | gave up | none |
| 3,660 | 7321 | solver-rs f64, L4 (old eigensolve) | 424 s for 1 outer, stopped | 1 / 152 | 22 | 4.2 GB | — | — | — | none |

- **Sandwiches.** The 1,600-pixel strict certificate against the best
  1,600-pixel design (0.9431038) is consistent, with margin 0.035.
- **The 0.9659 design against every G1 certificate** (task 1): all 36
  certificates on the four G1 files are consistent. The smallest margin is
  0.01274, from CSDP on g1-modeconv-60x96. The useless ones (83.85, 978.69)
  are consistent too. The -pbjl rows pass, but -pbjl is not a relaxation of
  the physics, so they prove nothing. `runs/20261102T020000Z-cpu-g5a-sandwich-g1`.
- **cuLoRADS prints "Problem Solved" when it hits its time limit.** Both
  1,841 s runs printed it with DIMACS gap 3.8e-3 and 4e-4. The certifier is
  the only check that counts. On the 1,600-pixel run the raw c·y was 0.9614,
  because the trace multiplier came back negative (−5.4e-6). The R route
  repairs it to 0.978235, and pinning μ at 0 gives 0.978233.
- **The polish needs a nearly converged dual.** The null-space polish solves
  k(k+1)/2 equations in m unknowns. On the 1,600-pixel duals k was 0 or 1. The
  1,560-pixel cuLoRADS dual has k = 1,093 near-null directions, 1,090 of them
  negative (down to −6.6e-5). That gives 598k equations in 3,122 unknowns,
  which is overdetermined. It ran out of 128 GB on an r7a.4xlarge in 3.8 min.
  `runs/20261102T071500Z-r7a.4xlarge-g1-modeconv-60x96-d2-timing-null-polish`.

## Resolution: 400 against 1,600 pixels

| Grid | Pixels | Certified bound | Best design | Gap |
|---|---:|---:|---:|---:|
| h = λ/60 | 400 | 0.97864408 | 0.96591 (Julia L-BFGS) | 0.0127 |
| h = λ/120 | 1,600 | 0.97479461 | 0.94310 (our L-BFGS-B, seed 2) | 0.0317 |

- The G1 design mapped onto the fine grid (each pixel becomes a 2×2 block)
  has purity 0.9042. L-BFGS-B from that start reaches 0.9425. Three random
  starts reach 0.9420, 0.9398 and 0.9431. The fine grid resolves the
  in-material wavelength (λ/√11 ≈ 0.30 λ) with 36 points instead of 18, and
  the binary designs feel it.
- The bound fell by 0.0038-0.0043 and the design by 0.023. The gap between
  them widened from 0.013 to 0.032. One refinement step cannot say where
  either converges. λ/240 (6,400 pixels, n 12,801) is the next point. It
  needs the dense-G matrix-free path in solver-rs, because the SDPA file
  would hold about 3.3e8 entries.
- Our L-BFGS-B port uses the same objective scaling and stopping rule as
  PhysicalBounds.jl's heuristic_solve. It reproduces the Julia design's
  purity to 5e-15 and stays there on a warm start. From random starts it
  reaches 0.96588 at 400 pixels, against Julia's 0.96591. It uses one adjoint
  solve per gradient where the Julia code forms the full Jacobian.

## Larger squares

| Side | Pixels | Best design, grayscale | Best design, binary | Certified bound |
|---|---:|---:|---:|---|
| 1/3 λ | 400 | 0.96591 | 0.96590 | 0.97864 |
| 2/3 λ | 1,560 | 0.99284 | 0.98121 | none; relaxation ≈ 0.9980 (uncertified) |
| 1 λ | 3,660 | 0.99871 | 0.99641 | none |

At 1,600 pixels (2× resolution) the design is already near binary: grayscale
0.943104, binary 0.943097. That binary design sandwiches with the strict
1,600-pixel certificate, margin 0.0317.

Binarization (`modeconv_scale_design.py binarize`) thresholds at 0.5, then
runs L-BFGS-B on −purity + β Σθ(1 − θ) for β = 1, 4, ..., 1024 and keeps the
best thresholded design. Thresholding alone loses badly in the larger
squares: 0.572 at 1,560 px and 0.687 at 3,660 px. The penalty stages recover
0.9812 and 0.9964. Every value was re-evaluated in the pinned builder
environment, and each design holds only 0 and 1.
`runs/20261102T080000Z-g6e.xlarge-g5a-designs-binarized`.

**Binary designs alone beat the 400-pixel bound.** At 1,560 pixels the binary
design reaches 0.9812, against the certified 400-pixel bound of 0.97864. The
1,560-pixel design is a forward simulation in the same discretization, not a
bound. So a larger square beats the published region's certified ceiling
with a fabricable (0/1) design, at h = λ/60.

- The G1 design embedded in the larger squares, with waveguide pixels set to
  1 and the rest to 0, reproduces purity 0.9659064 to 5e-15 on both. That
  checks the larger instances' physics.
- The larger-square designs are grayscale: 23% (1,560 px) and 10%
  (3,660 px) of pixels are within 1e-3 of 0 or 1. The model allows
  intermediate contrast, so they are valid designs of this problem.
  Binarization would lower them.
- Blocker designs (`modeconv_scale_design.py blocker`, which minimizes output
  power) give the following tr(MX). Each is a lower bound on R:

  | Case | tr(MX) of the best blocker | R used |
  |---|---:|---:|
  | 400 px | 14 | 2300 (aux SDP 2,278) |
  | 1,600 px, 2× resolution | 47 | 3100 (aux SDP 3,015) |
  | 1,560 px, 2× side | 1.0e5 (still rising) | none valid |

  In the small square the relaxation's R sits far above any physical design.
  In the 2/3 λ square, physics alone already forces R ≥ 1e5. An identity
  repair would then cost 1e5 × δ, so a certificate within 1e-3 needs
  δ ≤ 1e-8 and an R that nobody has. Only strictly feasible certificates
  scale here.

The 1,560-pixel certificate failed both ways tried, so this square has no
bound yet:

- The null polish of the cuLoRADS dual is overdetermined (k = 1,093; see
  above).
- solver-rs warm-started from that dual (L40S, 1,800 s limit, stopped at its
  900 s prediction) only rebuilt its primal factor. `--warm-y` carries the
  dual, and the factor starts fresh. The dual objective went from 0.9951 to
  1.27, then back to about 1.003, and outer 12 had gap 0.35 after 387 s of
  solver time. `runs/20261102T072916Z-g6e.xlarge-g1-modeconv-60x96-d2-timing-solver-rs-gpu-f64`.
- What would work: a warm start that also takes cuLoRADS's primal factor
  (`primal_sdp` in out.mat), or a longer solver-rs run from cold (the
  1,600-pixel case needed about 45 outer iterations). At 219 s per outer
  that is about 2.5 h on an L40S.

**Cold 1,560-pixel run, the last attempt.** solver-rs HEAD 5edea42
(eigensolve fix, adaptive inner cap) ran on a g6e.xlarge (us-east-2) with a
12,600 s limit. Duals were checkpointed every 8 outer iterations (about
30 min), and each was certified R-free on the desktop as it landed. The run
is `runs/20261102T075340Z-g6e.xlarge-g1-modeconv-60x96-d2-timing-solver-rs-gpu-f64`.

- The primal converged. From outer 25 on, the primal objective held at
  0.99797 with primal infeasibility down to 7e-10. The smallest gap was
  1.6e-5, at outer 35.
- The dual did not. Its relative infeasibility stayed between 4e-6 and 6e-5
  from outer 21 to 37. ρ toggled between 168 and 336, and every inner solve
  hit the 4,000-step cap. At checkpoint 32 both blocks of F(y) sat at
  −4.6e-4, LP block included.
- No checkpoint polished. Checkpoints 8, 16, 24 and 32 had 1,584, 1,362,
  1,451 and 1,530 near-null directions, above the 150 the desktop polish
  accepts. A polish over that many directions is overdetermined anyway.
- I stopped it at 4,671 s of solver time (78 min of the 150 min
  prediction), after 16 outer iterations with no gain in dual feasibility.
- So 1,560 px has no certified bound. The relaxation value is about 0.9980.
  That is an uncertified estimate between the converged primal 0.99797 and
  the dual objectives of 0.9958 to 1.0007.
- Diagnosis: the inner L-BFGS solves are not accurate enough for the
  multiplier update to drive S to PSD. The 1,600-pixel run reached dual
  infeasibility 9e-9 under the same settings, so this instance is harder,
  plausibly because of the near-blocking directions that blow up R. Options:
  a tighter inner tolerance (`--inner-tol-rho` in 658b9d4), or recovering the
  dual from the converged primal factor by least squares on F(y)V = 0 and
  then polishing with k ≈ 53. solver-rs does not write V today.

## Timing

Device cost per inner iteration, solver-rs f64 on the L4, from
`timing.jsonl` (device kernels only):

| n | Entries | Rank at stop | ms per inner iteration |
|---:|---:|---:|---:|
| 801 | 1.29M | 41 | 2.03 |
| 3121 | 19.5M | 53 | 53.9 |
| 3201 | 20.5M | 51 | 56.5 |
| 7321 | 107.2M | 22 (first outer only) | 272 |

- Power law over n = 801, 3121, 3201: per-inner cost ∝ n^2.40. Entries grow
  as n^2.0, and rank roughly doubles over the same range. The n = 7321 point
  is at rank 22 in its first outer iteration, and it gives n^2.21.
- cuLoRADS per inner iteration: 0.27 ms at n = 801 (L4 361 s / 1.32M; L40S
  332 s / 1.21M). At n = 3201 it is 7.4 ms on the L4 (aux SDP) and 6.0 ms on
  the L40S (main). That is n^2.4 on the L4 and n^2.2 on the L40S.
- Iteration counts do not grow with n. solver-rs used 45 outer / 18.5k inner
  at n = 3201 (gap 1.1e-4) against 47 / 15.9k at n = 801. So time to a
  certificate scales with per-iteration cost, about n^2.4. The 55 s G1 solve
  predicts about 15 min at n = 3201 on the L4 and 6 min on the L40S. Two
  sizes are all the fit has for total time. The third and fourth points
  (3121 and 7321) did not converge, so the fit is per iteration, not per
  solve.
- **What broke the first predictions.** For n > 1024, solver-rs's λ_min ran a
  300-step single-thread Lanczos over the dense pattern of S. It took
  50 s per outer iteration at n = 3201 and 381 of the first 424 s at
  n = 7321, while the device did about 3 s of work per outer at n = 3201.
  The solver-rs session replaced it (commit 349d69a, warm-started threaded
  dense Lanczos): 1.2 s per outer at n = 3201. The adaptive inner cap now
  runs about 4,000 inner steps per outer. That puts the L40S run at 219 s per
  outer, almost all device time (45.8 ms per inner).
- cuLoRADS at n = 3201 on the L40S used its whole 1,841 s. At that point
  solver-rs had certified 0.97479 in 900 s warm (plus 712 s cold on the L4)
  and cuLoRADS only 0.97823. On these instances solver-rs with a strict
  polish is the faster route to a tight certificate.

## What the runs cost

| Slot | Pod | Use | $ |
|---|---|---|---:|
| scale | g6.2xlarge, 3.3 h | aux SDPs, killed cuLoRADS main, designs, CSDP probe | 3.26 |
| scale-rs, -rs2, -rs3 | g6.xlarge ×2, g6.2xlarge | first solver-rs runs | 0.92 |
| scale-e1, -e2, -e3 | g6e.xlarge ×3 (us-east-2) | cuLoRADS 1,600 / 1,560, one cancelled | 2.43 |
| scale-rs-e1, -rs-e2 | g6e.xlarge ×3 (us-east-2) | solver-rs with the new eigensolve | 2.48 |
| scale | r7a.4xlarge | failed polish at 1,560 px | 0.22 |
| scale | g6e.xlarge, 1.56 h (us-east-2) | cold 1,560 px run plus binarization | 2.92 |
| total | | | 12.23 |

The ledger lines are in `ledger.jsonl` under slots starting with `scale`.
The final total is in HANDOFF.

## Files

- `builder/modeconv_scale.py`: `selfcheck`, `aux`, `aux-certify --record`,
  `build [--timing-R]`. R values live in `builder/modeconv_scale_cases.json`.
- `builder/modeconv_scale_design.py`: `eval`, `transfer`, `lbfgs`, `blocker`,
  `gradcheck`.
- `archive/g5a/`: `rs_gpu.sh` (one solver-rs solve per pod),
  `culorads_pod.sh`, `gpu_queue.sh`, `run_info.py`, `null_polish_fast.py`
  (with `--zero` to pin the trace multiplier) and `polish.sh`.
- Runs: `runs/20261102T02*` to `runs/20261102T07*` with `g5a`, `120x192`,
  `d2` or `d3` in the name, and `runs/20261102T022000Z-g6.2xlarge-g5a-designs-lbfgs`.
