# solver-rs: make it first class?

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

2026-11-01, updated 2026-11-02 with the main session's G1/G2 results and two
CPU pod experiments ($0.04 in all). Ian approved first class on 2026-11-02.
Design in `docs/archive/solver-design.md`. Full tables in `docs/archive/solver-rs-conformance.md`.
Runs in `archive/solver-rs/runs/` and `runs/*-solver-rs-polish-*`.

## Recommendation, revised 2026-11-02

Make solver-rs first class, for the matrix-free solver that G5/G6 need.
Confidence 0.7. At 100 λ² no SDPA file can exist (about 2.6e11 nonzeros), and
cuLoRADS reads only files.

The polish tool stays as a component, but it is a convenience for G2–G4, not
their main value. Both falsifiers I named fired:

- **cuLoRADS with tight tolerance passes G2 alone.** With `--phase2Tol 1e-10`
  it certifies 0.978666 in 361 s on the L4. With 1e-8 it certifies 0.978709.
  The earlier "83,849" came from reading cuLoRADS's dual without its 1000×
  rescale (`archive/culorads/CONVENTIONS.md`). Rescaled, the default-tolerance run
  certifies 83.85. That is still useless, but not five orders off.
- **The weighted identity direction does not shrink R.** The relaxation
  contains points with tr X = 2278 (α² = 1770), so R_X alone is about 2300
  (`g1-weighted-identity.md`). The certificate floor R·δ stays. Only a tighter
  relaxation lowers it.

## Polish experiments on G1 (c8a.xlarge CPU pods)

Each run warm-starts solver-rs f64 (row scaling) from one dual and stops at a
target or after 40 outer iterations without a better predicted bound. Best
iterates were re-certified on the desktop and matched the pods' results to
1 ulp. CSDP certifies 0.978645.

| Start | Starting certificate | Best certified | Rel. to CSDP | Solver s to best |
|---|---:|---:|---:|---:|
| cuLoRADS `--phase2Tol 1e-8` | 0.978709 | **0.9786458** | 8.8e-7 | 24 |
| SCS eps 1e-4 | 1.054 | **0.978686** | 4.2e-5 | 16 |
| cuLoRADS `--phase2Tol 1e-10` | 0.978666 | 0.979173 (worse) | 5.4e-4 | 17 |
| cuLoRADS defaults (rescaled) | 83.85 | 0.979174 | 5.4e-4 | 107 |
| solver-rs best (desktop) | 0.979700 | 0.979086 | 4.5e-4 | 19 |
| cold start | — | 0.979317 | 6.9e-4 | 73 |

- Polishing the 1e-8 cuLoRADS dual gives the tightest certified G1 bound so
  far: 0.9786458, 8.8e-7 above CSDP. That beats cuLoRADS's own best
  (0.978666) and takes 24 s on one CPU core.
- The "plateau" near 0.97917–0.97932 in the runs above was mostly a stopping
  artifact. Those runs used residual tolerance 1e-6 and stopped on
  "converged" while δ ≈ 2e-8. Rerun at tolerance 1e-9 (c8a.4xlarge,
  `docs/archive/solver-rs-matrix-free.md`), a cold f64 run certifies **0.9786467** (1.8e-6
  above CSDP) in 171 s on one core. The polish of the 1e-8 cuLoRADS dual
  certifies 0.9786461. Bound and polish runs should use tolerance 1e-9.
- Fix shipped: the warm-start dual is now iteration 0 of the best-iterate
  tracking. A polish can no longer return a worse predicted bound than it was
  given (test `polish_keeps_a_good_input`).

The matrix-free Green's operator (`docs/archive/solver-rs-matrix-free.md`) reproduces the
file-based G1 bound: 0.9786470 cold, against 0.9786467 from the file. Its
operator agrees with the SDPA file to 1e-15 (GPU results: `docs/archive/solver-rs-gpu.md`). But its per-iteration cost is
60–350× a stored dense G_design at 400–6,400 pixels, because every apply
re-solves the waveguide background. So the matrix-free case for solver-rs now
rests on the field formulation (`sparse-certificate.md`), not on the Green's
form. Below about 20k pixels, dense G_design on a GPU is the efficient
operator.
## What was built

- `solver-rs` is a Rust crate: Burer–Monteiro augmented Lagrangian, L-BFGS
  with an exact quartic line search (LoRADS phase 1), and HALLaR-style
  eigenvector rank steps.
- The `SdpOperator` trait hides the data. The SDPA reader is one
  implementation, using cuLoRADS's union-pattern layout plus a dense GEMM
  path for dense blocks. A matrix-free operator would be another.
- Complex Hermitian blocks are native. The solver recovers them exactly from
  the builder's [[Re, −Im], [Im, Re]] embedding, and the y it returns
  certifies against the original file.
- Iterations run in f32 or f64. The dual is always f64.
- Every run writes `trace.jsonl`, `timing.jsonl` and `certify.jsonl`. The
  certifier CLI runs every N outer iterations. `solver-report` writes a
  summary and an SVG chart.
- 13 tests pass, covering the reader, the adjoint identity, complex against
  embedded, line search, determinism, rank steps, Lanczos against dense, and
  dense against sparse.

## Conformance

Summary of `docs/archive/solver-rs-conformance.md`, which covers 16 instances. CSDP's y
goes through the same certifier as ours.

| Case | solver-rs f64 certified, rel. to reference | CSDP certified, rel. | LoRADS / cuLoRADS (not certified unless stated) |
|---|---:|---:|---|
| G0, 4 instances | ≤ 1.5e-8 to the known answer | ≤ 1.9e-9 | LoRADS: 3 of 4; diverges to NaN on the LP-only instance |
| maxcut 50/100/200, phase 50/100/200 | ≤ 2.6e-7 to CSDP | reference | LoRADS: 6 of 6 in the final run; phase-50 timed out once |
| rankdef-30 (dependent rows) | 1.4e-8 | reference | LoRADS: ok |
| badscale-30, row scaling on | 5e-8 | reference | LoRADS: dual objective −1.7e8 |
| badscale-30, row scaling off | stalls; bound 5.3e11 | | |
| lowloss δ = 1e-1 / 1e-2 / 1e-3 / 1e-4 | 9e-8 / 2e-9 / 9.4e-6 / 9.4e-5 to the known answer | 9e-8 / 9.4e-7 / 9.4e-6 / 9.4e-5 | LoRADS: fails at every δ (dual objective about −1e8) |
| G1 `g1-modeconv-60x96` | **0.97970** (f64, 145 s); 0.98058 (f32); polish of cuLoRADS 1e-8 dual **0.9786458** | 0.978645 (19 min) | cuLoRADS L4: defaults 83.85, `--phase2Tol 1e-10` 0.978666 (361 s). LoRADS CPU: no result in 18.7 min |

- Determinism held throughout. Two deterministic f64 runs produced
  byte-identical `trace.jsonl`, `certify.jsonl` and `summary.json` on all 16
  instances.
- LoRADS wall times are not comparable with the others. It linked a
  multithreaded BLAS and used up to 16 cores. solver-rs and CSDP used one.
- The G1 CPU runs here ran on Ian's desktop before the rule that moves long
  solves to Sandbox CPU pods. Further G1-sized experiments go to a pod.

## Certified-bound stopping rule

Every outer iteration, the solver already has cᵀy and λ_min of each block of
F(y). Since F_ν = I on both G1 blocks, the certifier's result is predictable:
cᵀy + R·max(0, −min_b λ_min). On the 18 G1 certification points this
prediction sat 5e-7 to 1e-6 below the certified bound, every time. The
difference is the certifier's proof slack.

So the solver can stop when the predicted certified bound reaches the target,
then confirm with one certifier call. This is option 4 of
`docs/archive/certification-cost.md`, and it needs no new data. The same prediction
explains why G1's anytime bound oscillates between 0.9797 and 0.9817: δ moves
between 4.5e-7 and 1.3e-6, and R = 2300 multiplies it. The running best is
the anytime certified bound.

## Polish-and-certify tool design

- **Input:** SDPA file, metadata and any y. An optional primal factor is
  used when the solver provides one.
- **Warm start:** λ₀ = −y. The primal guess comes from complementary
  slackness: V₀ spans the eigenvectors of F(y) with the smallest eigenvalues.
- **End game:** f64 ALM iterations from solver-rs, with the residual-balanced
  ρ rule, plus eigenvector rank steps.
- **Stop:** when the predicted certified bound reaches the target, or when
  it stops improving over K outer iterations. Then the certifier runs, and
  the running-best y is kept.
- **Output:** y, certificate and trace, in the same run-directory format as
  solver-rs.

This is mostly a front end on code that exists. The warm-start path and the
stop rule are new.

## Per-iteration cost profile (CPU, single thread)

Share of solver time by kernel, over whole runs (`report.md` in each run):

| Kernel | G1 f64 (9.9 ms per inner iteration) | phase-200 embedded (631 µs) | phase-200 complex (417 µs) |
|---|---:|---:|---:|
| 𝒜x̄ SpMV | 31.5% | 1.4% | 1.1% |
| compressed outer product | 21.0% | 20.1% | 26.0% |
| 𝒜ᵀw SpMV | 14.5% | 0.8% | 0.5% |
| S·V | 12.9% | 8.9% | 11.8% |
| L-BFGS | 10.1% | 33.1% | 38.8% |
| λ_min(S) | 8.1% | 31.2% | 16.4% |
| untimed | 0.5% | 0.3% | 0.3% |

On G1 the two SpMVs over the 1.29M-entry SDPA matrix take 46% of the time.
Each Aᵢ there is a row of the dense Green's function plus diagonal terms. A
matrix-free operator replaces both SpMVs and the outer product with one
product G·V. On small sparse problems, L-BFGS vector work and the dense
eigensolve dominate. Both are cheap on a GPU.

The dense GEMM path for dense blocks cut the G1 outer product 4× and S·V
2.5×. Evidence: `archive/solver-rs/runs/bench-g1.jsonl`.

## Complex-native saving

All four kernels at matched rank: r complex columns against 2r real ones.
Best of 3 runs. Evidence: `archive/solver-rs/runs/bench-phase.jsonl`.

| n (complex) | rank | flops ratio | time ratio, f64 | factor memory | operator memory |
|---:|---:|---:|---:|---:|---:|
| 100 | 8 / 16 | 1.77× | 2.5× / 1.6× | 2.0× | 2.3× |
| 200 | 8 / 16 | 1.77× | 2.5× / 2.2× | 2.0× | 2.3× |
| 400 | 8 / 16 | 1.78× | 2.4× / 2.1× | 2.0× | 2.3× |

End to end, complex-native is 1.35–1.6× faster on phase-50/100/200. It ends
at a lower rank: 15 against 21 on phase-200. The certified bounds agree to
3e-8.

G1 does not benefit. The builder relaxes θ separately for the real and
imaginary coordinates and adds the Charnes–Cooper scale α, so the block has
odd size 801 and no Hermitian structure. The complex form
|2yᵢ − zᵢ|² ≤ |zᵢ|² from question 3 of `g1-formulation-questions.md` would
give the block Hermitian structure and tighten the bound. That is the case
where complex-native pays.

## f32 against f64: effect on the certified bound

| Instance class | Certified bound change, f32 against f64 |
|---|---|
| G0, maxcut, phase, rankdef | ≤ 3.3e-7 relative |
| lowloss δ = 1e-1, 1e-2 | 1e-6 to 1e-5 |
| lowloss δ = 1e-3 | f32 stalls. The line search loses q₂ to rounding. The bound is 1.7e11: valid but useless. |
| lowloss δ = 1e-4 | f32 hits max_outer; with row scaling it reaches 4.7e-4 |
| G1 | 0.98058 against 0.97970: +9e-4 |

f32 is safe because the certifier holds the guarantee. But it is not free.
On G1, f32 alone cannot reach the G2 line. The GPU design must therefore run
f32 iterations until they stall, then switch to f64 iterations for the end
game, which is the polish tool. The trace already detects the stall:
`inner_stalled` and `line_search_cap_hit`.

## Trace findings on the planted cases

- **lowloss-4** (near-singular, cond 1e4): outer iterations rise 12 → 13 →
  15 → 27 as δ goes 1e-1 → 1e-4, and inner iterations rise 81 → 5165. The
  certified error grows as R·t, where the trace bound R ≈ 10·tr X* ∝ 1/δ.
  CSDP lands within 1e-9 of the same certified number, so the certificate
  floor comes from the certificate itself.
- **badscale-30**: unscaled rows stall with the gap stuck at 1. Primal
  infeasibility falls while ρ climbs and the dual drifts. `--row-scaling`
  converges in 10 outer iterations.
- **rankdef-30**: dependent rows are harmless. The multipliers split across
  duplicate rows, and the certified bound matches CSDP to 1.4e-8.
- **G1, before the ρ fix** (`runs/g1-before-rho-fix`): ρ grew from 20 to
  1.4e9 while primal infeasibility fell from 1e-6 to 3e-16. The gap stayed
  at 2e-3, and every inner solve hit its cap. The cause was my ρ rule: it
  grew ρ whenever primal infeasibility failed to halve, even after it was
  below tolerance. Residual balancing fixed it. ρ now grows only while
  pinf > tol, and shrinks toward ρ₀ when the dual side lags. cuLoRADS's
  G1 failure looks similar from its log (ρ at its 5e3 cap, 2.76M inner
  iterations), but without its source I cannot confirm the cause.

## GPU port projection

Calibration: cuLoRADS averaged 0.2 ms per inner iteration on G1 in f64 on
the L4 (551 s for 2.76M inner iterations). My flop- and byte-count projection
for solver-rs's kernels was about 0.4 ms in f64. solver-rs measures 7.6 ms
per inner iteration on one CPU thread. So the GPU speedup to expect is
20–40× per inner iteration on G1.

- **f64 on the L4** is compute-bound (about 0.47 TFLOPS).
- **f32** is bandwidth- and launch-bound, at about 0.1 ms per inner
  iteration.
- **cudarc** (cuSPARSE SpMV/SpMM, cuBLAS GEMM, NVRTC for the outer product)
  is the path. It supports f32 and f64 in one codebase, so the f32 → f64
  switch is a type change.
- **wgpu** has no f64. f32 alone does not reach the G2 line on G1. wgpu
  would need double-float emulation for the end game. Not worth it.

What solver-rs buys over cuLoRADS:

- **G2/G3:** the polish tool turns any GPU dual into a certified bound near
  the CSDP value. solver-rs also answers G3 (is the GPU FP64-bound?) by
  construction, because it can switch precision. cuLoRADS cannot.
- **G4 (loss sweep):** warm starts across loss values (cuLoRADS reads files,
  so every point starts cold), the certified-bound stop rule, and a trace
  that shows where a point stalls. LoRADS fails every low-loss fixture on
  CPU. solver-rs f64 certifies all four.
- **G5 (size and rank sweep to 100 λ²):** the matrix-free operator. At G1's
  pixel density (3600 per λ²), 100 λ² means about 360k pixels and n ≈ 720k.
  No SDPA file can exist. The Pataki rank is about 1200, so V takes 3.5 GB in
  f32. That fits an L4.
- **G6 (benchmark table and 3D probe):** the same operator argument, plus
  native complex if the builder adopts the complex θ constraint.

## Ranked risks

1. **The certificate floor from the trace bound R.** The certified bound
   minus cᵀy equals R·δ. On G1 that is 0.00104 at R = 2300. On the low-loss
   fixtures R ∝ 1/δ_loss, so the dual accuracy needed grows as loss shrinks.
   Every solver hits this; CSDP hits it identically on lowloss-4. A tighter
   physical R (question 6 of `g1-formulation-questions.md`) cuts it in
   proportion, and so does the polish tool.
2. **First-order stall near lossless and in the dual end game.** Measured:
   inner iterations grow 64× from δ = 1e-1 to 1e-4, f32 fails at δ ≤ 1e-3,
   and on G1 δ stalls near 5e-7 when 4e-8 is needed. The 40% prior is partly
   realized. If the polish experiment fails, the end game needs second-order
   steps.
3. **Fragile ALM heuristics.** My first ρ rule broke G1, and cuLoRADS's
   defaults fail G1 too. Expect more such failures on G4–G6 instances. The
   trace is the mitigation, and it has already paid for itself once.
4. **Rank at the Pataki cap.** G1 sits at rank 41, which is the cap. At
   G5 a rank near 1200 drives memory.
5. **Reference fidelity.** LoRADS and cuLoRADS with defaults fail exactly
   the hard cases: LP-only, low-loss, badly scaled and G1. CSDP plus the
   certifier is the trustworthy reference.

## Open questions

1. **A tighter relaxation.** The certificate floor R·δ only falls if the
   relaxation bounds α. Two candidates: a lower bound on output power per unit
   of excitation, and the per-pixel equality from question 3 of
   `g1-formulation-questions.md`. A bounds expert should check both. The
   second also gives the block Hermitian structure, which is where
   complex-native pays.
2. **Ledger.** Pod runs are ledgered. Desktop CPU runs in `archive/solver-rs/runs/`
   are not, which matches the builder's practice for desktop solves.
