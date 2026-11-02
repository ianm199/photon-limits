# solver-rs: make it first class?

2026-11-01, updated 2026-11-02 with the main session's G1 and G2 results.
This was a CPU spike with no cloud spend. Design in `solver-design.md`. Full
tables in `solver-rs-conformance.md`. Runs in `solver-rs/runs/`.

## Recommendation

Make solver-rs first class. Build it in two stages.

1. **A polish-and-certify tool first, for G2–G4.** It takes any solver's y
   (cuLoRADS, SCS, solver-rs) and warm-starts an f64 end game from it. It
   stops on the certified bound, not on DIMACS residuals.
   `certification-cost.md` asks whether this tool alone captures most of the
   value. For G2–G4, yes. Confidence 0.75 after the G1 polish experiment:
   polishing SCS's dual reached the G2 line in 16 s.
2. **The matrix-free GPU solver second, for G5/G6.** This is where a full
   custom solver is required. Confidence 0.7. At 100 λ² no SDPA file can
   exist (about 2.6e11 nonzeros), and cuLoRADS reads only files.

Evidence for stage 1:

- cuLoRADS with defaults fails G1 on the L4. It reports "solved" after 551 s
  and 2.76M inner iterations. Its y has cᵀy = 83,838 and λ_min(F(y)) =
  −3.9e-3, so it certifies only to 83,849. Evidence:
  `runs/20261102T003035Z-L4-g1-modeconv-60x96-culorads/`.
- solver-rs on one CPU thread certifies 0.97970 on the same instance in
  145 s.
- CSDP certifies 0.978645 in 19 min. solver-rs is 1.06e-3 above that. The
  gap is the identity-direction cost R·δ, with R = 2300 and δ stalling
  between 4.5e-7 and 1.3e-6. The G2 pass line needs δ ≤ 4e-8.
- So the missing piece for every first-order solver on this instance is the
  f64 dual end game. That end game is the polish tool.

## Polish experiment on G1 (2026-11-02, c8a.xlarge CPU pod, $0.02)

Four solver-rs runs on `g1-modeconv-60x96`, f64 with row scaling. Each
stopped at the G2 line or after 40 outer iterations without a better
predicted bound. The best iterate of each run was re-certified on the
desktop with the same certifier source and matched the pod's result to
1 ulp. Runs: `runs/20261102T012928Z-c8a.xlarge-*-solver-rs-polish-*`.

| Start | Starting certificate | Best certified | Rel. to CSDP 0.978645 | Solver s to best |
|---|---:|---:|---:|---:|
| SCS eps 1e-4 dual | 1.054 | **0.978686** (G2 line reached) | 4.2e-5 | 16 |
| cuLoRADS run A dual | 83,849 | 0.979174 | 5.4e-4 | 112 |
| solver-rs best dual (desktop) | 0.979700 | 0.979086 | 4.5e-4 | 19 |
| cold start | — | 0.979317 | 6.9e-4 | 73 |

- Polishing a near-optimal dual works. The SCS dual is close in both
  objective and structure, and the polish drove δ to 2.9e-10 in 16 outer
  iterations.
- From a poor or cold start, the first-order end game plateaus at δ ≈ 2e-8.
  At R = 2300 that adds about 5e-4. That is still 3 orders of magnitude
  better than cuLoRADS alone (83,849 → 0.97917), but it misses the G2 line.
- So "GPU solver + polish + certifier" passes G2 when the GPU dual is close,
  as SCS's is. A cuLoRADS dual with `--phase2Tol 1e-8` is the case still
  untested.
- The weighted identity direction (`g1-weighted-identity.md`) would make the
  plateau harmless. At R_ε ≈ 12, δ = 2e-8 costs about 2.4e-7. All four runs
  would then pass the line.

What would change my mind:

- **Polish from a good GPU dual.** If a cuLoRADS dual with `--phase2Tol 1e-8`
  polishes only to the 5e-4 plateau, as run A did, and the weighted R_X comes
  out large, then the end game needs second-order steps: Newton-CG inside the
  ALM, or an interior point method with a Krylov solver.
- **cuLoRADS with tight tolerance alone.** If cuLoRADS with
  `--phase2Tol 1e-8` reaches the G2 line on its own, stage 1 shrinks to a
  convenience. Then matrix-free scale is the only reason for solver-rs.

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

Summary of `solver-rs-conformance.md`, which covers 16 instances. CSDP's y
goes through the same certifier as ours.

| Case | solver-rs f64 certified, rel. to reference | CSDP certified, rel. | LoRADS / cuLoRADS (not certified unless stated) |
|---|---:|---:|---|
| G0, 4 instances | ≤ 1.5e-8 to the known answer | ≤ 1.9e-9 | LoRADS: 3 of 4; diverges to NaN on the LP-only instance |
| maxcut 50/100/200, phase 50/100/200 | ≤ 2.6e-7 to CSDP | reference | LoRADS: 6 of 6 in the final run; phase-50 timed out once |
| rankdef-30 (dependent rows) | 1.4e-8 | reference | LoRADS: ok |
| badscale-30, row scaling on | 5e-8 | reference | LoRADS: dual objective −1.7e8 |
| badscale-30, row scaling off | stalls; bound 5.3e11 | | |
| lowloss δ = 1e-1 / 1e-2 / 1e-3 / 1e-4 | 9e-8 / 2e-9 / 9.4e-6 / 9.4e-5 to the known answer | 9e-8 / 9.4e-7 / 9.4e-6 / 9.4e-5 | LoRADS: fails at every δ (dual objective about −1e8) |
| G1 `g1-modeconv-60x96` | **0.97970** (f64, 145 s); 0.98058 (f32) | 0.978645 (19 min) | cuLoRADS L4 defaults: certified 83,849 after 551 s. LoRADS CPU: no result in 18.7 min |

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
`certification-cost.md`, and it needs no new data. The same prediction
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
2.5×. Evidence: `solver-rs/runs/bench-g1.jsonl`.

## Complex-native saving

All four kernels at matched rank: r complex columns against 2r real ones.
Best of 3 runs. Evidence: `solver-rs/runs/bench-phase.jsonl`.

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

## Decisions for Ian

1. **The polish experiment.** It runs on a Sandbox CPU pod for under an hour
   (cents against the cap): polish SCS's and cuLoRADS's G1 duals and see
   whether they reach the G2 line. Should this session run it, or the main
   session, which owns the pods?
2. **Matrix-free inputs from the builder.** G5+ needs an operator
   description (G, b, design mask, R) alongside SDPA. The builder belongs to
   another agent.
3. **Ledger.** solver-rs runs live in `solver-rs/runs/` and are not in
   `ledger.jsonl`, because this task was scoped to `solver-rs/` and `docs/`.
   Should CPU solver-rs runs be ledgered?
4. **Complex θ.** Adopting question 3 of `g1-formulation-questions.md`
   tightens the bound and makes complex-native pay. Should the builder make
   it a variant?
