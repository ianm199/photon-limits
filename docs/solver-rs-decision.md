# solver-rs: make it first class?

2026-11-01. CPU spike, no cloud spend. Design in `solver-design.md`. Full
tables in `solver-rs-conformance.md`. Runs in `solver-rs/runs/`.

## Recommendation

Make solver-rs first class as the solver for G4–G6. Keep cuLoRADS as the
G2/G3 baseline.

- Confidence 0.7 that a custom solver is required for G5/G6. The reason is
  structural. G1's SDPA file is 45 MB for 400 pixels, and its size grows with
  the square of the pixel count. At 100 λ² no SDPA file can exist, so some
  solver must take a matrix-free Maxwell operator. cuLoRADS takes only files.
- Confidence 0.55 that solver-rs beats cuLoRADS on G4, the loss sweep. The
  evidence is a CPU comparison with LoRADS, which is cuLoRADS's algorithm. It
  is not a GPU measurement.

What would change my mind:

- If cuLoRADS on the L4 pod certifies the G4 sweep down to loss 1e-4 with
  default settings, solver-rs buys nothing before G5. Then I would defer it
  until G5. LoRADS on CPU fails the same kind of sweep at loss 1e-2 (see
  Conformance), so this is the cheapest falsifier. It costs one pod session.
- If solver-rs needs more than 10× the inner iterations at loss 1e-4 as at
  1e-1 on a G1-sized low-loss instance, even after preconditioning, the
  first-order method is wrong for the low-loss end. Then the end game needs
  a second-order method: Newton-CG inside the ALM, or an interior point
  method with a Krylov solver. On the 30×30 fixture the ratio is already 64×
  without preconditioning.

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

| Case | solver-rs f64 certified, rel. to reference | CSDP certified, rel. | LoRADS (not certified) |
|---|---:|---:|---|
| G0, 4 instances | ≤ 1.5e-8 to the known answer | ≤ 1.9e-9 | 3 of 4; diverges to NaN on the LP-only instance |
| maxcut 50/100/200, phase 50/100/200 | ≤ 2.6e-7 to CSDP | reference | 5 of 6; phase-50 times out at 60 s on the first run |
| rankdef-30 (dependent rows) | 1.4e-8 | reference | ok |
| badscale-30, row scaling on | 5e-8 | reference | dual objective −1.7e8 |
| badscale-30, row scaling off | stalls; bound 5.3e11 | | |
| lowloss δ = 1e-1 / 1e-2 / 1e-3 / 1e-4 | 9e-8 / 2e-9 / 9.4e-6 / 9.4e-5 to the known answer | 9e-8 / 9.4e-7 / 9.4e-6 / 9.4e-5 | fails at every δ (dual objective about −1e8) |
| G1 mode converter | best certified **0.97970** (f64), 0.98058 (f32) | not run (45 MB instance) | no result after 18.7 min on 16 BLAS threads; stopped by hand |

LoRADS wall times are not comparable with the others. It linked a multithreaded BLAS and used up to 16 cores, while solver-rs and the CSDP runs here used one. So the tables compare LoRADS on outcome only.

Determinism held throughout. Two deterministic f64 runs produced
byte-identical `trace.jsonl`, `certify.jsonl` and `summary.json` on all 16
instances.

The G1 number is a certified upper bound on mode-conversion purity for this
relaxation. Stanford's paper reports 0.981. The builder's exploratory CSDP
solve, without the trace constraint, got 0.978642. That solve was not
certified.

- The bound took 160 outer and about 13,600 inner iterations. That was 145 s
  of single-threaded CPU solver time.
- The certifier's shift along the identity direction added 0.00104 to the
  final certificate. That is R·t with R = 2300 and t = 4.5e-7. Evidence:
  `solver-rs/runs/g1/f64-scaled/cert_best.json`.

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
2.5×. Evidence: `solver-rs/runs/bench-g1.jsonl`, against the sparse path
measured before it.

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
odd size 801 and no Hermitian structure. The complex path matters for
formulations that keep θ complex. That is a builder choice, listed below.

## f32 against f64: effect on the certified bound

| Instance class | Certified bound change, f32 against f64 |
|---|---|
| G0, maxcut, phase, rankdef | ≤ 3.3e-7 relative |
| lowloss δ = 1e-1, 1e-2 | 1e-6 to 1e-5 |
| lowloss δ = 1e-3 | f32 stalls. The line search loses q₂ to rounding. The bound is 1.7e11: valid but useless. |
| lowloss δ = 1e-4 | f32 hits max_outer; with row scaling it reaches 4.7e-4 |
| G1 | 0.98058 against 0.97970: +9e-4 |

f32 is safe because the certifier holds the guarantee. But it is not free.
On well-conditioned problems it costs nothing measurable. Near lossless it
costs the bound. The GPU design must therefore run f32 iterations until they
stall, then switch to f64 iterations for the end game. The trace already
detects the stall: `inner_stalled` and `line_search_cap_hit`.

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
  pinf > tol, and shrinks toward ρ₀ when the dual side lags. The trace made
  this a five-minute diagnosis.

## GPU port projection

These are estimates, not measurements. The L4 offers about 30 TFLOPS in
FP32, about 0.47 TFLOPS in FP64 (1/64 rate) and 300 GB/s of bandwidth.

- One G1 inner iteration moves about 45 MB: 𝒜 twice, plus the dense S.
- In f64 it is compute-bound: 166 MFLOP at 0.47 TFLOPS is about 0.4 ms,
  against 7.6 ms measured on CPU.
- In f32 it is bandwidth- and launch-bound, at about 0.1 ms.
- A G1 solve takes about 15k inner iterations: projected 6 s in f64 and
  1.5 s in f32, against 145 s on CPU.
- **cudarc** (cuSPARSE SpMV/SpMM, cuBLAS GEMM, NVRTC for the outer product)
  is the path. It supports f32 and f64 in one codebase, so the f32 → f64
  switch is a type change.
- **wgpu** has no f64. The measurements above show f32-only iteration fails
  near lossless. wgpu would need double-float emulation for the end game.
  Not worth it.

What solver-rs buys over cuLoRADS:

- **G4 (loss sweep):** warm starts across loss values. cuLoRADS reads files,
  so every sweep point starts from scratch. It also gets a stop rule in
  certified terms (stop when the running-best certified gap reaches the
  target), and a trace that shows where a sweep point stalls. LoRADS fails
  every low-loss fixture on CPU. solver-rs f64 certifies all four.
- **G5 (size and rank sweep to 100 λ²):** the matrix-free operator. At G1's
  pixel density (3600 per λ²), 100 λ² means about 360k pixels and n ≈ 720k.
  A dense Green's function would need about 2.6e11 nonzeros, so no SDPA file
  can exist. The Pataki rank is about 1200, so V takes 3.5 GB in f32. That
  fits an L4.
- **G6 (benchmark table and 3D probe):** the same operator argument, plus
  native complex for formulations that keep θ complex. That saves about 2×
  time and memory at matched rank.
- **G3 (is the GPU FP64-bound?):** solver-rs answers it by construction.
  cuLoRADS cannot switch precision.

## Ranked risks

1. **The certificate floor from the trace bound R.** The certified bound
   minus cᵀy equals R·t. On G1 that is 0.00104 with R = 2300. On the
   low-loss fixtures R ∝ 1/δ, so the dual accuracy needed grows as loss
   shrinks. Every solver hits this; CSDP hits it identically on lowloss-4.
   Mitigations: a tighter physics R from the builder, or a solver-side dual
   repair that moves y along cheaper PSD directions than I.
2. **First-order stall near lossless.** Measured: inner iterations grow 64×
   from δ = 1e-1 to 1e-4, f32 fails at δ ≤ 1e-3, and G1 inner solves hit
   their cap for stretches. The 40% prior is partly realized. f64 still
   converges at these sizes, and f32 alone does not. Mitigations: a change
   of variables from the known operator (the fixture's B^{-1/2} is the toy
   version), a second-order end game, and the f32 → f64 switch.
3. **Fragile ALM heuristics.** The first ρ rule broke G1. Expect more such
   failures on G4–G6 instances. The trace is the mitigation, and it has
   already paid for itself once.
4. **Rank at the Pataki cap.** G1 sits at rank 41, which is the cap. At
   G5 a rank near 1200 drives memory.
5. **Reference fidelity.** LoRADS with defaults fails 6 of the 16 instances
   in the final run: LP-only, all four low-loss and badscale. phase-50 also
   timed out in an earlier run. CSDP
   plus the certifier is the trustworthy reference. LoRADS conformance is
   weakest exactly where G4 lives.

## Decisions for Ian

1. **Matrix-free inputs from the builder.** G5+ needs an operator
   description (G, b, design mask, R) alongside SDPA. The builder belongs to
   another agent.
2. **Ledger.** solver-rs runs live in `solver-rs/runs/` and are not in
   `ledger.jsonl` or `bounds/runs/`, because this task was scoped to
   `solver-rs/` and `docs/`. Do you want CPU solver-rs runs ledgered?
3. **Metadata mismatch.** The builder's G0 JSON carries `sha256`, and the
   certifier requires `sdpa_sha256`. G1's JSON has both. solver-rs writes an
   adapter file per run. Fix it in the builder?
4. **Complex θ.** G1 relaxes Re and Im of θ separately, which blocks the
   complex-native path. Keeping θ complex is tighter physics, and it is the
   case where complex-native pays. Worth a builder variant?
5. **G1 gate.** solver-rs certifies 0.97970 on G1. Does that count toward
   G1 alongside the builder's CPU reference, or stay a solver-rs data point?
