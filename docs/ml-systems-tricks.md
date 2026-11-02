# ML-systems and mixed-precision tricks for the bounds pipeline

2026-11-02. Research and design only. No code changed, no pods launched.
Sources were checked on 2026-11-02; the list at the end marks which ones I
opened and which I cite from memory. Prices come from the AWS Pricing API
(us-east-1, on-demand Linux), queried on 2026-11-02.

## Summary

- **The G6a certificate is accuracy-bound.** The builder found that the dense
  form's identity direction needs θ = 0 above L = 0.5λ, which gives R about
  1e9 at 0.5λ and more at larger L (HANDOFF, 2026-11-02, builder warning).
  The certificate loses R × slack. At 7λ, a 1e-3 relative bound allows a
  total slack of about 2.3/R in eigenvalue units: 2.3e-9 at R = 1e9. Any trick
  that buys speed with witness accuracy fails that budget. The useful tricks
  buy accuracy cheaply or remove memory.
- **Top three, all on the certificate path:**
  1. A blocked, multithreaded dense certificate with a fixed reduction order.
     The existing code paths are single-threaded scalar loops and would take
     days at n = 78,401.
  2. An error-free residual using the Ozaki scheme with fp64 slices. It cuts
     the residual's rounding bound from about 1e-8, which is over budget, to
     about 1e-13. It also makes the threaded residual deterministic.
  3. A translation-invariant G stored as a kernel table and recomputed on
     demand. G drops from 98 GB to about 5 MB. The certificate needs RAM for
     the factor only. The solver gets an exact FFT operator for its fp64 end
     game.
- With those three, the 7λ certificate projects to 30–50 minutes on a CPU
  pod for about $4–6. 160,000 pixels in the dense LDOS form projects to 2–4
  hours for $17–31 on a 768 GB pod. At that size the certificate stops being
  the wall. The solver's δ ≤ 2.3/R end game and the growth of R become the
  wall.
- The solver tricks matter less at 7λ. Removing syncs and host round trips
  fixes the 5.3 ms against 0.9 ms gap, which pays on G1–G5 sweeps. PrecGD
  targets the low-loss stall. A block LOBPCG seeded with the primal factor
  replaces dense eigensolves for λ_min.
- Five candidates do not transfer: a low-precision Cholesky witness,
  bf16/fp8 storage of G in the end game, NVMe streaming for the solver,
  multi-GPU certification at 7λ, and Shampoo/SOAP. The arithmetic is in
  "Tricks that do not transfer".

## The precision budget sets the rules

The certifier proves λ_min(F(y)) ≥ −δ' and raises y_ν to cover it. The
certified bound pays R × δ', where R = c_ν / λ_min(F_ν). The proof slack
inside δ' has four parts. Each must stay under the budget.

| R, measured | Instance | Source |
|---:|---|---|
| 2,300 | g1-modeconv-60x96 | certification-cost.md |
| 1.15e6 | g4-ldos-L0p5-imchi4 (θ = −0.049) | instances/g4-ldos-L0p5-imchi4.json |
| about 1e9 | dense LDOS, θ = 0, L = 0.5λ, Im χ = 1e-4 | builder warning in HANDOFF |
| 1.37e8 / 4.6e10 | field form L = 2, Im χ = 1e-2 / L = 1, Im χ = 1e-4 | instances/g5b-*.json |

The budget at 7λ: Princeton's dashed bound is about 2,140 at 6λ
(g5b-princeton-reference.md). With sense.scale near 0.92, 1e-3 of η is about
2.3 in objective units. So the total slack must stay below 2.3/R. That is
2.3e-9 at R = 1e9 and 2.3e-10 at R = 1e10. R at 7λ is not yet known.

| Slack source at n = 78,401 (complex) | Size | Within 2.3e-9? |
|---|---|---|
| Margin rule 2^-30 · max\|F(y)\| | 9.3e-10 · max\|F\| | Yes if max\|F\| ≲ 1, but it uses about 40% of the budget |
| Assembly rounding, a few terms per entry | about u · \|\|F\|\|, about 1e-15 | Yes |
| fp64 residual rounding bound γ_k(\|H\| + \|L\|\|L\|ᴴ) | Measured 1.16e-12 total proof slack at n = 801 (G4 certificate). It grows as n^1.75 to n². Projection: 3e-9 to 1.2e-8 | **No** |
| True residual of an fp64 witness | about 1e-14 to 1e-13 · \|\|F\|\| | Yes |
| True residual of an fp32 witness | at least u₃₂ · \|\|F\|\| = 6e-8 · \|\|F\|\|, typically √n times that | **No**, 25× over before any growth |
| TF32 / bf16 / FP8 witness | 5e-4 / 4e-3 / 6e-2 · \|\|F\|\| | No, by 5–8 orders |

Two conclusions follow. The witness factor must have fp64-quality backward
error. The residual check must be more accurate than plain fp64 summation.

The margin rule sits in the certifier's correction step. At R = 1e9 it costs
about 0.9 · max|F| in objective units. That is small against η ≈ 2,000, and
fatal against η ≈ 1.65 at 0.5λ. The certifier owner should tie the margin
to the target slack.

## Ranked tricks

Effort: S is under a day of agent work, M is one to three days, L is longer.
"Rigor" says what the trick does to the certificate's guarantee.

| # | Trick | Stage | Expected gain | Effort | Rigor | Owner |
|---:|---|---|---|---|---|---|
| 1 | Blocked, threaded dense certificate with a fixed tile order | certificate factor and residual | Days to about 30–50 min at 7λ on 96 cores | M | Neutral. Same per-tile γ bounds; the witness stays untrusted | certifier |
| 2 | Ozaki-scheme error-free residual (fp64 slices, exact slice products) | residual check | Rounding bound about 1e-8 to about 1e-13; deterministic under threads; about 6× a plain fp64 residual | M | Tightens. Adds about 200 lines of slicing code to the trusted base | certifier |
| 3 | Translation-invariant G as a kernel table; recompute instead of store | G storage, F assembly, solver operator | G 98 GB to 5 MB; certificate RAM about 300 GB to 98 GB; solver G apply 7.4e12 to 8.6e9 flops per inner iteration (r = 50) | M | Neutral if the table is the instance. Physics fidelity needs a check against the PML G | builder, solver-rs, certifier |
| 4 | PrecGD right preconditioner (VᴴV + ηI)⁻¹ in the inner solve | solver, low-loss stall | If the stall comes from κ(X*): lowloss-4 inner iterations 5,165 to the low hundreds. Unknown otherwise | S | None | solver-rs |
| 5 | Device-resident inner loop: no per-kernel sync, line search and L-BFGS on the device, CUDA Graph capture, merge-path SpMV | solver, G1–G5 sizes | G1 5.3 ms to 0.3–0.9 ms per inner iteration; G1 end to end 226 s to about 20 s with a device f64 polish | M | None | solver-rs |
| 6 | Block LOBPCG for λ_min, seeded with the primal factor V, fp64 matvecs | in-solve λ_min, certifier shift | A dense eigensolve at 78k (about 5e15 flops) becomes tens of matvecs | S–M | None. An estimate only picks the shift | solver-rs, certifier |
| 7 | Draft operator: a cheap approximate G for the f32 phase, exact G for the polish | solver | Only needed if trick 3 is rejected: FFT draft is about 5× cheaper than a sparse-LU apply of the PML G | S | None | solver-rs |
| 8 | Coarse-to-fine and L-continuation warm starts | solver outer loop | 2–5× fewer outer iterations (guess) | S | None | solver-rs |
| 9 | Several sweep instances per GPU | G4/G5 sweep throughput | 3–5× throughput where kernels are launch-bound | S | None | solver-rs |
| 10 | Ozaki fp64 emulation on tensor cores (cuBLAS ADP, GEMMul8) | dense GEMMs off-CPU, witness on GPU | Pays only past 160k pixels or on GPU-only hosts | L | Neutral for the witness | later |

### 1. Blocked, threaded, fixed-order dense certificate

**Source.** Tiled Cholesky and GEMM with static tile schedules: SLATE
(Gates et al., SC19) and PLASMA/DPLASMA. ML runtimes use the same idea for
deterministic reductions: fix the tile-to-thread map and the reduction order.

**Mapping.** The certifier today has two matrix paths (certifier/src/bound.rs):

- n ≤ 1000: faer dense LLT plus a dense eigensolve for the estimate.
- n > 1000: AMD ordering, faer supernodal LLT with `Par::Seq`, bisection on
  the shift, and `residual_bound`, a scalar column loop that also sums
  |l_ik l_jk| for the bound.

faer is built without rayon. At n = 78,401 complex, one factor is
(4/3)n³ = 6.4e14 real flops. The residual is about the same, plus the
|L||L|ᴴ sum. Single-threaded faer at about 50 GFLOP/s takes about 3.6 h per
attempt, and bisection makes several attempts. The scalar residual loop at
1–2 GFLOP/s takes 4–7 days. The G6a plan's "minutes to tens of minutes on 96
cores" holds only for a rewritten dense mode.

The dense mode should do four things:

- Factor the witness with faer `Par::rayon`, or with an own tiled right-looking
  Cholesky. Determinism of the witness affects only byte-identical output.
  Pin the thread count and tile map if byte-identical output stays a goal.
- Compute the residual with an own tiled kernel. Each tile sums in a fixed
  order, so the γ_k bound per entry holds as now.
- Pick the shift from a cheap estimate (trick 6). Each failed attempt costs
  up to 6.4e14 flops. A Cholesky that hits a negative pivot at column k has
  spent only about (k/n)³ of the full cost, so abort early.
- Assemble F(y) straight into the factor buffer and factor in place.
  Regenerate F tiles during the residual pass (trick 3).

**Gain.** r7a.24xlarge has 96 Zen 4 cores (EPYC 9R14, up to 3.7 GHz). Peak
fp64 is about 5 TFLOPS (estimate: 96 × 3.3 GHz × 16 flops per cycle). Zen 4
issues two multiplies and two adds per cycle, so the README's no-FMA rule
costs no peak. Witness at 50% of peak: about 4 min. Plain residual at 30%:
about 7 min. With trick 2 the residual is about 6× that.

**Rigor.** Unchanged. The bound is per entry and does not depend on which
thread computed it.

### 2. Error-free residual with the Ozaki scheme

**Source.** Ozaki, Ogita, Oishi and Rump (Numer. Algorithms 59, 2012) split
each matrix into slices whose products are exact in fp64. The scheme was
built for verified computing. Mukunoki et al. (ISC 2020) moved it onto tensor
cores and showed that it is reproducible. Ozaki-II (arXiv 2504.08009) and
NVIDIA's ADP (arXiv 2511.13778, cuBLAS in CUDA 13.0 Update 2) are the current
GPU forms.

**Mapping.** Scale each row of L by a power of two. Split it into 4 slices of
17 bits. A slice product sums 2n = 156,802 products of 34-bit integers, so
every partial sum fits in 53 bits and every slice GEMM is exact in any order.
Keep the pairs with p + q ≤ 5. Hermitian symmetry leaves 6 distinct lower-
triangle GEMMs. The dropped pairs and the last slice give a truncation bound
from the slice magnitudes. The final sum of a few exact terms and −H costs a
few u per entry. The γ_n factor, which grows with n, disappears.

**Gain.** The rounding bound falls from 3e-9–1.2e-8 (projected) to about the
true residual, 1e-14–1e-13 · ||F||. That fits a budget of 2.3e-9 at R = 1e9,
and down to about R = 1e11. Cost: 6 × 6.4e14 = 3.8e15 flops, about 40 min at
1.5 TFLOPS sustained on r7a.24xlarge, or about 20 min on Zen 5 (r8a.24xlarge,
$7.67/h). Exact slice products make the threaded result independent of
scheduling, so trick 1 keeps byte-identical output for free.

**Rigor.** Tighter bound, same proof. The trusted base gains the slicing
code. It keeps IEEE fp64 add and multiply. A compensated dot product
(Ogita, Rump and Oishi, SISC 2005) is the alternative. It costs about 4× with
FMA or about 10× with Dekker splitting, and the README excludes FMA today.

**GPU variant, rejected for now.** Ozaki-II on int8 tensor cores computes the
same exact products about 10–100× faster. It would add GPU integer GEMM
hardware and library correctness to the trusted base. At 7λ the CPU residual
takes under an hour, so the trust cost buys nothing yet.

### 3. Translation-invariant G: recompute instead of store

**Source.** FlashAttention (Dao et al., arXiv 2205.14135) recomputes attention
tiles in fast memory instead of storing the n² matrix. Activation
checkpointing (Chen et al., arXiv 1604.06174) trades recompute for memory.

**Mapping.** The G6a plan stores G (98 GB), assembles F(y) (98 GB) and holds
the factor (98 GB). The builder's ldos_g.py writes G from LU columns of the
PML grid operator M. That G is nearly translation-invariant. It differs from
a shift-invariant kernel only through the PML box, at about 1.5e-6 relative
(G4 metadata: rho_vac and G0 move 1.5e-6 with a larger margin and PML).

Define the G6a instance by a kernel table instead: G_ij = g(x_i − x_j).
Take g from one point-source solve on a box of side 2L plus margins, and
symmetrize it. The table holds (2·280 − 1)² ≈ 313,600 complex values, about
5 MB in fp64, with its own sha256. Then:

- **Certifier.** Every F(y) entry is −½(d_i G_ij + conj(d_j G_ij)) plus
  diagonal terms, so a tile is a few flops per entry from the table, by exact
  indexing. Memory is the factor alone: 98 GB full, or 49 GB packed lower.
  The residual pass regenerates each F tile. The 768 GB pod becomes an
  r7a.12xlarge (384 GB, $3.65/h) or smaller.
- **Solver.** G·V is r FFT convolutions on a 560 × 560 grid. Per inner
  iteration (three G applies, r = 50) that is about 8.6e9 flops against
  7.4e12 for a dense complex GEMM. Measured cuFFT on the L4 was 136 µs per
  convolution at 389k points (solver-rs-gpu.md), so about 16 ms per inner
  iteration in f32. FFTs are bandwidth-bound, so fp64 costs a few times more
  on the L4 instead of 64×. The fp64 end game, which needs an exact operator,
  stays on the GPU.
- **Builder.** ldos_g.py needs 78,400 LU solves and a 98 GB file at 7λ. The
  table needs one solve.
- **λ_min.** F(y)·v is two convolutions, so Lanczos and LOBPCG are cheap
  (trick 6).

The dense fallback is worse on every axis. A dense fp32 complex G is 49 GB
and does not fit an L4 (24 GB) or an L40S (48 GB). A dense fp64 end game on
96 CPU cores costs about 3 s per inner iteration, so 8 h per 10^4 iterations.

**Why recomputing from the Hankel kernel needs a change.** solver-rs's g1 operator uses a
Hankel-function kernel from the integral-equation discretization. The G4 and
G6a instances use the FDFD lattice with a PML. Those are different matrices.
An operator that is 1e-6 off leaves δ about 1e-6 · |d| · ||G|| in the dual,
which R ≥ 1e9 turns into a useless bound. The fast operator must be exact
for whatever G the certifier checks. The kernel table makes that true.

**Rigor.** Neutral. The table is the instance, read as binary64 values, and
assembly by indexing adds no error. Two risks need checking:

- Passivity: λ_min(Asym G_table) must stay above −4e-6 so that F_ν stays
  positive definite at θ = 0. The certifier refuses otherwise.
- Physics: the bound must agree with the PML instance at small L.

### 4. PrecGD for the low-loss stall

**Source.** ScaledGD (Tong, Ma and Chi, JMLR 2021, arXiv 2005.08898)
preconditions the factor gradient by (VᵀV)⁻¹. Its rate does not depend on
κ(X*). PrecGD (Zhang, Fattahi and Zhang, JMLR 24, 2023, arXiv 2206.03345)
uses (VᵀV + ηI)⁻¹ with η tied to the residual. It keeps a linear rate when
the rank is overparameterized. The paper is about Burer–Monteiro with a
global optimality certificate, which is our setting.

**Mapping.** Use V ↦ ∇L(V)(VᴴV + ηI)⁻¹ as the initial inverse Hessian in
L-BFGS, or as a per-iteration change of variables. Cost: an r × r Gram
matrix and solve, O(nr² + r³), far below one operator apply. The exact
quartic line search works along any direction, so it is unchanged.

**Gain.** solver-rs-decision.md measured inner iterations rising 81 to 5,165
on lowloss-4 as δ_loss goes 1e-1 to 1e-4. There the trace bound R ≈ 10 · tr X*
grows as 1/δ_loss, which points to an ill-conditioned X*. If κ(X*) drives the
stall, PrecGD should flatten that curve. The guarantees assume restricted
strong convexity, which the ALM subproblem lacks, so the transfer is a
hypothesis. Log κ(VᴴV) in the trace to tell the two causes apart.

**What it does not fix.** The f32 floor. In f32, S(w)·V carries an absolute
error of about 6e-8 · Σ|w_i||A_i|. That caps δ near 1e-7 (G1: 6.5e-4 / 2,300
= 2.8e-7) whatever the preconditioner does.

### 5. Device-resident inner loop

**Source.** CUDA Graphs. Since CUDA 12.4, conditional WHILE nodes run loops
without returning to the host (NVIDIA blog, updated 2025-02 for 12.8).
cudarc 0.19.10 exposes graph capture through `begin_capture`/`end_capture`.
Merge-path SpMV: Merrill and Garland, SC16.

**Mapping.** Each inner iteration crosses the bus several times. The host
uploads V and D, downloads q₁ and q₂, solves the cubic, runs the L-BFGS
two-loop recursion and uploads the new direction. Each crossing costs a sync.
Ordered by likelihood, the causes of 5.3 ms in the solve against 0.9 ms in
the benchmark:

1. A sync after every kernel. Another session has `SOLVER_GPU_SYNC=0` in
   progress (uncommitted in gpu.rs).
2. GPU clocks dropping during host gaps. Test with `nvidia-smi -lgc` to lock
   them.
3. Pageable host memory in the per-call copies.

cudarc's event tracking is not a cause. It activates only in multi-stream
mode, and solver-rs uses the default stream.

The SpMV is separate. 𝒜 holds 1.29M entries, about 10 MB, so the L4's
300 GB/s should read it in about 35 µs. It takes 630 µs. G1 has 802 rows of
about 1,600 entries. One warp per row gives 802 warps against 2,784 resident
slots on 58 SMs, so the kernel is latency-bound. A merge-path split with a
fixed two-stage reduction keeps the result deterministic and should land
near 50–80 µs.

**Gain.** At G1 size, 5.3 ms falls to 0.9 ms or below, and to about 0.35 ms
with the SpMV fix. The GPU phase of the G1 run (11,258 inner iterations)
drops from about 60 s to 4–10 s. The 149 s host polish then dominates. On
G1, f64 kernels are bandwidth-bound and cost about 2× f32 on the L4, so a
device f64 polish takes about 8 s. End to end: 226 s to about 20 s.

**At 7λ it barely matters.** An inner iteration there costs 16–50 ms of FFT
work. Launch overhead of about 15 kernels × 5 µs is under 1%.

### 6. Block LOBPCG for λ_min, seeded with V

**Source.** LOBPCG (Knyazev, SISC 2001). Block Krylov methods (Musco and
Musco, arXiv 1504.05477) converge on eigenvalue clusters, where single-vector
Lanczos stalls.

**Mapping.** Near the optimum, complementary slackness puts about r
eigenvalues of F(y) near zero, spanned by the primal factor V. Seeding a block
of size r + 8 with orth(V) starts the method inside that cluster. Matvecs
must be fp64: R · δ needs λ_min to about 1e-10, and fp32 resolves about 1e-7.
The certifier can run its own randomly seeded block Krylov for the shift
estimate, which keeps it independent of the solver.

**Gain.** At 78k a dense eigensolve costs about 10n³ ≈ 5e15 flops. With
trick 3 a matvec costs about 6e7 flops.

### 7. Draft operator for the f32 phase

**Source.** Speculative decoding (Leviathan, Kalman and Matias, arXiv
2211.17192): a cheap draft model proposes and the exact model checks.

**Mapping.** This is needed only if G6a keeps the PML G. Run the f32 phase
on the FFT kernel, which is 1e-6 off. Run the polish on the exact operator:
G = ω² R M⁻¹ Rᵀ from a cached sparse LU of M. M has 132,480 cells at 7λ and
about 3.5e7 factor entries, so each column solve costs about 2.8e8 flops.
With r = 50 and three applies, that is about 4e10 flops per inner iteration,
roughly 5× the FFT route and CPU-bound. The polish only needs to remove a
1e-6 operator error, so it starts close.

### 8. Coarse-to-fine and L-continuation warm starts

**Source.** Full multigrid and continuation in numerical PDEs. Progressive
resizing in ML training is the same idea.

**Mapping.** The G6a pass condition already requires a λ/30 solve. Solve
λ/30 first (210² = 44,100 pixels), interpolate the per-pixel multipliers and
V to λ/40, and continue. In the same way, warm-start 7λ from 6.5λ. The risk:
per-pixel multipliers may be rough, so interpolation may help little. The
gain is a guess until measured.

### 9. Several instances per GPU

G1-size kernels are launch- and latency-bound. The planted cases run at
0.13–0.37 ms per inner iteration, all launch overhead. A G4 loss sweep
(5 instances) or a G5 size ladder can run as concurrent processes on one L4,
or as one batched launch. This is ML throughput batching. Expected gain is
3–5× until the SMs fill. It costs only runner changes.

### 10. Ozaki fp64 emulation on tensor cores, later

cuBLAS FP64 emulation (CUDA 13.0 Update 2) runs only on Blackwell int8
tensor cores. NVIDIA reports up to 2.3× native FP64 on GB200 and 13× on the
RTX PRO 6000 (blog, 2025-10-24). It reaches no AWS g6/g6e/p5 GPU through
cuBLAS. GEMMul8, from the Ozaki-II authors, covers older NVIDIA GPUs. Ozaki-II
measured 7.4–9.8 TFLOPS of emulated DGEMM on an RTX 4090. An L40S (same
AD102 die) should land near 10 TFLOPS against 1.4 native. An L4 has about a
third of the int8 throughput, so near 3 TFLOPS against 0.47.

This route is the way to run a dense fp64 witness or a dense-G fp64 polish on
L4/L40S hosts. The witness is untrusted, so an emulation error only weakens
the bound. Nothing at 7λ needs it. It becomes relevant past 160k pixels, or
for a non-translation-invariant G (the G1 family) that must be applied
densely.

## Tricks that do not transfer

**Low-precision Cholesky witness with an fp64 residual** (Haidar et al.,
SC18; Higham and Pranesh, SISC 2021; cuSOLVER IRS). The residual check stays
rigorous with any factor. The bound, though, pays the factor's true backward
error. That is at least u₃₂ · ||F|| = 6e-8 for fp32, against a budget of
2.3e-9 at R = 1e9. Higham and Pranesh make fp16 Cholesky succeed by adding a
shift of order u_low · ||A||. In a preconditioner that shift is harmless. In
our certificate the shift is slack. cuSOLVER IRS covers gesv and gels only,
with no posv. It refines solutions to linear systems and leaves the
factor's backward error unchanged.

The only rigorous low-precision route I found is a deflated witness.
Lift W = F − sI to W' = W + c · UUᴴ, with U = orth(V). W' is well-conditioned
if the (r + 1)-th eigenvalue of F has a gap. W' then takes an fp32 factor,
checked against a coarse residual. By the Schur complement, W ⪰ 0 exactly
when c⁻¹I − UᴴW'⁻¹U ⪰ 0. That is an r × r check. Mixed-precision iterative
refinement gives W'⁻¹U to fp64 accuracy in O(n²r) work. The catch: the coarse
residual of the fp32 factor is still an O(n³) product with a rigorous bound.
The scheme pays only if that product runs on trusted fast hardware, as in the
GPU variant of trick 2. It also needs a spectral gap nobody has measured.
This is research for 3D, not for G6a.

**bf16 or fp8 storage of G** (Micikevicius et al., arXiv 2209.05433, and
weight-only quantization in LLM inference). The certified dual is checked
against the exact G. A stored-G error ΔG leaves ΔF(y) = Herm(D̃ ΔG) in the
dual, with norm about u_store · |d| · ||G||. That is 4e-3 for bf16. Even fp32
storage, at 6e-8, is over budget at R = 1e9. Low-precision G works only in
the exploration phase. Trick 3 makes it moot by shrinking G to 5 MB.

**NVMe or host-RAM streaming of G for the solver** (ZeRO-Infinity, arXiv
2104.07857; FlexGen, arXiv 2303.06865). These work in ML because a large
batch reuses each weight many times. Here each G entry gets 8r flops per
inner iteration, about 400 at r = 50, against 8 bytes in fp32. An L4 at
30 TFLOPS would need about 600 GB/s from storage. NVMe gives 2–10 GB/s and
PCIe about 25 GB/s. Streaming 49 GB per apply takes 2–25 s, so 10^4 inner
iterations take 6–70 h. For the certificate, one or two streaming passes are
fine. With trick 3 they are unnecessary.

**Multi-GPU certification at 7λ** (cuSOLVERMg, cuSOLVERMp, SLATE, FSDP/ZeRO
sharding). The witness can run anywhere. The residual is trusted code and
dominates the cost. Option by option:

- AWS lists no on-demand 2 × H100 shape. p5.4xlarge (1 × H100, 80 GB) shows
  no on-demand price; it appears to be capacity blocks only. The 98 GB
  complex factor does not fit one H100 anyway.
- p5.48xlarge (8 × H100) costs $55.04/h. cuSOLVERMp would factor the witness
  in seconds. That saves about 4 min of a 30–50 min job and costs more than
  the whole CPU run.
- L4 and L40S run fp64 at 1/64 rate: 0.47 and 1.4 TFLOPS. Eight L40S
  (g6e.48xlarge, $30.13/h) roughly match one 96-core CPU at 4× the price.
- cuSOLVERMg is deprecated in favour of cuSOLVERMp, per the cuSOLVER docs.

**Tensor-parallel dense G across 4 L4s** (Megatron-style row sharding,
arXiv 1909.08053). A g6.12xlarge (4 × L4, 96 GB, $4.60/h) holds an fp32
complex G at 12.3 GB per GPU. That gives about 90 ms per inner iteration at
r = 50. It is the fallback if trick 3 is rejected, but it cannot run the fp64
end game, so it only moves the f32 phase.

**Shampoo and SOAP** (arXiv 1802.09568, 2409.11321). Their left
preconditioner is an n × n matrix, which is 78k² here. Their right
preconditioner, r × r, is what PrecGD supplies with a better-founded choice.

**Nyström-preconditioned CG** (Frangella, Tropp and Udell, SIMAX 2023, arXiv
2110.02820). It pays only if the end game becomes Newton-CG. Then the
ρ · A_Vᴴ A_V term of the ALM Hessian has a few huge eigenvalues, the
fast-decay case Nyström targets. It does not help with LᵀL in the field form.
That spectrum is Laplacian-like with no fast decay, and multigrid is the
tool there. Revisit if trick 4 fails to reach δ ≤ 2.3/R.

**Iterative refinement for the SDP itself** (Gleixner, Steffy and Wolter,
INFORMS JoC 2016 for LP; Mohammadisiahroudi et al., arXiv 2312.11253 for
SDO). Our warm-started f64 polish already plays this role. A scaled
correction SDP solved in f32 would need the O(1/δ) entries of F(y) and its
O(1) near-null part resolved together. f32 cannot do that.

## First experiments for the top three

**E1. Certificate scaling (trick 1).** Owner: certifier.

- Run: time the current certifier on dense synthetic Hermitian blocks at
  n = 1,000, 2,000 and 4,000, with F(y) shifted so λ_min ≈ 1e-12. Time the
  existing sparse-supernodal path and `residual_bound` separately. Then time
  faer's dense LLT with `Par::rayon` and a 64 × 64-tile fixed-order residual
  prototype on the same blocks. Fit n³ and extrapolate to 78,401.
- Pass: the blocked path projects to 45 min or less on 96 cores, and its bound
  matches the current path's to 1e-14 relative at n = 1,000.
- Fail: the projection is over 2 h. Then a GPU witness (p5.48xlarge) or
  Ozaki-II becomes worth its cost.
- Falsifier for the "days" claim: the current residual projects under 6 h.
- Cost: $0. Each run is under 2 minutes on the desktop. Use a c8a.4xlarge
  ($0.86/h, about 30 min) if any run exceeds that.

**E2. Residual slack scaling and the Ozaki residual (trick 2).** Owner:
certifier, with the builder's dense instances.

- Run: certify the builder's dense L = 0.5, 1 and 2 instances (n = 401, 1,601
  and 6,401 complex) with a y whose F(y) has λ_min near 1e-12. Use the G4
  dual at L = 0.5 and a y_ν-shifted y elsewhere. Record each slack part
  separately: margin, assembly, rounding bound, true residual. Do it with the
  γ_n residual and with a 4-slice Ozaki residual. Also record R at θ = 0 for
  each L.
- Pass:
  - the γ_n rounding bound grows as n^1.5 or faster, which confirms it is
    over budget at 78k;
  - the Ozaki bound stays within 10× of the true residual at every n;
  - R × (Ozaki slack) extrapolated to 7λ stays under 1e-3 of η, using the
    measured R trend.
- Fail: R × (true fp64 residual) is already over budget at 7λ. Then no
  residual trick helps, and R reduction (formulation) comes first.
- Cost: $0 locally; about $0.50 if L = 2 needs a c8a.4xlarge.

**E3. Kernel-table instance against the PML instance (trick 3).** Owners:
builder, then solver-rs.

- Run: the builder writes kernel-table versions of the L = 0.5λ and 1λ LDOS
  instances, plus the SDPA embedding at L = 0.5λ so CSDP and the current
  certifier run unchanged. Compare:
  - max |G_table − G_PML| / max |G_PML| (expected about 1e-6);
  - λ_min(Asym G_table);
  - the certified bound from CSDP at 0.5λ, and from solver-rs f64 at 1λ, on
    both instances.
  solver-rs then checks its FFT apply against the dense table matrix.
- Pass:
  - bounds agree to 1e-4 relative at both L;
  - λ_min(Asym G_table) > −4e-6, so F_ν stays positive definite at θ = 0;
  - the FFT apply matches the dense table to 1e-13 relative.
- Fail: the bounds differ by more than 1e-3, or passivity breaks. Then keep
  the PML G with the LU route (trick 7), and give the certifier a G
  streamed from disk.
- Cost: CSDP at L = 0.5 took 7–8 min per instance on a c8a.4xlarge. Two
  instances plus the L = 1 solver-rs runs fit in about 1 h: about $0.90.

**Next after these.** Trick 4: lowloss-4 at δ_loss = 1e-1 to 1e-4 and G4
L = 0.5, f64, with and without PrecGD. Pass: inner iterations at
δ_loss = 1e-4 fall 4× or more at an unchanged certified bound (±1e-6
relative). Cost: $0 for the tiny fixtures, about $0.10 on a c8a.xlarge for G4.

## Confidence

| Claim | Confidence | Falsifier |
|---|---:|---|
| The current certifier paths need days at n = 78,401 | 0.75 | E1 projects the current residual under 6 h |
| The fp64 γ_n residual bound exceeds 2.3/R at 7λ for R ≥ 1e9 | 0.6 | E2 measures growth slower than n^1.2, or R at 7λ below 1e8 |
| An fp32 witness cannot certify within 1e-3 at R ≥ 1e9 | 0.9 | An fp32 factor of a shifted G4 F(y) whose true residual is below 1e-10 · \|\|F\|\| |
| The kernel-table instance bounds agree with PML to 1e-4 | 0.7 | E3 |
| The 7λ certificate takes 30–50 min on r7a.24xlarge with tricks 1–3 | 0.5 | E1 and E2 timings extrapolated |
| PrecGD cuts the lowloss-4 inner iterations 4× or more | 0.35 | The trick-4 experiment |
| The 5.3 ms gap is mostly syncs and clocks, and the device loop reaches 1.2 ms or less | 0.6 | One nsys run on the L4 (about 20 min, $0.30) |

## Sources

Checked 2026-11-02. "Opened" means I read the page or abstract today. Others
are cited from memory and should be checked before anyone quotes a number
from them.

Opened:

- NVIDIA, "Unlocking Tensor Core Performance with Floating Point Emulation in
  cuBLAS", 2025-10-24.
  https://developer.nvidia.com/blog/unlocking-tensor-core-performance-with-floating-point-emulation-in-cublas/
- Schwarz et al., "Guaranteed DGEMM Accuracy While Using Reduced Precision
  Tensor Cores Through Extensions of the Ozaki Scheme", arXiv 2511.13778.
- Ozaki, Uchino, Imamura, "Ozaki Scheme II", arXiv 2504.08009. Complex
  follow-up arXiv 2512.08321; FP8 variant and GEMMul8, arXiv 2603.10634.
- Zhang, Fattahi, Zhang, "Preconditioned Gradient Descent for Overparameterized
  Nonconvex Burer–Monteiro Factorization with Global Optimality Certification",
  JMLR 24 (2023), arXiv 2206.03345.
- cuSOLVER documentation: IRS covers gesv and gels; cuSolverMg is deprecated
  with a 1-D block-cyclic layout; cuSOLVERMp is recommended.
  https://docs.nvidia.com/cuda/cusolver/
- NVIDIA, "Dynamic Control Flow in CUDA Graphs with Conditional Nodes"
  (search result and summary; CUDA 12.4, updated for 12.8).
  https://developer.nvidia.com/blog/dynamic-control-flow-in-cuda-graphs-with-conditional-nodes
- Rump, "Verification of positive definiteness", BIT 46 (2006); Jansson,
  Chaykin, Keil, "Rigorous error bounds for the optimal value in semidefinite
  programming", SIAM J. Optim. (2007), doi 10.1137/050622870 (abstract
  pages only).
- Mohammadisiahroudi et al., iterative refinement for SDO, arXiv 2312.11253
  (abstract only).
- cudarc 0.19.10 source in the local cargo registry: `CudaGraph`, and event
  tracking only in multi-stream mode.
- AWS Pricing API, us-east-1 on-demand: r7a.24xlarge $7.30, r7a.12xlarge
  $3.65, r7a.8xlarge $2.43, r8a.24xlarge $7.67, g6e.12xlarge $10.49,
  g6e.48xlarge $30.13, g6.12xlarge $4.60, p4d.24xlarge $21.96, p5.48xlarge
  $55.04; p5.4xlarge has no on-demand price.

From memory:

- Dao et al., FlashAttention, arXiv 2205.14135. Chen et al., sublinear memory
  (checkpointing), arXiv 1604.06174.
- Ozaki, Ogita, Oishi, Rump, Numer. Algorithms 59 (2012). Mukunoki, Ozaki,
  Ogita, Imamura, ISC 2020. Ogita, Rump, Oishi, "Accurate sum and dot
  product", SISC 2005.
- Haidar, Tomov, Dongarra, Higham, SC18. Higham and Pranesh, SISC 2021.
  Higham and Mary, Acta Numerica 2022.
- Gates et al., SLATE, SC19. Merrill and Garland, merge-based SpMV, SC16.
- Tong, Ma, Chi, ScaledGD, JMLR 2021, arXiv 2005.08898. Gupta, Koren, Singer,
  Shampoo, arXiv 1802.09568. Vyas et al., SOAP, arXiv 2409.11321. Frangella,
  Tropp, Udell, Nyström PCG, SIMAX 2023, arXiv 2110.02820.
- Knyazev, LOBPCG, SISC 2001. Musco and Musco, block Krylov, arXiv
  1504.05477.
- Rajbhandari et al., ZeRO (arXiv 1910.02054) and ZeRO-Infinity (arXiv
  2104.07857). Zhao et al., FSDP, arXiv 2304.11277. Shoeybi et al.,
  Megatron-LM, arXiv 1909.08053. Sheng et al., FlexGen, arXiv 2303.06865.
- Micikevicius et al., FP8 formats, arXiv 2209.05433. Leviathan, Kalman,
  Matias, speculative decoding, arXiv 2211.17192. Gleixner, Steffy, Wolter,
  INFORMS JoC 2016.
