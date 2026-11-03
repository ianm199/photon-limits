# GPU performance plan for solver-rs

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md). GPU choice for the current solvers: docs/l1-ldos-route.md and docs/gcd-fast.md.

2026-11-02. Scope: what to build after the hot-row SpMV fix
(docs/archive/solver-hot-row-fix.md), in what order, and on which GPU. No solver-rs source
changed. Micro-benchmarks: bench/gpu-research/gpubench.cu, run on Runpod H100
SXM, A100 SXM and RTX PRO 6000 Blackwell Server (the L40S had no stock all
session). Results: runs/20261102T171905Z-H100-80GB-HBM3-gpu-research,
runs/20261102T172924Z-A100-SXM4-80GB-gpu-research,
runs/20261102T172416Z-RTX-PRO-6000-Blackwell-Server-Edition-gpu-research.
Spend $0.64.

## Summary

Once the hot row is fixed, the host becomes the bottleneck on every GPU. The
host L-BFGS, vector work and bus copies cost 6.5 to 9.2 ms per inner iteration,
while the A100 and H100 device work falls to about 1.3 to 2.6 ms. So the next
step is a device-resident inner loop: L-BFGS, line search and vector updates
on the GPU, with only scalars crossing the bus. A device L-BFGS two-loop
measured 0.13 to 0.25 ms against 5.5 to 7.8 ms on one host thread. The step
after that is a structured operator. Every pixel constraint in both families is
a row-and-column matrix built from G, and the mode converter's dense
normalization row is a low-rank Gram matrix, so A(UVᵀ) and S(w)·V reduce to
two fp64 GEMMs per inner iteration. That removes the SpMV, the dense outer
product and the gather and scatter. The same operator, with G·Z behind an
interface, is the LDOS 7λ path. At 7λ the operator needs either a kernel-table
FFT (any GPU, about 2 ms per inner on an H100) or the 98 GB dense G on an H200
or B200. Mode converter projections at n = 3201: about 0.45 ms per inner on an
H100, 0.75 ms on an A100 and 2.9 ms on an L40S, against 44 to 78 ms today. The
L40S stays the standard until the loop is on the device. After the structured
operator, the A100 SXM is cheapest per inner iteration for n ≥ 3201 and the
H100 is fastest. cuBLAS fp64 emulation (the Ozaki scheme) is accurate at our
shapes but slower than native on all three GPUs measured, so it is parked.

## Measurements

One JSON line per case in each run folder's results.jsonl. Times are cudaEvent
medians over at least 150 ms of repeats.

| Case | H100 SXM | A100 SXM | RTX PRO 6000 (L40S-class fp64) |
|---|---:|---:|---:|
| Hot-row shape SpMV (20.5M nnz, one 5.12M row), one warp per row as in gpu.rs | 34.4 ms | 37.7 ms | 21.1 ms |
| Same, cuSPARSE CSR ALG1 / ALG2 (ALG2 is bit-deterministic) | 0.34 / 0.36 ms | 0.71 / 0.78 ms | 0.20 / 0.21 ms |
| DGEMM, today's outer product X = UVᵀ, n 3201, r 81 | 0.076 ms (22 TF) | 0.195 ms (8.5 TF) | 1.55 ms (1.1 TF) |
| DGEMM, structured G(n×n)·D(n×r), n 3201, r 81 | 0.073 ms (23 TF) | 0.151 ms (11 TF) | 1.13 ms (1.5 TF) |
| Same, n 7321, r 81 | 0.335 ms (26 TF) | 0.741 ms (12 TF) | 5.48 ms (1.6 TF) |
| Same with cuBLAS fp64 emulation (EAGER), n 3201, r 81 | 0.70 ms | 3.99 ms | 2.77 ms |
| Emulated vs native, max relative difference, real / complex | 6.4e-15 / 1.8e-14 | 6.3e-15 / 2.9e-14 | 1.1e-14 / 3.6e-14 |
| SGEMM, structured, n 3201, r 81 | 0.065 ms | 0.138 ms | 0.064 ms |
| ZGEMM G(N×N)·Z(N×50), N 40,000 (25.6 GB) | 15.9 ms (40 TF) | 44.8 ms (14 TF) | 548 ms (1.2 TF) |
| cuFFT Z2Z convolution, 560² grid (7λ), 50 fields | 1.00 ms | 1.93 ms | 4.27 ms |
| Same, C2C (f32) | 0.47 ms | 0.87 ms | 0.70 ms |
| L-BFGS two-loop, N = 259k (n 3201 × r 81), m 10: stream / graph / sync each / one host thread | 0.18 / 0.13 / 0.28 / 5.5 ms | 0.25 / 0.20 / 0.41 / 7.8 ms | 0.18 / 0.17 / 0.42 / 5.9 ms |
| Same, N = 7.84M (7λ: n 156,801 × r 50) | 2.4 / 2.3 / 2.5 / 355 ms | 4.3 / 4.1 / 4.4 / 276 ms | 2.5 / 2.5 / 2.7 / 353 ms |
| 2.1 MB factor H2D pageable / pinned, D2H pageable | 116 / 41 / 234 µs | 118 / 102 / 217 µs | 160 / 40 / 347 µs |

- The synthetic hot-row matrix has the g1-modeconv-120x192 row lengths, with
  columns spread over the pattern. The one-warp kernel reproduces the solver's
  33 ms per call on the H100, so the shape is right. Splitting that row is a
  48× to 100× cut, which passes the hot-row falsifier. cudarc 0.19.10 has
  cuSPARSE sys bindings, so ALG2 is a drop-in option for the solver session.
- The device two-loop matches the host to 6e-16 with a fixed reduction order.
- Graph replay saves about 1.3 µs per kernel on the H100 (54 µs on 42 kernels)
  and 1.2 µs on the A100.
- cuBLAS 13.3 fixed-point emulation ran on all three GPUs (compute capability
  8.0, 9.0 and 12.0). It was 6× to 46× slower than native on the H100 and
  A100 at every shape. On the RTX PRO 6000 it won 1.6× to 2.4× on the
  outer-product shape at n ≥ 3201 and r ≥ 81. On the structured shape there
  it lost 2× to 4× at r ≤ 81 and won 1.2× only at n 7321, r 161. cuBLAS splits
  the n×n operand on every call, which costs more than the GEMM at k or n = r.

## Operation inventory

### Mode converter (SDPA files, `solver-solve --gpu`, src/gpu.rs)

Shapes at g1-modeconv-120x192: n = 3201 (n_d = 3200 design rows plus the
border), rank r = 51 to 81, m = 3202 constraints, pattern np = n(n+1)/2 =
5.12M, nnz(𝒜) = 20.5M. The factor holds N = n·r = 259k entries (2.1 MB in
f64). G1 (n 801): r 41, nnz 1.29M. 3660 px (n 7321): r 22 at the first outer.

Per inner iteration (alm.rs `inner_solve`, at n 3201, r 81, f64):

| Operation | Shape | FLOPs | Bytes moved | Where | Measured per inner (L40S / A100 / H100) |
|---|---|---:|---:|---|---|
| L-BFGS direction, m = 10 | 2m vectors of N | 21.5M | 172 MB | host, lbfgs.rs, 1 thread | 3.9 / 4.9 / 4.7 ms |
| ‖g‖, g·d, V += τD, s and y pairs (clones) | vectors of N | ~1.5M | ~15 MB | host | in the 6.5 / 9.2 / 8.6 ms host gap |
| Factor uploads (V, D twice, w and V) and downloads (q twice, gradient) | 4 × 2.1 MB up, 2.1 MB down | — | ~11 MB over PCIe, pageable | cudarc memcpy | ~0.7 ms (from the xfer row) |
| apply_a(V, D): outer product X = VDᵀ | n×n×r | 1.66 G | 82 MB write | cuBLAS DGEMM | 2.82 / 0.61 / 0.30 ms for both calls, gather included |
| apply_a: gather X onto the pattern | np | — | ~120 MB, scattered | NVRTC `gather_pat` | (in the row above) |
| apply_a: 𝒜x̄ | 3202 rows, 20.5M nnz | 41M | ~410 MB | NVRTC `csr_spmv_warp` | 32.1 / 69.1 / 67.8 ms for both calls |
| apply_a(D, D) | same three steps | same | same | same | (counted above) |
| Quartic line search, ax update | m | ~20 m | — | host | negligible |
| apply_s(w, V): 𝒜ᵀw | 5.12M rows, 20.5M nnz | 41M | ~410 MB | NVRTC `csr_spmv` (thread per row) | about 0.1% of kernel time |
| apply_s: memset S, scatter s̄ | n², np | — | 82 + 41 MB | memset, NVRTC `scatter_pat` | (in the next row) |
| apply_s: S·V | n×n×r | 1.66 G | 82 MB read | cuBLAS DGEMM | 1.81 / 0.40 / 0.25 ms |
| Per outer: λ_min | dense S(w), n² | warm Lanczos, ~110 steps | 82 MB per matvec | host, threaded (eig.rs) | 0.25 s per outer at n 3201 |

- Per inner the device does 5.0 GFLOP of GEMM and moves about 1.8 GB. At
  bandwidth that is a floor of 0.55 ms on an H100 and 2.1 ms on an L40S.
- Today one warp on the hot row sets the time. The row holds n²/2 entries, so
  per-inner cost grows as n² times the per-warp latency. That likely accounts
  for most of the measured n^2.4.

### LDOS (solver-ldos, src/ldos.rs and src/fdfd.rs, CPU only today)

N design pixels, n = 2N + 1, complex factor block Z (N × r), rows
Herm(e_j k_jᵀ) with k_j = (−G[j, :] + e_j/χ, −E_j). The operator already uses
G·Z products. It does not form X.

| Operation | Shape | FLOPs per call | Bytes | Where today |
|---|---|---:|---:|---|
| G·Z_D (new direction) | N×N × N×r complex | 8N²r | 16N² (dense G) | faer matmul, row tiles, threads; or 2r sparse-LU solves of the FDFD matrix |
| G·Z_V (V after the step; the cache misses because V changed) | same | 8N²r | same | same |
| Gᴴ·(γ∘Z_V) for S(w)·V | same | 8N²r | same | same |
| t = Z/χ − GZ − E sᵀ, row reductions | N×r | O(Nr) | — | host |
| L-BFGS direction | N_f = n·r | (8m+3)N_f | 8(8m+3)N_f | host |
| Per outer: λ_min | Lanczos, one G apply per matvec | 8N² per step | 16N² | host |

| Size | N | n | r | Dense G | 8N²r per G apply | L-BFGS N_f |
|---|---:|---:|---:|---:|---:|---:|
| L0.5 | 400 | 801 | 14 to 41 | 2.6 MB | 52 MFLOP | 33k |
| L1 | 1,600 | 3,201 | 17 to 65 | 41 MB | 2.7 GFLOP | 208k |
| L2 | 6,400 | 12,801 | 19+ | 655 MB | 16 GFLOP | ~250k+ |
| 7λ | 78,400 | 156,801 | ~50 | 98 GB | 2.46 TFLOP | 7.84M |

At 7λ a kernel-table G (ml-systems-tricks.md, trick 3) turns each apply into
one batched convolution of r = 50 fields on a 560² grid: about 2.9 GFLOP and
1.5 GB moved.

## Strategies, ranked

Gains are per inner iteration at n = 3201, r = 81, after the hot-row fix,
unless the row says otherwise. Post-fix baseline, projected from the measured
kernels with the SpMV at the cuSPARSE times: L40S about 12.2 ms wall (5.7
device), A100 11.8 ms (2.6), H100 9.9 ms (1.3). "Risk" means risk to the
certificate. The certifier is independent fp64 on the CPU, so solver precision
only matters through whether the final dual is good enough to certify.

| # | Strategy | Target operation | Expected gain (back of envelope) | Favored GPU | Cheapest falsifier | Risk |
|---:|---|---|---|---|---|---|
| 0 | Hot-row fix (solver session, in flight) | 𝒜x̄ SpMV | Measured 48× to 100× on that kernel. cuSPARSE ALG2 is one option | All | Done in synthetic form. The solver session's own before and after is the real test | None |
| 1 | **Device-resident inner loop.** L-BFGS two-loop, ‖g‖, g·d, V += τD, s and y, quartic line search and ax update on the device. History stays on the device, buffers are pinned, and only m-vectors and scalars cross the bus | Host L-BFGS (3.9 to 4.9 ms), host vector ops, ~0.7 ms of copies | Two-loop 5.5 to 7.8 ms → 0.13 to 0.25 ms (measured). Wall per inner: H100 9.9 → ~1.8 ms (5.5×), A100 11.8 → ~3.2 ms (3.7×), L40S 12.2 → ~6.3 ms (1.9×). At 7λ: 355 ms → 2.4 ms per direction | Any. Bandwidth-bound, so H100 and H200 do best | Already passed as a micro-benchmark. End to end: nsys host gap per inner above 1 ms on an H100 at n 3201 after the move | None. Fixed-order reductions; trajectories change at rounding level |
| 2 | **Structured pixel-row operator** for both families. A(UVᵀ)ᵢ = ½Σₖ(Uᵢₖ(GV)ᵢₖ + Vᵢₖ(GU)ᵢₖ) plus border and diagonal terms. S(w)·V = ½[diag(w)·GV + Gᵀ(w∘V)] + w_Q·Bᵀ(BV) + … Q = BᵀB with B = [G_target, b_target] (2n_t × n). Update GV and BV by GV += τ·GD and refresh them with the ax refresh. G·Z sits behind an interface: dense DGEMM or ZGEMM, FFT, or cuDSS | Both outer-product GEMMs, the gathers, both 𝒜x̄ SpMVs, 𝒜ᵀw, the scatter, S·V | 3 GEMMs and 1.8 GB → 2 GEMMs (G·D, Gᵀ(w∘V)) and O(nr). Device per inner: H100 1.3 → ~0.2 ms, A100 2.6 → ~0.35 ms, L40S 5.7 → ~2.5 ms. With item 1, wall ≈ 0.45 / 0.75 / 2.9 ms. At n 7321: H100 ~1.0 ms, A100 ~2.0 ms, L40S ~12 ms. Memory at n 3201: 82 MB of G, replacing 330 MB of CSR plus X | fp64 tensor cores: H100 (23 TF at this shape), A100 (11 TF). L40S-class cards reach 1.1 to 1.6 TF | Extract G and B from g1-modeconv-60x96.dat-s and check A(UVᵀ) and S(w)·V against the sparse operator to 1e-13. Any constraint entry outside the row-and-column pattern, or outside the low-rank normalization, refutes it for that file | None. Same matrix entries as the file; the certifier is untouched |
| 3 | CUDA Graph capture of the inner iteration, then a conditional WHILE node for the inner loop | Launch overhead: ~45 kernels per inner after item 1 | ~1.3 µs per kernel (measured), so ~10–15% at n 3201 after item 2 and ~1.5–2× at n 801, where an inner is ~0.15 ms | Any | A graph-captured n 801 inner on an H100 not ≥ 1.3× faster than the stream version | None |
| 4 | Several instances per GPU. A G4 loss sweep shares G (only χ differs), so one GEMM with k·r columns covers all k instances. Otherwise run MPS processes | n ≤ 801 sweeps, which are launch-bound | 3–5× throughput. An n 801 structured GEMM is 0.011 ms on the H100 | Cheapest GPU (L4, L40S) | 4 concurrent n 801 solves under MPS take more than 2× the wall time of one | None |
| 5 | **7λ LDOS: FFT kernel-table operator on the GPU** | G·Z and Gᴴ·Y at N = 78,400 | 1.00 ms per 50-field Z2Z convolution on the H100 (1.93 on the A100, 4.3 on L40S-class). Per inner: 2 applies + 2.4 ms L-BFGS + ~0.3 ms vectors ≈ 5 ms. 10⁵ inner iterations ≈ 8 min, about $0.55 | H100 or H200 (fp64 FFT is bandwidth-bound) | E3 in ml-systems-tricks.md: the kernel-table bound differs from PML by more than 1e-3, or passivity breaks. Then the FFT apply vs the dense table above 1e-13 | None, if the table is the instance the certifier checks |
| 6 | 7λ dense G on an H200 or B200 (the fallback if E3 fails; keeps the PML instance) | Same applies, dense | 2.46 TFLOP per apply at the measured 40 TF ZGEMM → ~61 ms. ~125 ms per inner. 10⁵ inner ≈ 3.5 h, about $18 on an H200 at $5.29/h. G (98 GB) is built on the same GPU with cuDSS | H200 (141 GB, 4.8 TB/s), B200 (180 GB). Not B300: its fp64 is ~1.25 TF per GPU | ZGEMM at N 78,400, r 50 below 30 TF on an H200, or the G build taking over 1 h | None |
| 7 | cuDSS sparse-LU operator for the PML G (the other 7λ fallback; fits any GPU) | 2r triangular solves per apply on the FDFD matrix (~132k cells, ~3.5e7 factor entries) | Unmeasured. It must beat ~61 ms per apply to beat item 6 | H100 or A100 | A 50-RHS cuDSS solve at 7λ above 20 ms on an H100 | None. Exact to the factor's accuracy, checked by a residual |
| 8 | f32 phase on fp32-strong cards, then an fp64 end game on the device | The two GEMMs of item 2 | RTX PRO 6000 SGEMM is 18× its DGEMM (measured). The H100 shows no gain (f32 ≈ f64). G1 split 11k f32 + 13k f64 inner iterations, so the total is ≤ 2× | L40S and RTX-class only | On the device, G1 or G5a f32-then-f64 not ≥ 1.5× faster in wall time than cold f64 on the same card | None for the bound. f32 alone stalls ~6.5e-4 above the optimum, so the fp64 end game stays |
| 9 | Ozaki fp64 emulation | The GEMMs of item 2 | **Falsified as shipped.** cuBLAS emulation is 6× to 46× slower on the H100 and A100, and 2× to 4× slower at the structured shape at r ≤ 81 on the RTX PRO 6000. The one open variant is a custom Ozaki that splits the constant G once and reuses the slices | RTX-class, if anything | Pre-split int8 slice GEMMs (n 3201, r 81) not ≤ 0.5× native fp64 time on an L40S | None at the measured accuracy (≤ 3.6e-14 relative to native) |
| 10 | Multi-GPU | 7λ dense G without an H200 | 2 × H100 row split (49 GB each), ~0.3 ms all-gather of N×r over NVLink. CARDAL (arXiv 2607.17933) reports 4× on 4 H100s for a BM-ALM with L-BFGS | 2 × H100 NVLink | Not worth testing unless items 5 and 6 both fail | None |
| 11 | FlashAttention-style recompute: generate G tiles from the kernel table inside the GEMM | 7λ dense arithmetic in 5 MB | Same 2.46 TFLOP per apply with no 98 GB. Generating a tile costs ~5% next to 8r = 400 flops per entry. The FFT uses about 1,000× fewer flops | H100 | Only relevant if FFT rounding were to matter, and it does not (~1e-15 relative) | None |

Smaller items folded into item 1: pinned host buffers (pageable copies cost
2.5× to 4×), no per-iteration clones of s and y, and, at 7λ, an fp32 L-BFGS
history. The history only shapes the direction, and the line search stays
exact in fp64. It halves the 5.2 GB per two-loop.

## Recommended order

1. **Hot-row fix** (solver session). cuSPARSE CSR ALG2 through cudarc's
   cusparse sys bindings would be a deterministic drop-in at 0.36 ms against
   34 ms on the H100. Rerun archive/gpu_bench on L40S, A100 and H100 after it lands.
   That run checks the post-fix baselines above.
2. **Device-resident inner loop (item 1), right after the hot-row fix.** It is
   the largest remaining term on every GPU after the fix. Item 3 and the whole
   7λ path depend on it.
3. **Structured operator (item 2).** Build it for the SDPA mode converter by
   extracting G and B from the file, and port LdosSdp's G·Z math onto the same
   device code. After this, per-inner cost scales as 4n²r fp64 flops on
   tensor-core GPUs.
4. **Move n ≥ 3201 work to an A100 SXM** (cheapest) or an H100 (fastest). Run a
   three-GPU rerun first.
5. **Graphs and batching (items 3 and 4)** for n ≤ 801 sweeps.
6. **7λ LDOS.** The kernel-table FFT (item 5) comes once E3 passes. If E3
   fails, use dense G on an H200 (item 6) or cuDSS (item 7). The cheapest test
   is E3 (CPU, about $0.90), then a cuDSS 50-RHS solve.
7. Parked: f32 phases (item 8, L40S-class only), custom Ozaki (item 9),
   multi-GPU (item 10) and on-the-fly G tiles (item 11).

None of this changes iteration counts. The 1560 px and L1 stalls hit the 4,000
inner cap every outer iteration. A faster inner step makes a stall cheaper but
does not end it.

## What the 7λ LDOS path needs that the mode converter does not

- **The G apply cannot be a stored real matrix.** The mode converter's G is
  at most 12.8 GB even at 20k pixels (n 40,001), so it fits any GPU. At 7λ the
  complex G is 98 GB. The route is a kernel-table FFT (5 MB, needs builder and
  certifier support, E3), dense G on a 141 GB or larger GPU, or a GPU sparse LU
  (cuDSS) of the 132k-cell FDFD operator.
- **The L-BFGS history becomes the largest device memory and the largest
  traffic.** m = 10 holds 1.25 GB and moves 5.2 GB per direction. That is
  2.4 ms on an H100, more than the two FFT applies. An fp32 history halves it.
  On the host it is 355 ms, so item 1 is required at 7λ.
- **λ_min and dual recovery need the operator on the device too.** A Lanczos
  matvec is one single-field convolution (~20 µs) with the FFT route. With
  dense G it is a 98 GB GEMV, about 20 ms on an H200, so ~4 s per outer. CGLS
  recovery pays one A and one A* per iteration.
- **Building G.** The dense route needs 78,400 LU solves. cuDSS can factor the
  FDFD matrix once and solve batched right-hand sides on the GPU that will hold
  G.
- **The end game stays fp64.** R ≥ 1e9 at θ = 0 leaves a slack budget near
  2.3e-9 (ml-systems-tricks.md). An f32 or emulated operator can only serve as
  a draft phase.

## Which GPU

| Stage | n 801 | n 3201 | n 7321 | 7λ LDOS |
|---|---|---|---|---|
| Right after the hot-row fix (host-bound) | L4 or L40S | L40S: projected $/1,000 inner L40S 0.0037, A100 0.0059, H100 0.011 | L40S | not runnable on GPU |
| After item 1 | L40S | about even: L40S 0.0019, A100 0.0016, H100 0.0020. H100 is 3.5× faster | A100 | H100 (FFT route) |
| After item 2 | cheapest card, batched | **A100 SXM** 0.00037, H100 0.00050, L40S 0.00088. H100 is 6× faster than L40S | **A100 SXM** 0.0010 or H100 0.0011. L40S 0.0036 | H100 (FFT) or H200 (dense G) |

Prices are Runpod on-demand: L40S $1.09/h, A100 SXM $1.79/h, H100 SXM
$3.99/h, H200 $5.29/h. Today's L40S runs at $0.013 per 1,000 inner. During this
session the L40S had no stock, and the A100 flickered between Low and none.
The order changes if:

- the A100 is unavailable, in which case use the H100 for n ≥ 3201;
- item 2 fails its extraction test for some instance family, in which case
  the SpMV path stays bandwidth-bound and favors the H100 (3.35 TB/s);
- 7λ goes dense-G, in which case an H200 is required.

## Confidence

| Claim | Confidence | Falsifier |
|---|---:|---|
| After the hot-row fix, host work is the largest term on A100 and H100 | 0.85 | Post-fix nsys on an H100 shows device time above 60% of wall |
| A device two-loop costs under 0.3 ms at n 3201 inside the solver | 0.8 | In-solver nsys shows the L-BFGS kernels above 0.5 ms per inner |
| The mode converter's constraints factor as row-and-column G rows plus a low-rank normalization (read from builder/modeconv.py `construct_matrices`) | 0.9 | The extraction check in item 2 |
| After items 1 and 2, the A100 SXM is cheapest per inner iteration at n ≥ 3201 | 0.6 | The three-GPU rerun after item 2 |
| The 7λ FFT route costs about 5 ms per inner on an H100 | 0.6 | An end-to-end 7λ operator benchmark above 10 ms per inner |
| cuBLAS fp64 emulation does not pay at our shapes on L40S-class cards | 0.75 | The same gpubench on an L40S shows emulated struct DGEMM faster than native (only the RTX PRO 6000 was measured) |

## State of the art, and what transfers

- **cuLoRADS** (Han et al., arXiv 2407.15049) is Julia on an H100. It uses
  cuBLAS and cuSPARSE, a compressed-outer-product kernel that never forms the
  dense n×n X, all constraints stacked into one SpMV, and λ_min on the CPU.
  Precision is unstated; mixed precision is future work. Our sparse path is
  the same design, so its per-inner advantage at n 3201 is the hot row plus
  host work. **LoRADS** (arXiv 2403.09133) is the CPU algorithm.
- **cuHALLaR** (Aguirre et al., arXiv 2505.13719) runs fp64 on one H200.
  Its inner solver is ADAP-FISTA. It reports up to 165× over HALLaR and 2× to
  25× over cuLoRADS. Its HSLR input format carries low-rank constraint
  matrices natively (user manual, arXiv 2508.15951). That is prior art for
  item 2's normalization. **HALLaR** is arXiv 2401.12490.
- **ALORA** (arXiv 2505.15775) and **CARDAL** (arXiv 2607.17933) are GPU
  Burer–Monteiro ALMs. CARDAL is multi-GPU with matrix-free L-BFGS, the
  closest design to ours, and reports 4× on 4 H100s.
- **SDPLR** (Burer and Monteiro, Math. Program. 95, 2003) has no GPU port.
- **cuPDLP.jl, cuPDLP-C and cuPDLPx** (arXiv 2311.12180, 2312.14832,
  2507.14051) are LP only; cuPDLPx reports 2.5× to 6.8× over cuPDLP.
  **PDCS/cuPDCS** (arXiv 2505.00311) covers LP, SOCP and exponential cones,
  and PSD support is unconfirmed. **CuClarabel** (arXiv 2412.19027) is a GPU
  interior-point solver on cuDSS with PSD cones. Multi-GPU LP:
  D-PDLP (arXiv 2601.07628) and SHARDLP (arXiv 2609.09108). No GPU first-order
  SDP solver of the PDLP type was found.
- **NVIDIA cuOpt** has GPU PDLP, GPU barrier (cuDSS) and a CPU dual simplex,
  and no SDP. Its PDLP `mixed` mode keeps the matrix in FP32 and vectors in
  FP64. **cuDSS** supports real and complex double, multi-GPU and multi-node
  (MGMN), uniform batches, refactorization, hybrid host and device memory, and
  a deterministic mode (0.7+). It is the tool for items 6 and 7.
- **SpMV load balancing.** Merge-path (Merrill and Garland, SC16), CSR-Adaptive
  (Greathouse and Daga, SC14) and CSR5 (Liu and Vinter, ICS15) all fix a hot
  row. cuSPARSE `CSR_ALG2` is bit-deterministic and `ALG1` may vary between
  runs (cuSPARSE docs). Measured above: both reach 0.34 to 0.78 ms on the
  hot-row shape.
- **CUDA Graphs** gained IF and WHILE conditional nodes in CUDA 12.4 (NVIDIA
  blog, "Dynamic Control Flow in CUDA Graphs with Conditional Nodes"). Ekelund
  et al. (arXiv 2501.09398) report over 1.4× from batching iterations into
  graphs.
- **fp64 emulation.** The Ozaki scheme (Numer. Algorithms 59, 2012) and Ozaki
  II (arXiv 2504.08009) report 7.4–9.8 TF on an RTX 4090. GEMMul8 needs CUDA
  12.9+. cuBLAS emulation: the NVIDIA blog (2025-10-24) and arXiv 2511.13778
  report 2.3× on GB200 and 13× on RTX PRO 6000 for large square GEMMs with
  ADP accuracy "equal to or better than native". The cuBLAS docs list fp64
  emulation for compute capability 8.x through 12.x from CUDA 13.0 Update 2,
  which matches what ran here. At our skinny shapes it lost.
- **Mixed precision with iterative refinement** for SDP: Mohammadisiahroudi
  et al. (arXiv 2312.11253). Our f32 phase plus fp64 polish is the same idea.
  ml-systems-tricks.md explains why an f32 correction SDP cannot reach the 7λ
  slack budget.
- **Batching.** MPAX (arXiv 2412.09734) vmaps same-shape LPs. Blin et al.
  (arXiv 2601.21990) batch PDHG by turning SpMV into SpMM. That is item 4's
  shared-G GEMM.
- **ML systems.** FlashAttention-style tiling and recompute (item 11) and
  ZeRO-style sharding (item 10) are covered. ml-systems-tricks.md has the
  rest, including why NVMe streaming and bf16 G do not transfer.
- **Datasheets** (NVIDIA pages). fp64 / fp64 tensor: A100 9.7/19.5 TF,
  2.0 TB/s, 40 MB L2. H100 SXM 34/67 TF, 3.35 TB/s, 50 MB L2, 80 GB. H200 the
  same compute with 141 GB at 4.8 TB/s. B200 ~37 TF per GPU (HGX 296 / 8).
  B300 ~1.25 TF per GPU (HGX 10 / 8). L40S ~1.43 TF fp64 (third-party; NVIDIA
  lists only fp32 91.6 TF), 864 GB/s, 48 GB, 96 MB L2.

Sources were read on 2026-11-02 by a research subagent, which opened the arXiv
abstract or HTML pages, the cuBLAS, cuSPARSE and cuDSS docs, and the NVIDIA
datasheet and blog pages. Unverified (search summary only): the LoRADS and
SDPLR details, the merge-path, CSR-Adaptive and CSR5 numbers, the D-PDLP
hardware, and the ALORA hardware.
