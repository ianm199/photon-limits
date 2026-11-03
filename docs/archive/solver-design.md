# solver-rs design

> Archived 2026-11-03 with solver-rs (now archive/solver-rs): its inner L-BFGS stalls on LDOS past 0.5λ (docs/inner-solve-prior-art.md). Current solvers: ipm/, completion/, gcd/ (README.md).

`solver-rs` is a Rust low-rank SDP solver for the bounds project. It exists to
test one question: does a solver that knows photonic structure beat running
cuLoRADS on the SDPA file? This document fixes the algorithm, the operator
interface, the complex Hermitian path, and where GPU kernels go later.

## Sources read

- LoRADS C source, github.com/COPT-Public/LoRADS at `cdf0950` (2025-06-18),
  cloned to `../scratch/lorads/src` and built as the reference binary
  (`../scratch/lorads/build.sh`). The parts that matter are
  `lorads_alg/lorads_alm.c` (phase 1), `lorads_alg/lorads_admm.c` (phase 2),
  `main.c` (driver and re-optimization) and `data/lorads_solver.c`
  (rank rule, dual update).
- cuLoRADS, arXiv 2407.15049. GPU port of the same algorithm. Its one real
  idea for us is section 3: concatenate all A_i into one sparse matrix over
  the union of their nonzero columns, so A(RRᵀ) is one SpMV over a
  "compressed outer product" vector, and A*(λ) is one transposed SpMV.
- cuHALLaR, arXiv 2505.13719. Low-rank augmented Lagrangian whose inner
  solver ends with a minimum-eigenvector Frank–Wolfe step. That step both
  escapes spurious stationary points and raises the rank by one. It also
  gives a dual-feasibility measurement for free.

## Problem form

The SDPA file holds the y-problem: minimize cᵀy subject to
F(y) = Σ yᵢFᵢ − F₀ ⪰ 0. The solver works on its dual, the X-problem, written
in minimization form as LoRADS does:

    minimize ⟨C, X⟩  subject to  ⟨Aᵢ, X⟩ = bᵢ (i = 1..m),  X ⪰ 0
    with C = −F₀, Aᵢ = Fᵢ, bᵢ = cᵢ.

X is block diagonal. Each block is one of three kinds:

| Kind | Variable | Factor | ⟨Aᵢ, X⟩ |
|---|---|---|---|
| `Sym` | real symmetric n×n | V ∈ ℝⁿˣʳ, X = VVᵀ | Σ entries |
| `Herm` | complex Hermitian n×n | V ∈ ℂⁿˣʳ, X = VVᴴ | μ·Re tr(HᵢX), μ = 2 |
| `Lp` | diagonal, x ≥ 0 | v ∈ ℝⁿ, x = v∘v | Σ aᵢⱼxⱼ |

The multiplier λ of the X-problem maps to SDPA y by y = −λ. The dual slack
is S(λ) = C − Σλᵢ Aᵢ = F(y). Any y goes to the certifier. The certifier
proves λ_min(F(y)) bounds and shifts along the identity direction. A y that
is close to optimal gives a certified bound close to the optimum.

## Algorithm

The solver is a Burer–Monteiro augmented Lagrangian method, LoRADS phase 1,
with HALLaR's eigenvector step for rank adaptation. LoRADS phase 2 (the
U/V ADMM splitting with CG) is left out of the spike. It exists to speed the
end game, and the certifier makes the end game cheaper for us: we need a
good y, not a 1e-8 primal.

Augmented Lagrangian, for residual r(V) = A(VVᴴ) − b:

    L(V; λ, ρ) = ⟨C, VVᴴ⟩ − λᵀr + (ρ/2)‖r‖²
    ∇_V L = 2·S(w)·V,   w₀ = 1,  wᵢ = −(λᵢ − ρ rᵢ)

Outer iteration k:

1. Inner solve. Minimize L over V by L-BFGS (memory 10) with an exact line
   search. Along a direction D, A((V+τD)(V+τD)ᴴ) = A(VVᴴ) + τq₁ + τ²q₂ with
   q₁ = A(VDᴴ + DVᴴ) and q₂ = A(DDᴴ). L along the line is a quartic in τ.
   Its derivative is a cubic, solved in closed form. This is LoRADS's
   `ALMLineSearch`. The objective row C is row 0 of the operator, so the
   line search needs no special case for it. The inner solve stops when
   ‖∇L‖/(1+‖C‖) falls below a tolerance that tightens with ρ.
2. Multiplier update λ ← λ − ρr.
3. Penalty update. ρ ← γρ when ‖r‖ did not fall below 0.25 of its previous
   value. γ = 2, ρ capped.
4. Dual check. Compute λ_min of each block of S(λ). It is the dual
   infeasibility, and its eigenvector u is a descent direction for the
   convex problem when λ_min < 0.
5. Rank step. When the inner solve converged and λ_min(S) < −ε on a block,
   append a zero column to V on that block. Then line-search along
   D = [0 … 0 u]. The quartic search finds the step size, so no step
   parameter is needed. Rank is capped at the Pataki bound,
   r(r+1)/2 ≤ m_b for `Sym` and r² ≤ m_b for `Herm`.
6. Stop on relative primal infeasibility, dual infeasibility and gap all
   below tolerance, or on the iteration cap.

Initial rank follows LoRADS: min(⌈2 ln n⌉, ⌊√(2·m_b)⌋+1, n), where m_b is
the number of constraints touching the block. Initial V is Gaussian from a
fixed-seed splitmix64 generator, so runs are reproducible.

Optional row scaling divides each Aᵢ and bᵢ by ‖Aᵢ‖₂ and C by ‖C‖₂. λ is
unscaled before it leaves the solver.

## Operator interface

Everything the algorithm does to the data goes through one trait. The SDPA
reader builds one implementation. A matrix-free Maxwell operator is another
implementation later.

```rust
pub trait SdpOperator<T: Real> {
    fn layout(&self) -> &Layout;                 // m, blocks, kinds
    /// out[0] = <C, sym(U Vᴴ)>, out[i] = <A_i, sym(U Vᴴ)>
    fn apply_a(&self, u: &Factors<T>, v: &Factors<T>, out: &mut [T], prof: &mut Profile);
    /// out = S(w)·V with S(w) = w₀C + Σ wᵢAᵢ
    fn apply_s(&self, w: &[T], v: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile);
    /// smallest eigenpair of block b of S(w), in f64
    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError>;
}
```

The SDPA operator stores data the cuLoRADS way:

- One union sparsity pattern per block: every (row, col) with row ≤ col that
  any of C, A₁..A_m touches.
- One CSR matrix 𝒜 of size (m+1) × P over the pattern. Row 0 is C.
- `apply_a` is two kernels: the compressed outer product x̄ₚ = (VVᴴ)_{cr}
  for each pattern entry p = (r, c), then the SpMV 𝒜x̄.
- `apply_s` is two kernels: the transposed SpMV s = 𝒜ᵀw gives S(w) on the
  pattern, then a CSR SpMM S·V.
- `min_eig` builds S(w) dense in f64 and calls faer's self-adjoint
  eigensolver for blocks up to 1024. Larger blocks use Lanczos with full
  reorthogonalization driven by the f64 S·v product.

The hot kernels are hand-written loops over row-major factors. Those loops
are the ones that become GPU kernels, and writing them out fixes the
reduction order. faer does the dense eigensolves, where the order does not
leak into the trace beyond the returned values.

A matrix-free Maxwell operator implements the same trait. Its `apply_s` is
S(w)·V = (w₀C + Σwᵢ Aᵢ)V, where for photonic bounds the Aᵢ are a few dense
low-rank terms plus diagonal projections and the Green's-function
operator. The trait does not care how that product is formed.

## Complex Hermitian data

The builder writes complex Hermitian blocks embedded as the real symmetric
[[Re H, −Im H], [Im H, Re H]]. The embedded block doubles n, doubles the
rank needed (each eigenvalue appears twice) and stores each complex entry
up to four times.

`solver-rs --complex-native` inverts the embedding. It checks every matrix
on a 2n block for the exact pattern: top-left equal to bottom-right bit for
bit, top-right antisymmetric with a zero diagonal. Only then does it
convert the block to `Herm` with H = A + iB, where B is minus the top-right
block. Any mismatch keeps the block real. On a converted block ⟨F_emb,
X_emb⟩ = 2·Re tr(HX), so the multiplier μ = 2 keeps b and y unchanged. The
y from a complex-native solve certifies against the original embedded file
with no conversion.

Complex kernels use interleaved (re, im) storage. Per inner iteration a
complex entry costs one complex multiply-add per rank column (8 flops on
n×r). The embedding costs four real entries per complex entry on 2n×2r, 16
flops. The expected saving is 2× in flops and 2× in factor memory, plus a
smaller Pataki cap (r² ≤ m against r(r+1)/2 ≤ m on twice the dimension).
`docs/archive/solver-rs-decision.md` reports the measured saving.

## Precision

Factors, operator data and the four hot kernels run in `T ∈ {f32, f64}`.
The m-sized vectors (b, r, λ, line-search coefficients) stay in f64 in both
modes. They cost O(m) and carry the dual. The dual y written for the
certifier is always f64. The certifier holds the guarantee, so f32 only
costs bound tightness, never validity. The decision memo measures that cost.

## Traceability

- `tracing` spans: `solve` → `outer{k}` → `inner` / `rank_step` / `dual_check`,
  and one span per kernel call (`outer_product`, `spmv_a`, `spmv_at`,
  `spmm_s`, `line_search`, `lbfgs`, `eig`).
- `trace.jsonl`: one record per outer iteration. It holds primal and dual
  objective, physical bound, relative primal and dual infeasibility, gap,
  ρ, rank per block, inner iterations, step sizes (min, max, last), the
  L-BFGS memory in use, call counts and flop counts per kernel, bytes held,
  and the deterministic flag.
- `timing.jsonl`: wall seconds per kernel per iteration, the untimed
  remainder, the iteration wall time and RSS. The kernel times plus the
  remainder sum exactly to the iteration time.
- `certify.jsonl`: every N outer iterations the solver writes y to
  `duals/y_<k>.txt` and runs the certifier CLI. Each record holds the
  certifier's status, certified physical bound and correction.
- Deterministic mode runs single-threaded with fixed seeds and keeps every
  wall-clock quantity out of `trace.jsonl` and `certify.jsonl`. Two runs
  give byte-identical files. A `--time-limit` is refused in this mode.
- `solver-report <run>` prints a summary table and writes `chart.svg`:
  residuals against iteration, and raw dual objective plus certified bound
  against wall time (the anytime certified bound).

## Where GPU kernels go

| Kernel | CPU now | GPU later | Precision |
|---|---|---|---|
| compressed outer product | loop over pattern, dot of two factor rows | one thread per pattern entry (cuLoRADS `CompressedOuterProduct`) | f32 or f64 |
| 𝒜x̄ | CSR SpMV | cuSPARSE SpMV | f32 or f64 |
| 𝒜ᵀw | CSR transposed SpMV | cuSPARSE SpMV with transpose, or a CSC copy | f32 or f64 |
| S·V | CSR SpMM | cuSPARSE SpMM | f32 or f64 |
| L-BFGS, axpy, dots | loops | cuBLAS | f32 or f64 |
| line search, λ, ρ | f64 scalar code | host | f64 |
| λ_min(S) | faer dense / Lanczos | Lanczos on device, small tridiagonal on host | f64 |

The four data kernels are the whole per-iteration cost (see the measured
profile in the decision memo). A matrix-free Maxwell operator replaces the
𝒜 kernels with a sparse Helmholtz solve or FFT Green's-function apply.
