# Sparse field-form interior-point solver for LDOS bounds

2026-11-02. Owner: sparse-ipm thread. Code: archive/sparse-ipm/ (the solver), builder/ldos_field.py (the instance). Pod slot
`sparse-ipm`.

The formulation section was written before the code. The Result section
says what was measured. Numbers marked "estimate" come from operation counts.

## The formulation

### Dense form, for reference

The dense LDOS instances (builder/ldos_g.py, ipm/ldos_ipm.py) use the
complex vector w = (P, s), with P the polarization on the N design pixels and
s = 1 the homogenizing coordinate. Row j of K = [χ⁻¹I − G, −E_i] gives the
pixel constraint conj(P_j)(K_j w) = 0, with real and imaginary parts as two
constraints. The dual is

    min t  s.t.  S_d(a, b, t) = Herm(diag(a − ib) K) + t e_s e_sᵀ − F₀ − εI ⪰ 0,

with F₀ the Hermitian form of Re(conj(s)(−½) g·P)/ρ_vac and ε the shift that
makes the dual strictly feasible. G is the dense N × N Green's matrix.

### Design-field form

Use the total field on the design cells as the variable: w′ = (E_D, s). The
FDFD equations are M E = f s + ω² R_Dᵀ P on the whole grid, with
M = −Δ_h − ω² plus PML, f the scaled point source and R_D the design
restriction. On background cells the right side has no P. So once E_D is
fixed, the background field solves M_bb E_b = f_b s − M_bD E_D, a sparse
system with a unique solution. Only the design cells next to the background
enter M_bD. Call that boundary ring Q; it has 4L − 4 cells for an L × L
design. Then

    E_b = h s − Y E_Q,   h = M_bb⁻¹ f_b,   Y = M_bb⁻¹ M_bQ,
    P = A E_D + a s,     A = (M_DD − M_Db Y Π_Q)/ω²,   a = M_Db h/ω².

A is the 5-point stencil divided by ω², plus one dense |Q| × |Q| block from
the exterior. Write u_j for row j of U = [A a] and v_j = u_j/χ − e_j. The
pixel constraint becomes conj(u_j·w′)(v_j·w′) = 0. The objective needs
g·P = (G₀P)(source) = E(source) − E_i(source) s, which is a row r supported
on Q and s. The dual slack in these coordinates is

    S_f(a, b, t) = Herm(Uᴴ diag(a − ib) V) + t e_s e_sᵀ − C_f,
    C_f = Herm(−e_s rᵀ/(2ρ_vac)) + ε (UᴴU + e_s e_sᵀ).

Its pattern is the 13-point stencil on the design grid, one dense block on
Q ∪ Q₂ ∪ {s} (Q₂ is the next ring in, about 8L cells), and nothing else. At
7λ that block is about 2,240 × 2,240.

Princeton's App. A.2 uses p′ = G₀P. Since A E_i + a = 0, P = A p′, so
p′ = E_D − E_i s, and their form is this one shifted by the incident field.
Their "0.2% dense at 4λ" is the 13-point stencil plus the boundary block.

### Equivalence with the dense form

Let T map (E_D, s) to (P, s): T = [[A, a], [0, 1]]. Its inverse is
E_D = G P + E_i s, provided A G = I and A E_i + a = 0. Both identities follow
from the construction: given (P, s), the field E = M⁻¹(f s + ω²R_DᵀP) has
design part G P + E_i s and satisfies the background equations, so the
elimination recovers it. Under w = T w′:

- u_j·w′ = P_j,
- v_j·w′ = P_j/χ − (G P)_j − E_i,j s = K_j w,
- r·w′ = g·P, and the ε term ε(‖P‖² + s²) is ε w′ᴴ(UᴴU + e_s e_sᵀ)w′.

So S_f(y) = Tᴴ S_d(y) T for every y, with the same y. T is invertible, so
S_f(y) ≻ 0 exactly when S_d(y) ≻ 0. The two duals have the same feasible set
and the same objective t. They are the same SDP, and the same y certifies
both. The primal matrices are related by X_f = T⁻¹ X_d T⁻ᴴ.

The identities hold in floating point to the accuracy of the sparse solves.
`builder/ldos_field.py --dense-spec` checks them against the dense
instance files the certified runs used:

| Instance | N | max ‖AG − I‖ | ‖AE_i + a‖ / ‖a‖ | ‖r_D G − g‖ / ‖g‖ | E_i, scale, ρ_vac vs spec |
|---|---:|---:|---:|---:|---|
| 0.5λ | 400 | 1.9e-15 | 6.3e-15 | 3.0e-15 | 5e-16, equal, equal |
| 1λ | 1,600 | 1.7e-14 | 1.2e-14 | 5.4e-15 | 1.7e-15, equal, equal |
| 2λ | 6,400 | 1.9e-14 | 1.5e-14 | 7.7e-15 | 2.0e-15, equal, 5e-16 |

The dense G files themselves carry a spot-check error of 9e-15. Within that
precision the instances are the same.

### How this differs from the full-grid field form

docs/sparse-certificate.md keeps the field on every grid cell and enforces
the background equations L x = 0 through one extra multiplier ν on LᵀL
(Finsler). The design-field form eliminates the background exactly instead:

- No ν. The full-grid dual reaches the dense value only as ν → ∞, and an IPM
  would push ν up along the central path, with κ(F) growing like ν‖L‖²/ε.
  With ε = 1e-10 that is out of f64 reach.
- One dense block of about 8L × 8L. In 2D that is small. In 3D the boundary
  is the whole surface of the design region, so the dense block grows with
  the slab area and the full-grid form, or a KKT form, is needed there (see
  the 3D section).

builder/ldos_sparse.py writes the full-grid form with one multiplier per
background row, which raises m from 2N + 1 to about 2N + 1 + (grid cells −
N). This note does not use it.

## Result

- **The design-field SDP is the dense SDP.** It is a congruence of the dense
  form, so the same y certifies both. A G = I holds to 2e-14 against the
  certified instances (table above).
- **Dual scaling failed its first falsifier.** It converges at short-step
  rates on this problem (section below), so it was dropped before 0.5λ.
- **The solver that runs is the dense IPM's HKM method with a sparse S.**
  The dual slack is the sparse design-field matrix. The primal X stays
  dense. Started from the image of the dense start point, it produces the
  dense IPM's iterates: same step lengths to 10 digits, same iteration
  counts.
- **It reproduces every dense certified value**, through both certifier
  modes (`dense-ldos` with the G files, `sparse-ldos` with no G):

| Case | Dense IPM certified | Sparse IPM certified | Relative difference | Iterations to 1e-8 of the dense dual (sparse / dense) | Certificate margin, shift / proof error |
|---|---:|---:|---:|---:|---:|
| 0.5λ, Im χ 1e-2, ε 1e-10 | 1.6465721696 | 1.6465721696 | 1.4e-11 | 57 / 57 | 744 |
| 1λ, Im χ 1e-2, ε 1e-10 | 3.8100939958 | 3.8100939958 | 2.0e-13 | 76 / 76 | 158 |
| 1λ, Im χ 1e-4, ε 2e-11 | 4.5733051352 | 4.5733051352 | 1.0e-12 | 55 / 55 | 28 |
| 2λ, Im χ 1e-2, ε 1e-8 | 12.693390765 | 12.693390783 | 1.5e-9 | 70 / 70 (dual stall stop) | 1.06 (dense dual: 13.1) |
| 2.5λ, Im χ 1e-2, ε 3e-8 | none (no dense G) | **16.918909** | | 84 to the dual stall stop | 43 |

  The margin column is the certifier's shift divided by its proof error
  bound in `sparse-ldos` mode (certifier sources 8bd3d616… and 6478382b…
  give identical results). Both modes give bit-identical bounds wherever a G
  file exists. 2.5λ is new: certified R-free from the sparse spec alone in
  3 s on the desktop. It sits between 2λ (12.693) and the GPU dense 3λ point
  (20.695), and its primal is not usable (infeasibility 1.4 at the end), so
  the gap to the relaxation value is unmeasured.
- **It does not scale past dense memory.** X and the Schur matrix are dense,
  so memory grows as N² and time as N³. On CPU it is no faster per iteration
  than the dense IPM at 2λ (34 s on 16 threads against 24 s on 46). The
  projection to 7λ is hours per iteration and about 0.4–1.4 TB.

Spend: one c8a.16xlarge pod (slot sparse-ipm), 2.78 h, $9.64.

Runs: runs/20261102T201854Z-desktop-sparse-ipm-L0p5-imchi2-eps1e-10,
runs/20261102T202804Z-c8a.16xlarge-sparse-ipm-L1-*,
runs/20261102T203305Z-c8a.16xlarge-sparse-ipm-L2-imchi2-eps1e-8,
runs/20261102T203852Z-c8a.16xlarge-sparse-ipm-timing-*,
runs/20261102T213103Z-c8a.16xlarge-sparse-ipm-timing64-L3-dense,
runs/20261102T213748Z-c8a.16xlarge-sparse-ipm-L2p5-imchi2-eps3e-8.

## First design: dual scaling, falsified

The plan was a DSDP-style dual-only method, because it needs only S, which is
sparse. `archive/sparse-ipm/proto_ds.py` implements it with dense algebra at 0.5λ.
Its operators check against brute-force traces: the congruence S_f = Tᴴ S_d T
to 3e-16, the Schur matrix to 6e-12, the gradient to 4e-16.

The method converges, but at short-step rates:

- From the dense IPM's optimal dual pushed 1e-2 into the interior, a
  centered barrier method took the relative gap from 0.86 to 0.015 in 150
  iterations. Long-step variants (μ cut until the Newton decrement is 10–50)
  did worse.
- Potential-reduction steps drove single-pixel directions of S to 1e-13 and
  then stalled with the Newton decrement pinned near √3.
- The DSDP primal bound X(μ) needs exact Newton directions. With the Schur
  matrix at condition 1e17 it produced a "lower bound" of 17.8 against an
  optimum of 0.706, so it cannot steer the method here.

The 3× iteration budget (186 at 0.5λ) is out of reach on this evidence.
Confidence 0.75 that no tuning of a pure dual method fixes it: the dual
feasible set is very elongated (tr X* = 5.6e3 at 0.5λ), and only the primal
side of a primal-dual method rescales it.

## What runs: HKM with a sparse dual slack

`archive/sparse-ipm/sparse_ipm.py` is ipm/ldos_ipm.py's algorithm (HKM direction,
Mehrotra corrector, infeasible start) in field coordinates:

- S is a scipy sparse matrix with the design-field pattern. CHOLMOD
  (scikit-sparse 0.5) factors it. Below n = 30,000 the solver factors S
  dense instead, because CHOLMOD chose a simplicial factor whose
  multi-right-side solves ran at about 9 GFLOP/s, slower than a GEMM with
  S⁻¹ (`--sinv-dense-max-n 0` forces the sparse path).
- X is dense. Every product with K becomes a product with the sparse U:
  V H Uᴴ = (U H Uᴴ)/χ − (H Uᴴ)[:N], so each Schur build needs one
  sparse-times-dense product per matrix.
- X dS W and the corrector term come from multi-right-side solves with S,
  or GEMMs with W on the dense path.
- HKM is equivariant under X → T⁻¹XT⁻ᴴ, S → TᴴST. The start
  X₀ = ξT⁻¹T⁻ᴴ, S₀ = ζTᴴT is the image of the dense solver's ξI, ζI, so
  the iterates are the dense solver's. At 0.5λ the objectives agree to 3e-10
  in the first iterations and the step lengths to 10 digits.

**Open defect: the primal loses precision in field coordinates.** The
constraint values 𝒜(X) carry about 1e3 times the dense rounding. Late in a
run the primal infeasibility climbs: at 2λ it went from 1e-6 at iteration 50
to 0.96 at iteration 69, while the dual kept converging to the dense value.
The final duals then sit closer to the boundary: the 2λ certificate margin is
1.06 against 13.1 for the dense dual, and the iteration-60 dual has 6.4.
Two fixes. `--pinf-guard 10` stops when the primal infeasibility rises
tenfold after the gap passes 1e-6 and returns the dual from the best
iteration. At 0.5λ it fires 4 iterations early and halves the margin (339
against 744), so it is off by default and untested at 2λ. The other fix,
untested, is to carry X in P coordinates (X_d = T X_f Tᴴ), which the Schur
projections already are.

## Cost per iteration, measured

c8a.16xlarge, 16 threads, dense-S path, median of 3 iterations at
Im χ 1e-2 (runs/20261102T203852Z-…-timing-*):

| Size | N | Seconds per iteration | Peak memory | Largest phases |
|---|---:|---:|---:|---|
| 1λ | 1,600 | 2.1 | 0.75 GB | |
| 1.5λ | 3,600 | 8.9 | 3.3 GB | |
| 2λ | 6,400 | 34 | 9.9 GB | |
| 2.5λ | 10,000 | 94 | 24 GB | |
| 3λ | 14,400 | 229 (151 on 64 threads) | 49 GB | direction 89 s, step on X 36 s, right sides 31 s, Schur build 31 s, Schur Cholesky 6.4 s |

- **Fit, 1.5λ to 3λ.** Time grows as N^2.33 and memory as N^1.96. Memory is
  about 240 N² bytes: this implementation holds a dozen dense n × n arrays.
- **The CHOLMOD path** fits N^2.30 and is 2.4× slower at 3λ (540 s). Its
  sparse factorization takes 0.6 s at 3λ and grows as N^1.5. Its
  multi-right-side solves take 81 s per batch of n.
- **The fitted exponent is not yet the asymptote.** The phases that cost
  N³ (dense Cholesky of X and of the Schur matrix, the triangular solves for
  the X step length, the GEMMs with W) are 183 of the 229 s at 3λ, and
  their own fits are still at N^2.3–2.7.

### Projections

| Target | N | Fit N^2.33 (16 threads) | N³ model from 3λ (16 threads) | Memory, this code | Memory, lean |
|---|---:|---:|---:|---:|---:|
| 7λ | 78,400 | 3.3 h per iteration | 8.6 h per iteration | 1.35 TB | 0.39 TB |
| 100 λ² (10λ × 10λ) | 160,000 | 17 h per iteration | 71 h per iteration | 5.5 TB | 1.6 TB |

- The N³ model scales the 183 s of N³ phases by (N/14,400)³ and the rest by
  N². It is the one to plan with. Confidence 0.7 that a 7λ iteration of this
  code takes more than 5 h on 16 CPU threads; falsifier: a measured 4λ
  iteration under 300 s on 16 threads.
- **Lean** means X, the Schur matrix and one dense temporary
  (16 + 32 + 16 N² bytes), with every S⁻¹ product done by sparse solves.
  The work that no implementation of this method avoids is the Cholesky of X
  (4/3 n³ real flops) and of the Schur matrix (8/3 N³): 6.4e14 and 1.3e15
  flops at 7λ, 5.5e15 and 1.1e16 at 100 λ². At 7λ that is about 30 minutes per
  iteration on a 64-core node at 1 TFLOP/s, 40–60 h per solve; on 8 GPUs with
  distributed dense Cholesky, under a minute per iteration.
- **The $10 pod.** At 3λ, 151 s per iteration on 64 threads times about 100
  iterations is 4.2 h, $14.5 on a c8a.16xlarge. 2.5λ (67 s per iteration,
  about 80 iterations, $5) is the largest size that fits; that run is in the
  table above.

**What this means for the route past 7λ.** The field form removes the dense
Green's matrix from the instance and from the certificate: `sparse-ldos`
proves a bound at 7λ in about 13 s per attempt and 4.5 GB. It does not remove
dense matrices from a second-order solver with per-pixel multipliers. X and
the Schur matrix are both dense, the Schur matrix is twice the bytes of G,
and both Cholesky factorizations are N³. 100 λ² with per-pixel multipliers
needs about 1.6 TB of distributed dense algebra per iteration. Getting under
that needs fewer multipliers (pixel clusters; m drops 4× per 2 × 2 cluster,
the Schur Cholesky 64×) or a Schur-free Newton solve, which needs a
preconditioner for the near-null band of S that nobody has
(docs/inner-solve-prior-art.md).

### 3D thin slab (estimate)

Take a slab of 120 × 120 × 9 voxels (4λ × 4λ × 0.3λ at λ/30), vector field,
one complex constraint per voxel: N = 130k, so n ≈ 3.9e5 complex for X and
m = 260k for the Schur matrix. X alone is 2.4 TB and its Cholesky 7.9e16
flops; the Schur matrix is 540 GB. The design-field form also loses its
sparsity there: the eliminated exterior couples both slab faces densely
(2 × 120² cells × 3 components, a 120 GB block). A slab needs the full-grid
KKT form for S, as the `sparse-ldos` certifier already uses, and it is out of
reach for this method on any single node. Confidence 0.6.

## The certificate

The solver writes y in the dense-ldos order (m = 2N + 1, normalization last),
which is the `sparse-ldos-v1` format of docs/sparse-certificate.md.
`builder/ldos_field_spec.py` writes the matching `sparse-ldos-v1` spec from
builder/ldos.py's grid and PML. `certify sparse-ldos` accepted every y above
and gave the same bound as `dense-ldos` on the G files, bit for bit. No change
to the certificate design is needed.

The margin trend from the solver side (shift / proof error): 744 at 0.5λ,
158 at 1λ, 28 at 1λ with Im χ 1e-4, 1.06 at 2λ (ε 1e-8), 43 at 2.5λ
(ε 3e-8). The proof error grew 14× from 0.5λ to 1λ and 120× from 1λ to 2λ
(7e-13, 9.7e-12, 1.2e-9 on the dense 2λ dual), then 7e-10 at 2.5λ. So ε has
to grow with L, and ε·tr X* is what it costs. The 2λ outlier is
the late-run primal defect above: the dense IPM's 2λ dual, 1.5e-5 away in y,
has margin 13.

## Falsifiers

1. 0.5λ within 1e-6 and 186 iterations: **passed** (1.4e-11, 60).
2. 1λ within 1e-6 and 255 / 225 iterations: **passed** (2e-13 and 1e-12;
   the dense counts).
3. 2λ matches 12.693391: **passed** (12.693390783, 1.5e-9).
4. Per-iteration growth from 0.5λ to 3λ: N^2.33, with N³ phases at 80% of
   the 3λ time. The Schur Cholesky alone is 3% at 3λ; the X-side dense work
   dominates.

## Confidence

| Claim | Confidence | Falsifier |
|---|---:|---|
| The design-field SDP equals the dense SDP, same y | 0.98 | A y that certifies in one form and fails in the other by more than 1e-12 |
| The sparse IPM follows the dense IPM's iterates | 0.95 | A run whose step lengths differ from the dense trace before the gap reaches 1e-6 |
| Dual scaling cannot meet 3× the dense iteration count here | 0.75 | A dual-only method reaching 1e-8 at 0.5λ in under 186 iterations |
| A lean implementation needs 0.4 TB and about 30 CPU-node minutes per iteration at 7λ | 0.6 | A measured 4λ or 5λ iteration off the N³ model by more than 2× |
| 100 λ² per-pixel needs distributed dense algebra | 0.85 | A Schur-free Newton solve under 100 Krylov steps per iteration |
