# A sparse certificate for 100 λ² and 3D bounds

Design note, 2026-11-02. The certifier now implements a variant of the proof
below: see the proposal section at the end.

## The problem

At G1 density (3,600 design pixels per λ²), a 2D design region of 100 λ² has
about 360k pixels. In the Green's-function form the SDP variable is
x = (Re y, Im y, α), so n ≈ 720k. Every constraint matrix Aᵢ carries a row of
the dense background Green's function G. F(y) = Σ λᵢAᵢ + λ_Q Q + μI − P is
therefore dense:

- it has n² ≈ 5e11 entries, about 4 TB in f64;
- a Cholesky witness, which is what the certifier builds today, is out of
  reach by several orders of magnitude.

The solver hits the same wall. solver-rs measured what one matrix-free
Green's apply costs with a waveguide background:

| design pixels | matrix-free inner iteration | dense G_design inner iteration |
|---:|---:|---:|
| 400 | 91 ms | 1.5 ms |
| 1,600 | 1.9 s (8 threads) | 25 ms (1 thread) |

Each apply is an FFT convolution plus a GMRES solve on the eliminated
background pixels, about 46 iterations
(`runs/*-green-bench/bench.jsonl`). The background, which G hides, is paid
again on every apply.

## The field reformulation

Gertler, Kuang, Christie, Li and Miller ("Many photonic design problems are
sparse QCQPs", Sci. Adv. 11, eadl3237, 2025; tutorial section 5.3) make the
field the primary variable instead of eliminating it. For the g1 family:

- **Variables.** x = (E, p, α) with E the total field on every grid point of
  the simulation domain (real and imaginary parts), p the polarization on the
  design pixels, and α the excitation scale. n = 2N + 2N_d + 1.
- **Physics, a sparse linear equality.** L x = 0 with
  L = [A₀ | −k² P_dᵀ | −s]. A₀ is the background Helmholtz operator on the
  grid: a 5-point Laplacian, k²(1 + χ_bg) for the waveguide, and a PML. s is
  the source. Every column of L has a handful of entries.
- **Material constraints, now local.** pᵢ(Eᵢ − pᵢ) ≥ 0 for each pixel
  component. Each Aᵢ touches only (Eᵢ, pᵢ) and is a 2×2 block. G appears
  nowhere.
- **Objective and normalization.** P and Q live on the target-line field
  variables only: a dense block of size 2n_t, which is 122 for G1.
- **The trace direction μI** stays as it is.

The lifted SDP must enforce L X = 0, not just L X e_α = 0. Otherwise the
relaxation is weaker than the Green's form. X ⪰ 0 and L X = 0 together are
equivalent to the single constraint tr(LᵀL X) = 0, because LᵀL ⪰ 0. The dual
gains one scalar ν:

    F(y) = Σᵢ λᵢ Aᵢ + λ_Q Q + μ I − P + ν LᵀL.

Every term is sparse. LᵀL of a 5-point stencil is a 13-point stencil, with
2×2 real-imaginary blocks. The pixel terms are 2×2. The target block is small
and dense. α adds one dense row and column, which is ordered last.

**Equal strength, by Finsler's lemma.** Suppose the local part
F₀ = F(y) − νLᵀL is positive definite on null(L). Then some finite ν makes
F₀ + νLᵀL ≻ 0. The null space of L is exactly the set the Green's form
parametrizes, with E = A₀⁻¹(k²P_dᵀp + αs). So the sparse dual certifies the
same bound as the dense one for the same discretization, up to the margin
that ν needs.

One caution. A₀ with a PML is a different discretization from the
free-space integral equation behind G1. The two give close but not identical
bounds. The field form is a new instance family, cross-checked against the
Green's form on small sizes, not a re-encoding of g1.

## How the certifier would prove F(y) ⪰ 0

The certifier's sparse path does this today for blocks up to n ≈ 20k (faer
AMD, supernodal LLᵀ bisection, verified residual). It scales as follows.

1. **Assemble F(y) with error bounds.** Every entry is a sum of a few
   products. Interval arithmetic (directed rounding) replaces the exact
   rationals used at small n, at O(nnz) cost.
2. **Order and factor.** Nested dissection on the grid graph, with the α
   row last. Supernodal LLᵀ of F + σI in f64 for a small shift σ > 0. A
   failed factorization doubles σ, as the bisection does now.
3. **Verified residual.** Bound ‖F + σI − L̃L̃ᵀ‖₂ by the maximum row sum of
   |E| (Gershgorin). Compute it in interval arithmetic over the pattern of
   L̃L̃ᵀ. The cost is the same order as the factorization's flops.
4. **Weyl.** λ_min(F) ≥ −σ − ‖E‖. Then shift μ by the deficit, as now. The
   certified bound is cᵀy plus R times the shift.

The certifier stays independent of the solver. It receives y and ν, plus the
field-form instance as a stencil description (grid, χ, PML parameters, s,
design mask, target), not as an SDPA file. The instance description must
carry its own sha256, and the certifier must rebuild L from it.

The conditioning risk sits in ν. ν must be large enough to push F₀ positive
off null(L), so κ(F) grows like ν‖L‖²/margin. The f64 factorization keeps
the verified residual below the margin only while κ stays under about 1e10.
If it does not, preconditioning L (scaling rows by the local k²χ) is the
first remedy. A Schur complement onto the design and target variables is the
second, but it is dense in N_d and would undo the gain.

## Expected memory and time

The fill estimates use George's nested-dissection constants for a 5-point
grid, nnz(L̃) ≈ 7.75 N log₂ N and about 10 N^1.5 flops. They are then scaled
by 8 for 2×2 blocks and the 13-point stencil of LᵀL. Design and target
variables add only local couplings and one dense α row. The CPU rate assumed
is 50–200 GFLOP/s for a supernodal Cholesky on 32–64 cores.

| Case | Grid points N | n | nnz(L̃) | Memory | Factor flops | Time |
|---|---:|---:|---:|---:|---:|---|
| 2D, 100 λ² design, about 14 λ × 14 λ domain with PML, h = λ/60 | 0.71M | 2.1M | about 8.5e8 | about 7 GB | about 2e11 | 1–5 min factor, about the same for the verified residual |
| 3D slab, 6 × 6 × 1 µm, h = 40 nm, vector E | 0.56M × 3 | 3.4M | about 2.5e9 (fill ~ n^{4/3}) | about 20 GB | about 1e13 | 1–4 h |
| 3D cube, 6 × 6 × 6 µm, h = 22 nm (20 points per λ in Si at 1.55 µm), vector E | 2e7 × 3 | 1.2e8 | about 6e10 | about 0.5 TB | about 1e16 | out of reach for a direct witness |

So the 2D 100 λ² certificate is a workstation job, and so is a thin 3D
slab. The full 6 µm cube needs a different proof: an indirect or hierarchical
bound, such as a certified domain-decomposition (Schwarz) lower bound on
λ_min, or an H-matrix factorization with a verified error bound. That is a
research problem, not an engineering one.

The solver side improves along with it. In field form one BM iteration costs
about O(nnz(L)·r) for ‖L V‖_F² and its gradient, plus O(n r) for the local
constraints. No background solve appears. The hard part becomes enforcing
L V = 0 under the augmented Lagrangian: LᵀL is ill-conditioned (κ grows like
(kh)⁻⁴), so the solver needs a preconditioner. Multigrid for the Helmholtz
operator is the hard case.

## Confidence

| Claim | Confidence | Falsifier |
|---|---:|---|
| The field-form dual with ν LᵀL certifies the same bound as the Green's form for one discretization | 0.75 | On a 400-pixel instance built both ways (PML grid), the two certified bounds differ by more than the discretization gap of their forward solves |
| A ν exists with κ(F) < 1e10, so the f64 witness with a verified residual succeeds on 2D sizes | 0.5 | A 1,600-pixel field-form instance whose smallest certifiable shift σ exceeds the margin at every ν |
| 2D 100 λ² certifies in under 30 min on one 64-core CPU node | 0.5 | The fill or flop count measured at 6,400 and 25,600 pixels extrapolates above the table by more than 4× |
| The full 3D 6 µm cube needs a non-direct proof | 0.85 | A measured 3D slab fill exponent below 1.2 |

The cheapest next step: build a 400-pixel PML field-form instance, write
its F(y) from the dense Green's-form dual by back-substitution, and run the
existing sparse certifier path on it. That tests the first two rows before
any certifier work.

## Proposal: the certifier's sparse-ldos-v1 interface (2026-11-02)

The certifier side is built: `certify sparse-ldos --spec S.json --y Y`
(certifier/README.md, "sparse-ldos mode"). This section is the format the
sparse solver should write and read. Changes go here as proposals first.

**What the solver hands over.**

- The spec, `sparse-ldos-v1`: the dense-ldos spec without G, plus the grid
  (nx, ny, inv_h2, omega_sq, and the PML as 1/s at integer and half points
  per axis), the design square and the source cell. The certifier rebuilds
  M from those numbers by a fixed sequence of binary64 operations, and the
  instance is defined by the result. `certifier/scripts/make_sparse_spec.py`
  writes the spec from an existing dense spec and its grid description.
- y alone, in dense-ldos order (m = 2N + 1, the normalization last). No ν.

**Why no ν.** The design above certifies F₀ + νLᵀL. On the 0.5λ IPM dual
that matrix has negative eigenvalues of −3e-9 at ν = 1 while its norm is
1.6e8, and it is positive only past ν ≈ 1e4, where rounding at u‖F‖ is far
above the 1e-10 margin. Finsler squares the condition number. The certifier
instead proves F ≻ 0 on null(L) from the inertia of the saddle-point matrix
[[F + β(EᴴL + LᴴE), Lᴴ], [L, 0]] (congruent to [[F, Lᴴ], [L, 0]]): an
unpivoted LDLᴴ witness with at most rows(L) negative pivots, and a
double-double residual below the shift. Its condition number is the
problem's own, so the dense IPM duals certify unchanged.

**Measured.** The four dense IPM duals (0.5λ, 1λ at Im χ 1e-2 and 1e-4,
2λ) certify the dense-ldos values bit for bit, in 0.6 to 2 s. One proof
attempt at 7λ costs 13 s and 4.5 GB, and at 10λ (100 λ²) 31 s and 9 GB, on
one desktop. A proof is about a dozen attempts' factorizations plus one
residual.

**What the solver should aim for.** Strict feasibility with margin above
the certifier's proof error, as for dense-ldos: the error was 1.4e-12 at
0.5λ and 1.1e-9 at 2λ in the equilibrated units, against margins 300x and
13x larger. A dual that misses gets the identity correction on y_m.

**Open.** The G1 family in field form (open boundary, so no PML grid) is
not covered: the format is LDOS-only. 3D needs a vector stencil and a
different `grid` block.
