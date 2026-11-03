# verify2: a second certifier, written independently of certifier/

verify2 re-proves SDPA y-problem bounds in Python, and field-form LDOS
(`sparse-ldos`) bounds in Python with numba kernels. It was written from the
certificate math alone, before anyone on the audit read certifier/ source, and
it uses a different proof of the smallest eigenvalue. A number that both
certifiers accept rests on two independent arguments.

## Use

```
verify2/env.sh python3 verify2/verify2.py --sdpa X.dat-s --meta X.json --y Y [--out R.json]
verify2/env.sh python3 verify2/recheck.py CERT.json ...   # re-verify certifier/ results by their input hashes
verify2/env.sh python3 verify2/test_planted.py            # planted bad duals on the G0 known answers
verify2/env.sh python3 verify2/sparse_ldos.py --spec S.json --y Y [--out R.json] [--threads N]
verify2/env.sh python3 verify2/test_sparse_planted.py     # planted bad duals on the 0.5λ field-form instance
```

`Y` is `.npy` or whitespace/comma separated text. The metadata needs
`identity_direction_index`, `sense.scale`, `sense.offset` and `sdpa_sha256`,
as for certifier/. Exit code 0 means certified, 2 means refused.

## Guarantee

When `status` is `certified`, verify2 has proven the following. Let y' be the
binary64 vector it reports: y itself, or y with y_nu raised (see `correction`).
Let F_i be the exact matrices denoted by the decimal text of the SDPA file.
Then sum_i y'_i F_i - F_0 is positive semidefinite on every block. So
p* <= c^T y'. `certified_objective` is c^T y', computed exactly from the
decimal c and rounded up. `certified_physical_bound` is
scale * c^T y' + offset, computed exactly from the decimal text of `sense`,
rounded up for scale > 0 and down otherwise.

## How each block is proven

- **Diagonal (LP) blocks.** Each entry sum_i y_i f_i - f_0 is evaluated in
  exact rationals from the decimal text of the file. No rounding enters.
- **Dense blocks.**
  1. Assembly: A~ = fl(sum_i y_i f~_i - f_0~) in numpy, in any order. Each
     entry with K terms gets the bound
     gamma_{2K+8} * sum |y_i f~_i| + (K+2) 2^-1074 + 2 * sum |y_i| 2^-1074.
     The parse is charged 2u relative, so a faithful (not just correctly
     rounded) parser is enough. The last term covers decimals below the
     normal range, whose parse error is absolute.
  2. Shift: H~ = fl(A~ - s I), with s just below LAPACK's estimate of
     lambda_min. The diagonal rounding is charged u/(1-u) |H~_ii|.
  3. Witness: L from LAPACK Cholesky of H~. L is not trusted.
  4. Residual D = L L^T - H~, computed exactly up to a tiny remainder. Rows of
     L are cut into four slices whose integer mantissas fit
     n 2^(2w) <= 2^53. Every slice product L_a L_b^T is then exact in binary64
     for any summation order, so BLAS dgemm returns it exactly. The 16 slice
     products and -H~ are summed with error-free TwoSum (Ogita-Rump-Oishi
     Sum2, error <= u|D| + gamma_N^2 sum |terms|). The unsliced remainder R of
     L is bounded by Cauchy-Schwarz: |L L^T - S S^T|_ij <= s_i r_j + r_i s_j + r_i r_j.
  5. Bound: lambda_min(A) >= s - ||E_assembly||_F - ||E_shift||_F
     - ||D^||_F - (Sum2 error) - (remainder), in exact rationals.
- **Correction.** If some block is not proven PSD, verify2 proves
  d_k <= lambda_min(F_nu) on every block the same way, raises y_nu by
  t = max_k(-l_k / d_k) times (1 + 1e-7) (growing 16x per retry), rounds
  y'_nu up, and proves F(y') PSD directly. The direct proof is the
  certificate; the Weyl step only picks t.

## Trusted base

- IEEE binary64 with round to nearest in numpy elementwise operations.
- BLAS dgemm computes each output entry as some ordering of exact products
  and rounded additions (FMA allowed). Exactness of the slice products
  needs nothing more. Strassen-type algorithms would break it; OpenBLAS
  does not use them.
- Python `fractions.Fraction`, `int`, and `float()` / pandas `round_trip`
  parsing within 2u.
- verify2.py itself. LAPACK (Cholesky, eigvalsh) is not trusted.

## Differences from certifier/

| | certifier/ | verify2 |
|---|---|---|
| Language | Rust, faer | Python, numpy/LAPACK/BLAS |
| Residual | own fixed-order loop with an a priori componentwise bound | exact slice products (Ozaki splitting) plus Sum2 |
| LP blocks | binary64 with a bound | exact rationals from the decimal text |
| Margin after correction | 8 slack + 2^-30 max abs F | 1e-7 of t, then a direct proof |
| Dense LDOS mode | yes | no |
| Field-form LDOS (`sparse-ldos`) | yes | yes; see "Sparse mode" for how its proof differs |

verify2's correction margin is smaller, so where both apply a correction
verify2 reports the lower (stronger) bound. Where certifier/ reports
`correction.applied = false`, both must print the same c^T y.

## Tests

- `test_planted.py`: 114 planted duals on the G0 known answers (below the
  optimum by 1e-3 to 1e6, one ulp below, negated, 1e300, 30 random
  perturbations per instance from 1e-15 to 1). None certifies below the
  optimum.
- The two (A) reproductions from the certifier/ review (subnormal decimal
  scaled by a large y; short c vector swallowing an entry line) are handled:
  the first certifies a valid value, the second is refused.

## Results

`results/` holds the comparison runs. `results/headline.jsonl` covers every
headline certificate. docs/correctness-audit.md has the summary table.

## Sparse mode (sparse-ldos)

`sparse_ldos.py` re-proves certificates of certifier/'s `sparse-ldos` mode:
the LDOS emitter in field form, where the variable is z = (u, P, s) (field on
every grid point, polarization on the design pixels, normalization) and the
physics is L z = 0 with L = [M, -ω²Π, 0]. It reads the same `sparse-ldos-v1`
spec and the same y (m = 2N + 1). It was written from the instance
definition (docs/sparse-certificate.md, the spec format and the formulas in
certifier/README.md) without reading certifier/src/.

### Guarantee

When `status` is `certified`: let F(y) be the field-form matrix defined in
exact arithmetic by the binary64 spec values and y. Then F(y) is positive
definite on null(L). Every X that is feasible for the field-form SDP has its
range in null(L), so tr(F_0 X) = c·y − tr(F(y) X) ≤ c·y.
`certified_objective` is c·y = κ y_m computed exactly and rounded up.
`certified_physical_bound` is scale · κ y_m + offset, computed exactly from the
decimal text of `sense` and rounded outward. This mode does not correct y: a y
it cannot prove is refused.

### The instance, exactly

- M is the binary64 matrix of the spec's operation order: per axis
  c⁺_i = p_i q_i, c⁻_i = p_i q_{i-1} (c⁻_0 = 0), complex products as
  (ac − bd, ad + bc); off-diagonals −(c± · inv_h2); diagonal
  ((c⁺_x + c⁻_x) + (c⁺_y + c⁻_y)) · inv_h2 − ω². numpy evaluates each
  elementwise operation once with IEEE rounding, so these are the same binary64
  values. L's entries are these values and −ω², with no error.
- F's entries are rationals in the binary64 inputs. With
  a_j = y_{2j} − y_m w_re, b_j = y_{2j+1} − y_m w_im (0-based),
  γ_j = a_j − i b_j and χ⁻¹ = conj(χ)/|χ|²:
  (P_j, P_j) = a_j Re χ⁻¹ + b_j Im χ⁻¹; (P_j, u at pixel j) = −γ_j/2;
  (s, P_j) = −conj(γ_j E_j)/2; (s, u at the source) = 1/(4ρ_vac);
  (s, s) = y_m κ. `sparse_ldos.py` computes each one in Python `Fraction`
  arithmetic, exactly, then rounds it to a double-double hi + lo
  (hi = float(x), lo = float(x − hi)). The rounding is at most
  u|lo| + 2⁻¹⁰⁷⁴ per entry, u = 2⁻⁵³.

### Positivity on null(L) from an inertia count

Let S = [[F, Lᴴ], [L, 0]], of order n + m_c (n = dim z, m_c = rows of L).

**Lemma.** If S has at least n positive eigenvalues, then F is positive
definite on null(L).

*Proof.* Suppose z₀ ∈ null(L), z₀ ≠ 0, and z₀ᴴ F z₀ ≤ 0. On the subspace
W = {(α z₀, λ)} of dimension m_c + 1, wᴴ S w = |α|² z₀ᴴ F z₀ + 2 Re(λᴴ L α z₀)
= |α|² z₀ᴴ F z₀ ≤ 0. By Courant–Fischer, S then has at most
(n + m_c) − (m_c + 1) = n − 1 positive eigenvalues. ∎

The lemma needs no assumption on rank L or on M.

The proof works with S' = T^H Q S Q T, which has the inertia of S:

- Q is diagonal with powers of two (equilibration). Q S Q is exact when no
  value leaves the normal range; the code checks that dividing every scaled
  value by its factor gives the original back.
- T = [[I, 0], [βE, I]], E selecting u, β a power of two (optional,
  `--beta`). It adds β(EᴴL' + L'ᴴE) to the F block. The new (u, u) entries
  β(L'_ab + conj(L'_ba)) are sums of two binary64 numbers times β, exact as
  double-doubles by TwoSum. The added β L'_{g,P_j} on (u_g, P_j) is summed in
  `Fraction`, rounded to a double-double, and its rounding enters the
  assembly error.
- Pad variables: every 2 × 2 node that has a free position gets a pad
  variable with diagonal 1 and no couplings. That adds one eigenvalue 1 per
  pad, so the count to prove becomes n + (pads).

### The witness and the count

Variables are grouped into nodes of two, eliminated in nested-dissection order
of the grid (recursive bisection of the rectangle by grid lines). An
up-looking block LDLᴴ in double-double arithmetic (`sparse_kernels.factor_dd`)
gives a unit block-lower X and a block-diagonal D of Hermitian 2 × 2 blocks
with H := S̃' − σI ≈ X D Xᴴ, where S̃' is the double-double S'. The
factorization is not trusted. The checks are:

1. **Structure.** Every stored block of X is strictly below the diagonal, rows
   ascend in each column, and every double-double is normalized
   (|lo| ≤ u|hi|) and below 2⁵⁰⁰. D's blocks are Hermitian by construction:
   d₁₁ and d₂₂ are real and d₁₂ is set to conj(d₂₁).
2. **Inertia of D, exactly.** X is unit triangular, so X D Xᴴ has D's
   inertia (Sylvester). For each 2 × 2 block the determinant decides: det < 0
   gives one negative eigenvalue, det > 0 gives two of d₁₁'s sign, and
   det = 0 gives one zero and the sign of the trace. A sign is read from
   binary64 only when |det| exceeds 64u times |d₁₁d₂₂| + |d₂₁|²; otherwise the
   block is evaluated in `Fraction`. The number of negative eigenvalues must
   be at most m_c.
3. **Residual.** R = X D Xᴴ − H in exact arithmetic is bounded entry by entry
   (below), and ‖R‖₂ ≤ max_i Σ_j |R_ij|, since R is Hermitian.
4. **Assembly.** ‖S' − S̃'‖₂ ≤ max row sum of the entry rounding bounds.
5. **Weyl.** S' = X D Xᴴ + σI − R + (S' − S̃'), so
   λ_i(S') ≥ λ_i(X D Xᴴ) + σ − ‖R‖₂ − ‖S' − S̃'‖₂. If D has at most m_c
   negative eigenvalues, X D Xᴴ has at least n + pads nonnegative ones, and
   σ > ‖R‖₂ + ‖S' − S̃'‖₂ (compared in `Fraction`) makes those eigenvalues of
   S' positive. The lemma finishes the proof.

σ is chosen from a shift-invert Lanczos estimate of S''s smallest positive
eigenvalue (scipy `eigsh` on SuperLU, which pivots), times
`--sigma-fraction` (default 1/2). If D then has more than m_c negative
eigenvalues, σ drops by 4, at most twice. The estimate only picks σ.

**Delayed pivots.** Unpivoted elimination in nested-dissection order meets a
few nearly singular pivot blocks: an interior subdomain whose local problem
has an eigenvalue near σ. One such block multiplies the factor's entries by
its inverse, and the residual's terms then reach about 1e19, past what
double-double can bound below σ (the 7λ and 10λ GCD duals failed this way).
So the double-double factorization is a scan as well. Every node whose pivot
block has an eigenvalue below `--delay-tol` (default 1e-5, equilibrated
units) moves to the end of the order, just before s, and the factorization is
repeated, up to `--delay-rounds` times (default 4). The last factorization is
the witness. Binary64 cannot do this scan: at 5λ it placed the smallest pivot
eigenvalue above 1e-6 where double-double finds 3.5e-7. At 5λ, delaying 7
nodes cut the largest factor entry from 1.4e7 to 4.7e5 and the error bound
from 6.5e-9 to 4.1e-12. The ordering is untrusted, so none of this enters the
proof.

### Double-double error model

IEEE binary64, round to nearest, u = 2⁻⁵³. TwoSum(a, b) gives s + e = a + b
exactly with |e| ≤ u|s|. TwoProduct by Veltkamp splitting gives p + e = ab
exactly when no partial product underflows; the absolute error otherwise is
covered by the term below. All operands are normalized (|lo| ≤ u|hi|), and the
outputs are normalized because each ends in a TwoSum.

- `dd_add`: s, e = TwoSum(a_h, b_h); f = e + (a_l + b_l); TwoSum(s, f). The
  exact sum is s + e + a_l + b_l, so the error is at most
  u|e + t| + u|a_l + b_l| with t = fl(a_l + b_l), which is at most
  3.001 u² (|a| + |b|).
- `dd_mul`: p, e = TwoProduct(a_h, b_h); f = e + (a_h b_l + a_l b_h);
  TwoSum(p, f). The exact product also has a_l b_l. The error is at most
  u²|a_h b_h| (dropped term) + γ₂ 2u|a_h b_h| (the cross terms) + u(|e| + |c|),
  which is at most 8.001 u² |a||b|.
- `cdd_mul` (complex): each part is two `dd_mul` and one `dd_add`, so each
  part errs by at most 11.01 u² |x|₁|y|₁, with |z|₁ = |Re z| + |Im z|.
- Underflow: every product may lose at most a few 2⁻¹⁰⁷⁴. The bound adds
  T · 2⁻¹⁰⁶⁰ per entry, with T the number of terms.

### Residual bound

For column j, `residual_rowsums` forms every entry of R[:, j] (i ≥ j) as
−H_ij, plus D_j on the diagonal and X_ij D_j below it, plus X_ik v_k for every
k < j with X_jk stored, where v_k = D_k X_jkᴴ, plus σ on the diagonal. Each
entry is summed in double-double. Every (i, j) that receives a term is
visited, so all other entries of R are exactly 0, whatever pattern the
factorization used. With W the sum over terms of |X|₁|D|₁|X|₁ (plus |H|₁ + σ)
and P the sum of the computed partial sums' |·|₁ before each addition:

- each v_k entry errs by at most 14.02 u² V (`cdd_mul` twice, one `dd_add`);
- each product X_ik v_k errs by at most 11.01 u²|X||ṽ| + |X| · 28.04 u² V;
- each addition errs by at most 3.001 u² (|partial| + |term|).

Per complex entry, |R̃ − R|₁ ≤ 2u² (43 W + 3.01 P) (1 + 2⁻³⁰)(1 + 4u) + T 2⁻¹⁰⁶⁰.
W and P are computed in binary64 from hi parts. The (1 + 4u) covers the
dropped lo parts in three factors. The (1 + 2⁻³⁰) covers their own rounding
for T < 2²⁰ terms, which the code checks. Row sums of |R̃|₁(1 + 4u) plus this
bound are summed per row, and the maximum, times (1 + 2⁻²⁶), bounds ‖R‖₂.

### Trusted base

`sparse_ldos.py`: the spec reader, `operator_m`, `pixel_entries`,
`exact_dd`, the entry assembly and scaling checks, `add_congruence`,
`exact_negatives` and the final comparison. `sparse_kernels.py`: `two_sum`,
`two_prod`, `dd_add`, `dd_mul`, `cdd_mul`, `cdd_add`, `block_mul_acc_tracked`
and `residual_rowsums`. Not trusted: `factor_dd`, `herm_inverse`,
`etree_counts`, the ordering, the Lanczos estimate and SuperLU.

### Scaling

Power-of-two equilibration is free (exact, same inertia) but decides how
large the smallest positive eigenvalue of S' is, and so how large σ can be.
Balancing the whole saddle matrix at once (Ruiz) lets L's entries (about 1e4)
swamp F's (about 1e-4), and the smallest positive eigenvalue falls to about
1e-13. `sparse_ldos.py` balances F's entries on their own, scales each λ row of
L to a maximum of about 1, then moves u down by 2² and λ up by 2⁶. Shift-invert
Lanczos at 0.5λ, 2λ and 4λ shows three isolated small eigenvalues (near-null
modes of M) followed by a gap to about 1e-3. This scaling raises those three to
3e-9, 1.3e-7 and 9.4e-8 respectively (`--u-offset`, `--lam-offset`).

A second node layout, (u_g, P_j) then (λ_g, pad) with the β congruence (the
certifier's elimination order u, P, λ), was tried at 5λ. It had four times
the fill and the same element growth, so it was removed.

### Results

Every case on the final code (runs/20261103T2215Z-c8a.4xlarge-verify2-delayed,
c8a.4xlarge with 16 threads; `results/sparse_gate.jsonl`). Each one has the
same accept and the same binary64 bound as certifier/, with no correction on
either side. Wall times include Lanczos and every delay round.

| Case | Bundle | certifier/ | verify2 sparse | Same | Shift σ | Error bound | Margin | Delayed nodes | Wall |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|
| 0.5λ | ldos-L0p5-imchi2-tight | 1.6465721695572666 | 1.6465721695572666 | yes | 1.52e-09 | 2.4e-23 | 6.32e+13 | 0 | 12 s |
| 1λ | ldos-L1-imchi2-tight | 3.810093995839194 | 3.810093995839194 | yes | 6.01e-09 | 1.1e-19 | 5.24e+10 | 0 | 13 s |
| 2λ | ldos-L2-imchi2-tight | 12.693390763829061 | 12.693390763829061 | yes | 6.45e-08 | 9.5e-14 | 6.76e+05 | 9 | 35 s |
| 4λ | ldos-L4-imchi2-completion | 27.60178390307106 | 27.60178390307106 | yes | 4.72e-08 | 9.9e-13 | 4.77e+04 | 3 | 48 s |
| 5λ | ldos-L5-imchi2-gcd | 35.22764478035901 | 35.22764478035901 | yes | 2.21e-08 | 4.1e-12 | 5.34e+03 | 7 | 93 s |
| 7λ first GCD | ldos-L7-imchi2-gcd-first | 50.85566361276596 | 50.85566361276596 | yes | 8.81e-08 | 2.2e-11 | 3.97e+03 | 15 | 301 s |
| 7λ ε 1e-4 | ldos-L7-imchi2-gcd-eps1e-4 | 46.33206854509644 | 46.33206854509644 | yes | 9.39e-08 | 2.2e-11 | 4.18e+03 | 21 | 346 s |
| 7λ ε 1e-5 | ldos-L7-imchi2-gcd-eps1e-5 | 43.68692110280283 | 43.68692110280283 | yes | 1.65e-08 | 1.2e-10 | 137 | 31 | 186 s |
| 10λ ε 3e-4 | ldos-L10-imchi2-gcd-eps3e-4 | 67.31666035403556 | 67.31666035403556 | yes | 6.00e-08 | 7.4e-09 | 8.12 | 63 | 1211 s |
| 10λ ε 1e-4 | ldos-L10-imchi2-gcd-eps1e-4 | 59.632339585071165 | 59.632339585071165 | yes | 5.42e-08 | 5.0e-10 | 109 | 53 | 826 s |

Planted duals (`test_sparse_planted.py`, `results/sparse_planted.jsonl`), 12 of
12 pass on the final code. These are refused: the six planted duals that
certifier/ could only certify through a correction, the negated dual, and y_m
scaled by 0.5, 0.999, 1 − 1e-6 and 0. In each case the exact count of D's
negative eigenvalues exceeds m_c. The two planted duals certifier/ certified
unchanged (rand-1e-08, ym-minus-1e-09) certify here to the same value.

The largest proof this mode confirms independently is 10λ (160,000 pixels):
59.632339585071165 and 67.31666035403556.

### Limits

- The 10λ ε 3e-4 margin is 8. The 10λ ε 1e-4 margin is 109. The error bound
  is dominated by the residual's double-double rounding on the rows next to
  the remaining small pivots (eigenvalues 1e-5 to 1e-4). A larger
  `--delay-tol` or a triple-double residual would widen it.
- The double-double factorization runs on one thread and is repeated once per
  delay round. Time is about 2 minutes per round at 10λ.
- This mode never corrects y. A dual that certifier/ corrects is refused here.
