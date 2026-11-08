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
verify2/env.sh python3 verify2/sparse_ldos.py --spec S.json --y Y --residual dd --threads 1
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

### Legacy double-double error model

The following a priori model is the existing `--residual legacy` path.
Both paths already evaluate residuals in double-double; `--residual dd`
replaces the conservative magnitude estimate with outward bounds on the
actual discarded words. The factorization, ordering, assembly, shift
selection and inertia count are shared, unchanged. The new path is opt-in
until the large bundle gate has been run on a pod.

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

### A posteriori residual (`--residual dd`)

`dd_bounds.py` and `dd_residual.py` check the exact residual of the *same*
binary64-pair witness X,D, without reading or importing certifier/ code.
The new bound is

```
B = max_i UP_sum_j (UP_abs1(Rhat_ij) + E_ij),
||X D X^H - (H - sigma I)||_2 <= B.
```

Here each real double-double denotes its **exact unevaluated** sum h+l;
`UP_abs1` bounds |h_re|+|l_re|+|h_im|+|l_im|. E is an outward-rounded
absolute error radius, in the complex 1-norm. The lower block triangle is
visited, including fill absent from H; off-diagonal blocks also contribute
to the transposed row. Hermitian symmetry and |z| <= |Re z|+|Im z| give the
spectral-norm inequality. All row sums, including the final reduction over
worker chunks, round outward. No term-count-dependent gamma constant is
needed in this path. The final proof remains the exact `Fraction` comparison
`sigma > assembly_bound + B` and the existing exact inertia count.

#### Arithmetic and derivation

Let u=2^-53 and eta=2^-1074. Define `a ⊕↑ b` and `a ⊗↑ b` for nonnegative
binary64 values by doing the operation in round-to-nearest and taking its
successor toward +infinity. A zero sum stays zero; a product with a zero
operand stays zero. A nonzero exact product that rounds to zero instead
gets eta. These are upper bounds even at underflow. Overflow/nonfinite
results cause refusal, never acceptance. Inside scalar loops the successor
uses the ordering of positive IEEE binary64 encodings: increment the
unsigned 64-bit encoding by one. Zero maps to eta and nonfinite sentinels
are preserved. This is tested against `math.nextafter` and avoids a libm
call for every radius operation. The trusted kernels are compiled afresh
per process so a cached specialization cannot hide changes to their helpers.

We use the error-free TwoSum identity `(s,e)=TS(a,b) => s+e=a+b` under
round-to-nearest with gradual underflow, provided its intermediates do not
overflow. See Joldes, Muller and Popescu, *Tight and Rigorous Error Bounds
for Basic Building Blocks of Double-Word Arithmetic*, ACM TOMS 44(2), 2017,
[DOI 10.1145/3121432](https://doi.org/10.1145/3121432), and the authors'
[2017 slides, Theorems 1 and 3](https://jncf2017.lip6.fr/files/slides/popescu.pdf).
Their TwoProduct exactness theorem has an exponent-range condition. We
handle that condition explicitly below. We do **not** apply a normal-range
double-word relative-error theorem to subnormal arithmetic, nor assume
an unproved constant for complex dot products. The local bounds here follow
from exact identities and the actual discarded words:

For addition of a=(ah,al), b=(bh,bl), compute

```
(s,e)   = TS(ah,bh)
(t,te)  = TS(al,bl)
(f,fe)  = TS(e,t)
(h,l)   = TS(s,f)
e_add   = |te| ⊕↑ |fe|.
```

Exactly, `(ah+al)+(bh+bl)-(h+l) = te+fe`, so e_add bounds the local error.
This is the same value algorithm as the legacy `dd_add`, with its two
low-word additions instrumented by TwoSum. It works without a relative
error assumption on a heavily cancelled result.

Write `TP(a,b)=(p,e,r)` for a product with `|ab-p-e| <= r`.
The multiplication algorithm is:

```
(p,e,rp)  = TP(ah,bh)
(c,ce,rc) = TP(ah,bl)
(d,de,rd) = TP(al,bh)
(t,te)   = TS(c,d)
(f,fe)   = TS(e,t)
(h,l)    = TS(p,f)
e_mul    = UP_sum(|ce|, |de|, |te|, |fe|,
                 |al| ⊗↑ |bl|, rp, rc, rd).
```

Expanding `(ah+al)(bh+bl)` proves the bound: subtracting h+l leaves
ce+de+te+fe+al*bl and the three TP errors. The low*low term is charged,
including when its computed product would vanish. This also keeps the
legacy multiplication's value algorithm. The normal-range size is O(u²)
times the operands' magnitudes, but the implemented radius is the much
smaller measured absolute sum above, rather than a worst-case coefficient
times all high-word products.

A complex multiply consists of four bounded real multiplies and two
bounded real adds. Its local radius is the outward sum of those six
radii; a complex add sums two real-add radii. For `acc += A B`, A is an
exact witness entry while B may already have radius eB. The update is

```
e_acc_new = e_acc ⊕↑ e_mul_complex ⊕↑ (UP_abs1(A) ⊗↑ eB) ⊕↑ e_add_complex.
```

Each block product has two such scalar terms. First evaluate
V=D_k X_jk^H with a radius for every entry, then accumulate X_ik V using
those radii. Induction over products and additions proves E_ij bounds the
entire residual's error. In particular a loss in the **inner** product is
multiplied by the outer |X_ik|; a fixed unamplified underflow allowance at
the final entry would be unsound.

#### TwoProduct, underflow and overflow

When Python supplies `math.fma`, the scalar path uses it. The compiled path
explicitly lowers the same three-argument operation to LLVM's `llvm.fma.f64`
intrinsic, since some supported Numba versions do not type `math.fma`.
There are no fast-math flags or implicit contractions. With `p=RN(ab)` and
`e=FMA(a,b,-p)`, the difference ab-p is exactly representable unless it
underflows; its rounding error is at most eta/2. We conservatively return
r=eta on every call. A nonfinite p invalidates the bound.

Without `math.fma`, Dekker splitting uses splitter 2^27+1. The fast path
requires |a|,|b| <= 2^500 and |RN(ab)| >= 2^-900. Splitter multiplication
then cannot overflow; the least possible bit in a nonzero partial product
is above 2^-1006, so all the partial products are normal and TwoProduct is
exact (r=0). Subtractions used to obtain the split parts are exact even
for subnormal inputs. Outside that guarded range, `frexp` scales each
operand exactly to a mantissa in [1/2,1). Dekker's product of those
mantissas is exact as two words. Each word is then rescaled using `ldexp`.
Only underflow can round these power-of-two rescalings, losing at most
eta/2 per word, so r=eta suffices. The rescaling exponent and result are
checked for overflow. Invalid results use a nonfinite sentinel inside the
parallel kernel; its wrapper refuses them before taking a maximum or
making a proof comparison.

#### Floating-point environment

Before sparse assembly, at residual entry and exit, and in **every**
parallel residual chunk, executable probes require round-to-nearest-even,
subnormal outputs (no FTZ), and subnormal inputs (no DAZ). Probe values are
runtime array inputs so the compiler cannot fold the arithmetic. The entry
check runs both the Python/NumPy and JIT paths and checks the binary64
format. Callers must not change the FP mode during the check. This is a
refusal gate; the checker does not silently change the caller's environment.

#### Regression commands and the 10λ pod run

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  verify2/env.sh python3 -m unittest discover -s verify2 -p test_dd_residual.py -v
verify2/env.sh python3 verify2/test_bundles.py --sparse-small \
  --out verify2/results/dd-bundles.jsonl
```

The unit tests compare against exact `Fraction` arithmetic: TwoSum,
FMA and guarded Dekker products, DD addition/multiplication, complex
block residuals with different H and X patterns, cancellation, large
factor entries, subnormal products, and inner underflow amplified by 2^500.
They check nonfinite refusal, all worker-chunk probes, and (with an x86-64
C compiler) actual MXCSR rounding, FTZ and DAZ mutations. A separate child
process exercises the full Dekker residual with a fresh JIT cache.

Local validation on 2026-11-08: **15/15 unit tests** pass, including actual
MXCSR mutations (none skipped); see [results/dd-tests.txt](results/dd-tests.txt).
**10/10 bundle checks** pass: all five existing manifest verify2 checks,
plus the five small sparse direct duals. Status, objective, physical bound
and correction agree exactly with the manifests. All ran with one thread;
the slowest took 55.75 seconds. Full proof diagnostics and timings are in
[results/dd-bundles.jsonl](results/dd-bundles.jsonl).
The sandbox's pinned Nix launcher could not fetch/write its cache, so this
gate used installed Python 3.13.5 / NumPy 2.5.1 / SciPy 1.18.1 / Numba 0.68.0
for sparse checks and Python 3.14.8 / NumPy 2.5.3 / pandas 3.0.6 for the
unchanged SDPA checks. The FMA and no-FMA implementations were both tested.

`test_bundles.py` discovers **every** existing manifest `tool=verify2`
check, verifies the hashes of the inputs it reads, and compares exactly
the same status, bound, objective and correction fields as `verify.sh`.
It writes no bundle files and runs no Rust program. `--sparse-small` adds
five sparse bundles through 2.5λ, with one thread and a 180-second limit
per check. `--all-sparse` adds every available sparse direct dual; three
dense-LDOS-only bundles have no verify2 implementation. The new 10λ
manifest has no verify2 check yet; the runner selects its `certify_direct`
inputs, **y_corr**, and compares the independent result with 56.40340288924479.

On a pod with this checkout and the bundle blobs available (optionally set
`BUNDLE_BLOBS`), run:

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=16 \
  verify2/env.sh python3 verify2/test_bundles.py \
  --bundle ldos-L10-imchi2-gcd-eps1e-7 --threads 16 --timeout 3600 \
  --out verify2/results/dd-L10.jsonl
```

Provision **64 GiB host RAM and 16 CPU threads**; no GPU is used. This is a
conservative memory allocation, not a measured peak. The 394,241-node
instance keeps its existing factor and symbolic storage, plus about
1.3 GiB of residual scratch at 16 chunks (about 216 bytes/node/chunk).
Allow **25–40 minutes**, estimated from the previous 996-second run and
the more expensive outward arithmetic; the serial factorization remains
the main fixed cost. The local test gate deliberately does not run 10λ.

**Prediction, not a certificate:** the documented old shift is 1.89e-9
and its error bound 5.8e-9. The exact-rational planted growth case improves
the bound by about 78×, and the final local 2λ check by about 36× relative
to its recorded legacy bound (the 0.5λ and 1λ ratios are 66× and 72×).
These translate to `sigma / total_error ≈ 12–25`.
The point prediction is **20**, with an expected range of **10–50**,
subject to the actual witness and computed residual. The pod's final exact
inequality is the acceptance decision.
