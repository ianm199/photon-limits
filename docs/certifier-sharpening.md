# Sharpening the sparse-ldos proof

2026-11-03. The sparse-ldos proof now uses a double-double witness. At 10λ
(160,000 pixels, saddle size 628,481) the proof error fell from 3.085e-8 to
6.6e-13, and the 10λ GCD duals certify.

| Case | Shift σ | Proof error before | Proof error after | Margin before | Margin after | Certified physical bound |
|---|---:|---:|---:|---:|---:|---|
| 7λ, GCD ε 1e-4 | 2.452e-8 | 1.564e-8 | 3.05e-13 | 1.57 | 80,419 | 46.332068545096441, unchanged |
| 7λ, GCD ε 1e-5 | 3.975e-9 | (corrected) | 4.52e-13 | 1.41 after a correction | 8,786 | **43.68692110280283**, no correction (was 4,913,211.9 through a correction) |
| 10λ, GCD ε 3e-4, iteration 11 | 1.891e-8 | 3.085e-8 | 6.62e-13 | 0.61 | 28,577 | **67.316660354035563** |
| 10λ, GCD ε 1e-4, iteration 26 | 1.396e-8 | not run (30 min of corrections at iteration 12) | 6.93e-13 | none | 20,136 | **59.632339585071165** |

Each 10λ proof takes 58 s and 10 GB on the desktop with 16 threads. All
four certify at the first congruence weight, β = 1/16, with no correction.
Runs: runs/20261103T1209Z-desktop-certifier-sharpening.

## Where the proof error came from

The proof shows that the saddle matrix K has at least n positive
eigenvalues. It factors fl(K~ − σI) = X D X^H + R, counts the negative
pivots of D, and needs the assembly error, the shift rounding and ‖R‖ to sum
below σ. `examples/sparse_breakdown.rs` splits that sum on the GCD duals
behind the old 1.57 and 0.61 margins, at β = 1/16 and the certifier's shift:

| Term | 7λ (n = 343,361) | 10λ (n = 628,481) | Growth 7λ → 10λ |
|---|---:|---:|---:|
| Shift σ | 2.452e-8 | 1.891e-8 | 0.77× |
| Assembly error ‖K~ − K‖ | 2.42e-13 | 3.50e-13 | 1.4× |
| Shift rounding | 1.7e-16 | 2.5e-16 | 1.5× |
| Rounding of the residual's own evaluation, ρ(E) | 4.2e-14 | 2.1e-13 | 5× |
| Factorization backward error, ρ(\|R~\|) | **1.564e-8** | **3.085e-8** | 2.0× |
| λ_max(R~), Lanczos (a lower bound) | 7.1e-9 | 2.6e-8 | 3.7× |
| Element growth, max_i (\|X\|\|D\|\|X^H\|)_ii | 4.8e7 | 1.5e8 | 3.1× |
| Rows with growth above 1e5 | 3,362 | 8,270 | 2.5× |

The factorization's own backward error is 99.9% of the proof error at both
sizes. The residual check adds almost nothing: it already ran in
double-double. Assembly, shift and scaling are five orders of magnitude
smaller. ρ(|R~|) is about 3u times the growth, so the binary64 witness is as
good as a binary64 witness of a matrix with this growth can be.

**Why the growth.** faer's LDL^H is unpivoted, in nested-dissection order.
The rows of largest growth are u and λ rows at separators inside the design
region (3,317 of the 3,362 rows at 7λ). There, a large u pivot (−2.6e4 from
a diagonal of 0.19) sits next to a small λ pivot (−1.1e-4). The eliminated
subdomain behind each separator has its own saddle matrix, and F restricted
to that subdomain's local null space can be nearly singular. The −σ on the λ
block is then the only thing bounding the inverse, so the growth is of order
1/σ. The binary64 margin is σ / (c u / σ) = σ² / (c u), and it shrinks as
the size grows and the shift a GCD dual offers stays near 2e-8. Two
observations support this mechanism:

- Halving σ at 7λ raised the growth from 4.8e7 to 1.8e8 and ρ(|R~|) from
  1.56e-8 to 2.63e-8.
- Scaling the λ rows by 2^-k shifts the λ block by σ 4^k. The growth falls
  with k, but the inertia count caps that shift near 6e-8. k = 2 gave
  σ = 3.7e-9 and margin 0.51, k = 5 gave margin 0.018, and k = −1 and −3
  raised the growth to 4.4e8 and 3.6e9. Equilibration (k = 0) is the best
  power-of-two scaling.

## What was tried

- **Sign-aware Weyl bound.** The proof needs only σI − R ≻ 0, so λ_max(R)
  could replace ρ(|R|). Lanczos puts λ_max(R~) at no less than 7.1e-9 at 7λ
  (2.2× below ρ) and 2.6e-8 at 10λ (1.17×), short of the 1.7× that 10λ
  needed. Not built.
- **Witness-driven rescaling.** Scaling the 3,362 rows of growth above 1e5
  down by powers of two halved σ at 7λ (1.23e-8). The growth reappeared at
  1.8e7 and the margin fell to 0.74. Dropped.
- **faer's double-double scalar (cx128).** faer 0.24's sparse LDL^H panics
  in its generic matmul kernel for non-native types. Replaced by a
  factorization of our own.
- **A double-double witness.** Adopted; below.

## The change: a double-double witness

The witness is the same unpivoted supernodal LDL^H on faer's symbolic
structure, but every value is an unevaluated sum hi + lo of two binary64
numbers (`certifier/src/dd_ldl.rs`). Its backward error is of order 2^-104
times the growth, so ρ(|R~|) fell from 1.6e-8 to 1e-22 at 7λ. faer's
binary64 factorization still counts inertia for the shift search, which
takes about a dozen factorizations. Only the final shift pays for the
double-double factorization and its residual. If the double-double pivots
count more than m_c negatives at that shift, σ drops by 16, at most twice.
Neither factorization is trusted.

`dd_ldl.rs` is left-looking over supernodes, scheduled by height in the
assembly tree. Levels with many supernodes run them in parallel. The few
large fronts near the root use threads inside: column ranges for the
descendant updates, row ranges for the panel updates of the dense LDL^H.
Each entry's arithmetic is the same whatever the thread count, so the
witness is bit-identical across thread counts
(`dd_residual_sees_a_shifted_matrix`). Complex products accumulate as in
Ogita, Rump and Oishi's Dot2: leading parts by TwoSum, error terms plainly.
The 10λ factorization is 1.47e10 complex multiply-adds and takes 8.3 s on
16 threads; binary64 faer takes 1.4 s on one.

### The residual bound and its derivation

The trusted part is `sparse_bound.rs::residual_entries_dd`. It returns every
entry R~_ij (i ≥ j, permuted ordering) of R = X D X^H − P H P^T with a bound
err_ij. Then ‖R‖₂ is bounded by `SymNormAcc` and Collatz–Wielandt exactly as
before.

**Inputs and assumptions.** H = fl(K~ − σI) is a binary64 Hermitian matrix,
given by its lower triangle. The witness is a permutation, a unit lower
X = X_h + X_l whose strictly lower entries are pairs of binary64 complex
numbers on one pattern, and D = diag(d_h + d_l). Nothing is assumed about
how the pairs were computed: |x_l| may exceed |x_h|. Every value must be
finite and below 1e280 in modulus, or the residual is refused.

**Floating-point model.** IEEE 754 binary64, round to nearest, gradual
underflow, u = 2^-53. A product or quotient obeys fl(a∘b) = (a∘b)(1 + δ),
|δ| ≤ u, plus an absolute error at most 2^-1075 if it underflows. A sum
obeys |fl(a + b) − (a + b)| ≤ u|fl(a + b)|, and it is exact when the result
is subnormal. TwoSum is error-free. TwoProduct (Dekker splitting, or FMA
when the build has it) is error-free unless the error term underflows, and
the 1e280 cap prevents overflow in the split. A sum of terms y_1, ..., y_L
evaluated by any tree in which each term passes through at most k additions
is off by at most γ_k Σ|y_i|, with γ_k = k u / (1 − k u). The code uses
gamma_bound(k) = 2 k u, which exceeds γ_k while k u ≤ 0.01 and is refused
beyond.

**Completeness.** For column j, the loop visits k = j and every k with x_jk
on the pattern. For each such k it visits every row i ≥ j of column k, plus
every stored entry of H. Any (i, j) it does not reach has no product
x_ik d_k conj(x_jk) with both factors on the pattern and no H entry, so R_ij
is exactly 0.

**One term.** Write x_i = x_ih + x_il for the entry in row i, and likewise
x_j and d. Then

    x_i d conj(x_j) = x_ih q_a + x_ih b + x_il q_ah + x_ih δ + x_il (q_al + b + δ),

where:

- q_a = d_h conj(x_jh) = q_ah + q_al, exact by TwoProduct per real part.
- b = fl(d_h conj(x_jl) + d_l conj(x_jh)), per real part two products and one
  sum, so it is off from the exact value by at most γ_2 (|d_h| |x_jl|₁ +
  |d_l| |x_jh|₁).
- δ is the rest, d_l conj(x_jl) plus that rounding. |δ|₁ ≤ rest, where
  rest = 4u (|d_h| |x_jl|₁ + |d_l| |x_jh|₁) + |d_l| |x_jl|₁, and 4u ≥ γ_2.

The code computes x_ih q_ah exactly (leading parts p by TwoProduct, summed by
TwoSum into s; error terms e go to low). It computes x_ih q_al, x_ih b and
x_il q_ah in binary64, each real product rounded once, into low. It omits the
last two terms of the identity above and bounds them by

    ER_term = |x_ih|₁ rest + |x_il|₁ (|q_al|₁ + |b|₁ + rest).

Moduli are 1-norms, |z|₁ = |Re z| + |Im z|, and |z w|₁ ≤ |z|₁ |w|₁.

**One entry, per real part.** The exact R_ij is s + Σ (exact items) +
(omitted terms). The computed value is v = fl(s + fl_sum(low)). The error
has four pieces:

1. The omitted terms: at most ER = Σ ER_term.
2. Each rounded product's own rounding. For the binary64 path's items this
   is at most u times their size (in the (2N + 8) u M below). For the new
   items it is at most u PM, where PM = Σ (|x_ih|₁ |b|₁ + |x_il|₁ |q_ah|₁)
   bounds the sum of the moduli of the eight real products.
3. The plain sum of low. Per term, low takes four chain additions: two TwoSum
   errors, one compound expression from the binary64 path, and one from the
   new items. Each compound expression adds at most three additions inside
   it. So each item passes through at most 4N + 7 additions, with N terms.
   The items total at most (2N + 8) u M + (1 + u) PM, where
   M = Σ |x_ih|₁ |q_a|₁ + |h_ij|₁. The (2N + 8) u M is the existing bound on
   the TwoSum and TwoProduct errors and the x_ih q_al products: each is at
   most u times a partial sum or product, and M bounds those. The pieces
   are unchanged because s still sums only the leading products. The plain
   sum's error is at most γ_{4N+7} of that total.
4. The final fl(s + low): at most u |v| / (1 − u).

Underflow adds at most 2^-1075 per product, at most 16 products per term
over both parts. Summed over both parts, the error is at most
2u|v|₁ + γ_{4N+7}((2N + 8) u M + (1 + u) PM) + u PM + ER + 16 (N + 1) 2^-1074.
The code charges

    err = 2u|v|₁ + 2 (gamma_bound(6N + 16) ((2N + 8) u M + 2 PM) + 2u PM + 2 ER + 32 (N + 1) 2^-1074).

This dominates term by term. The factor 2 absorbs the relative rounding,
a few u, made in computing M, PM, ER and rest themselves.

**Inertia.** d_k = d_kh + d_kl is counted negative when fl(d_kh + d_kl) < 0,
or when it is NaN, which `factor_dd` refuses anyway. Round to nearest is
monotone. With gradual underflow, fl(a + b) = 0 only when a + b = 0, so the
sign of fl(d_kh + d_kl) is the sign of the exact pivot. Sylvester's law then
gives X D X^H at most that many negative eigenvalues. The rest of the proof,
congruence and Weyl, is unchanged (certifier/README.md, "How positivity on
null(L) is proven").

**What is still binary64.** The proof is unchanged outside the witness:

- Assembly of K~ and its entry error bounds.
- The equilibration and the shift, with fl(K~ − σI) as the exact matrix the
  witness must factor.
- The norm bounds `SymNormAcc` and `spectral_bound`.
- The final sum of the assembly error, the shift rounding and the residual,
  rounded up by (1 + 4u).

faer's binary64 LDL^H only chooses σ: its pivot count is never used as
evidence. The double-double arithmetic in `dd_ldl.rs` needs no error
analysis, because the residual check measures how well its output factors H.

**What checks the derivation.** `tests/sparse_dd_residual.rs` recomputes
every entry in exact rational arithmetic. It runs 48 random witnesses with
normalized, adversarial (|x_l| up to |x_h| / 2) and zero low parts, and H
either near X D X^H or random. It asserts |R_exact − R~|₁ ≤ err for every
entry, and exact zeros wherever an entry is left out. Two mutations fail it:
scaling err by 1e-3, and dropping ER.

## Soundness gates

| Gate | Result |
|---|---|
| `cargo test --release` in certifier/ | All pass: audit_fixes 6, certify_tests 13, cli_tests 4, dense_tests 7, sparse_dd_residual 2 (new), sparse_tests 6 (2 new). The ignored data tests `real_l0p5_operator_matches_dense_g` and `l2_imchi4_slack_near_the_rounding_term` pass with `--ignored`. |
| Planted bad duals refused or corrected | sparse_tests' 30 planted duals pass unchanged. The 8 planted 0.5λ duals of runs/20261102T200000Z-desktop-sparse-cert/planted give the same status, correction and certified value as before for all 8. eigvalsh puts every corrected y' at λ_min ≥ 4.2e-13. |
| New adversarial tests | `threshold_duals_just_inside_and_outside` bisects the feasibility threshold in y_m with dense-ldos eigvalsh, then certifies y_m = t*(1 ± 10^-k), k = 2..13. Every outside dual is corrected, down to λ_min = −8e-16. Every inside dual with λ_min ≥ 8e-16 certifies unchanged, with proof error 5.0e-15 against shifts down to 8.6e-15. The near-singular duals at t* and one step below are corrected. `dd_residual_sees_a_shifted_matrix` checks the witness against H shifted by δ = 1e-13 to 1e-6: the residual bound is 1.65 δ each time. It also checks that the witness is bit-identical on 1 and 4 threads. |
| Re-certification, same value to the last digit | 13 earlier certificates re-certified with the new certifier; all 13 give the same certified physical bound text. 0.5λ 1.6465721695572666 (margin 375 → 10,562); 1λ Im χ 1e-2 3.810093995839194 (137 → 22,413); 1λ Im χ 1e-4 4.5733051352065193 (32 → 6,658); 2λ 12.693390764531515 (13.5 → 157,265); 2λ GCD 14.247506200976661 (600 → 1.7e6); 2.5λ sparse IPM 16.918908743836906 (43 → 224,838); 4λ completion 27.60178390307106 (3.2 → 44,954); 4λ GCD 28.86813568769637 (1.05 → 63,413); 7λ GCD 50.85566361276596 (1.53 → 80,666); 7λ fast GCD 46.332068545096441 (1.57 → 80,419). The 0.5λ planted duals are listed above. |
| Re-certification, not run | GCD certificates whose spec.json was deleted after conversion on a pod (3λ, 4λ fast GCD, 5λ, 6.5λ): the rebuilt spec differs in the 15th digit of `scale` (sparse LU on another CPU), so the inputs are not the recorded ones. |
| `./check.sh` | 10 of 10 checks pass in 65 s, including the stored 1λ dual in sparse-ldos (3.810093995839194). |
| verify2 | verify2 reads SDPA files only. On the SDPA form of the 1λ instance (instances/g5b-ldos-L1-imchi2) with the same IPM dual it certifies 3.8100939958391926 with no correction. The new sparse-ldos mode gives 3.810093995839194. The 0.5λ SDPA file (g4) is a different instance. |

## Cost

On the desktop, 16 threads, one proof each (a dozen binary64 inertia
counts, one double-double factorization, one residual):

| Case | Wall | Peak RSS |
|---|---:|---:|
| 0.5λ / 1λ / 2λ | 0.7 / 1.1 / 2.3 s | under 1 GB |
| 4λ | 7.6 s | |
| 7λ | 23 s | 5.2 GB |
| 10λ | 58 s | 10 GB |

The double-double residual costs 2–3× the binary64 one. The double-double
factorization costs 6× faer's binary64 factorization in CPU time, and it
runs in parallel.

## What dominates now

At 10λ the proof error is 6.6e-13. Its terms are the assembly error
(3.5e-13) and the residual's evaluation bound (3.1e-13). The latter is the
γ_{6N+16} (2N + 8) u M term, which is quadratic in the term count N with
u² in front. The factorization's own backward error is 3e-22. The next
levers, if 3D needs them:

- Sum low with TwoSum as well, which makes the evaluation bound linear in N.
- Assemble F(y) with compensated products.

Both are worth about 2×. Neither matters until σ approaches 1e-11.

## Progress

- 2026-11-03 12:30Z: 7λ and 10λ breakdowns measured. The factorization's
  backward error is 99.9% of the proof error. It is u times element growth
  of 4.8e7 (7λ) and 1.5e8 (10λ). Sign-aware Weyl gains only 2.2× and 1.17×.
  Rescaling λ rows or high-growth rows makes it worse.
- 2026-11-03 13:40Z: double-double witness prototype. 0.5λ margin 10,562,
  2λ 157,265, 7λ 80,419, 10λ 28,577, from one dd attempt each.
- 2026-11-03 14:10Z: integrated into `certify sparse-ldos`. 10λ ε 3e-4 iteration 11
  certified 67.316660354035563, no correction, 58 s. 10λ ε 1e-4 iteration
  26 certified 59.632339585071165. 7λ ε 1e-5 certified 43.68692110280283,
  no correction.
- 2026-11-03 14:45Z: gates pass: cargo test, planted duals, new threshold
  and witness tests, 13 re-certifications with identical values, check.sh
  10 of 10, verify2 agrees on the 1λ SDPA form.

## Independent review (2026-11-03)

A second agent reviewed commits 500b11c, e4ce655 and 62bffd2 and tried to
break the witness. It did not write the change.

**Verdict: sound with caveats.** No certified bound can be wrong through
the double-double witness. One per-entry bound in the derivation is
incomplete under underflow. The gap is at most about 1e-31 in ‖R‖ at 10λ,
and every proven shift is above 1e-13, so it cannot flip a certificate. The
two 10λ certificates reproduce bit for bit with the committed source.

### Findings

| # | Severity | Finding | Evidence |
|---|---|---|---|
| 1 | Low | The entry bound charges underflow as 2^-1074 per product. That misses an underflow inside a factor that is then multiplied again. When q = d_k conj(x_jk) underflows, TwoProduct is inexact by a few 2^-1074. The error is then multiplied by x_ik, which can be up to 1e280. The same happens to b = fl(d_h conj(x_l) + d_l conj(x_h)) and to the d_l x_l product inside `rest`. | `dd_residual_underflow_gap_stays_far_below_any_shift`: x_20 = 9e279, d_0 = 7e-301, x_10 = 3e-10. The entry (2, 1) exceeds its bound by 6.9e-44. |
| 2 | Low | The log line after the double-double retry prints the bisection shift `lo`, not the shift that was proven. The JSON `shifts` entry is correct. | `sparse_certify.rs`, `prove`, the `log` call after the `DD_RETRIES` loop. |
| 3 | Info | `residual_entries_dd` does not check that `inv_perm` is a permutation of length n. A repeated index folds two rows of H into one entry, and the residual would then prove a false inequality. Today only `factor_dd` builds a `WitnessDd`, from `perms()`, which validates it. | Code reading. |
| 4 | Info | The proof assumes gradual underflow: TwoSum exactness, and the sign of fl(d_h + d_l). No dependency sets FTZ or DAZ (grep of faer, faer-traits, gemm, nano-gemm, private-gemm-x86, pulp and rayon for mxcsr and flush-to-zero). Nothing checks it at run time. | Code reading; grep of `~/.cargo/registry`. |

**Why finding 1 cannot flip a certificate.** Every value is capped below
1e280 in modulus. So one term's missing error is at most about
10 × 1e280 × 2^-1074 ≈ 5e-43. An entry has at most n terms, and a row
has at most n entries. The missing part of ‖R‖₂ is then below n² × 5e-43,
which is 2e-31 at n = 628,481. A proof needs σ above the assembly error.
`assemble` gives every F entry at least gamma_bound(6) times its
magnitude. At 10λ that error is 3.5e-13, and σ is 1.4e-8 to 1.9e-8.

**Fix options for finding 1** (not applied; the certifier logic is
unchanged by this review):

- Refuse nonzero witness values below about 2^-470 in modulus. Every
  two-factor product is then normal and TwoProduct is exact, and only the
  last product of each term can underflow. That product's error is the
  2^-1075 the derivation already charges.
- Or charge c · 2^-1074 · (1 + |x_ih|₁ + |x_il|₁) per term in `under`.

Findings 3 and 4 need one cheap check each. Validate `inv_perm` inside
`residual_entries_dd`. Assert at startup that `f64::MIN_POSITIVE / 2.0` is
nonzero.

### What was checked

- **The term identity.** Expanding x_i d conj(x_j) gives the same five
  pieces. The omitted pieces x_ih δ + x_il (q_al + b + δ) match `er`, and
  `rest` covers γ_2 for b. |zw|₁ ≤ |z|₁|w|₁ holds.
- **The rounding terms.** PM equals the sum of the moduli of the eight
  once-rounded products. The TwoSum, TwoProduct and x_ih q_al items need
  about (2N + 3) u M, and the code charges (2N + 8) u M. Each low item
  passes through at most 4N + 4 additions. The derivation says 4N + 7, and
  the code charges gamma_bound(6N + 16). gamma_bound(k) = 2ku is at least
  γ_k while ku ≤ 0.01. The final fl(s + low) is covered by 2u|v|₁.
- **Conjugation and indices.** `Q::new` gives d conj(x), and `QDd::b` gives
  d_h conj(x_l) + d_l conj(x_h). The real and imaginary parts in `add_term`
  and `add_term_dd` are right. `hp` maps upper entries to the lower
  triangle with a conjugate. Column k is walked from x_jk itself, so it
  covers every row i ≥ j. The pattern must be strictly lower, sorted and
  in range, and all three are enforced. The diagonal term adds d_h exactly
  and d_l to low.
- **Overflow.** A product that overflows becomes Inf or NaN, and that
  reaches the entry's value or its error bound. The entry is then refused.
  A split above 2^996 gives NaN and is refused the same way. A q that
  large always comes with an overflowing diagonal entry, so the tests reach
  only the product overflows.
- **Inertia.** X is unit lower, so Sylvester's law applies. A zero pivot
  counts as nonnegative, and σ still makes the bound strict. The saddle
  argument (Haynsworth, In(K) = In(ZᴴFZ) + (r, r, m_c − r)) and the β
  congruence T = [[I, 0], [βE, I]] are right. `negatives()` matches the
  exact rational sign on subnormal, signed-zero and NaN pairs.
- **What runs in binary64.** Equilibration uses exact powers of two and
  refuses results outside the normal range. The shift rounding is
  2u max|h_jj| + 2^-1074. `SymNormAcc` charges 2 min(Frobenius, max row
  sum). Collatz–Wielandt rounds up, and the final sum is multiplied by
  (1 + 4u). The F(y) entry errors in `assemble` predate this change and
  were not re-derived.
- **The fallback and the trust boundary.** The binary64 factorization only
  chooses σ. Its `Attempt` is never `proven`. The double-double retry only
  lowers σ, and a proof at any σ is valid. The witness reaches only the
  pivot count and the residual of that same witness.
- **Thread determinism.** Each entry's summation order is fixed. Entries are
  emitted in column order for every partition. The 16-thread re-runs below
  match the earlier 16-thread runs bit for bit, from different builds.

### Re-certification with the committed source

The certifier was built from `git archive` of HEAD (62bffd2), with source
sha256 5ef66954…. The earlier runs report 34b399d8…. Each run used
16 threads at nice 15, one at a time. Inputs are
runs/20261103T1209Z-desktop-certifier-sharpening/L10 and
L10-eps1e-4-it26.

| Case | Certified physical bound | Correction | σ | Proof error | Wall | Peak RSS |
|---|---|---|---:|---:|---:|---:|
| 10λ GCD ε 3e-4, iteration 11 | 67.316660354035563 | none | 1.890912425011864e-8 | 6.61682205256278e-13 | 58.8 s | 10.4 GB |
| 10λ GCD ε 1e-4, iteration 26 | 59.632339585071165 | none | 1.3962744544696915e-8 | 6.934152980593424e-13 | 61.8 s | 10.5 GB |

σ, the residual, the assembly error and the pivot count (234,240, equal to
the limit) match the earlier certificates exactly.

### New tests

All pass. `cargo test --release` in certifier/ passes in full.

- `sparse_dd_residual.rs`:
  - `dd_residual_low_parts_larger_than_high_parts`: low parts 3× and 1000×
    the high parts, and zero high parts with nonzero low parts.
  - `dd_residual_extreme_but_normal_scales`: factor entries near 1e130 with
    pivots near 1e-150.
  - `dd_residual_refuses_out_of_range_witnesses`: NaN, ±Inf and the 1e280
    cap in each array, plus wrong lengths and malformed rows.
  - `dd_residual_refuses_overflow_inside_the_products`.
  - `dd_residual_bound_sees_a_witness_for_a_different_matrix`: an exact
    integer factorization with one entry of H changed by 2^-45 to 2^-10.
    The bound must be between ε and 4ε.
  - `dd_negatives_match_the_exact_sign_of_each_pivot`.
  - `dd_residual_underflow_gap_stays_far_below_any_shift`: pins finding 1
    below 1e-40.
- `sparse_tests.rs`, `badly_scaled_and_extreme_duals_are_refused_or_sound`:
  14 duals. They include y scaled by 2^±20 and 2^±60, single entries of
  ±1e200 and ±1e3, a subnormal entry, and y times 5e-324; ±Inf entries are
  refused. Results: 9 certified (6 corrected), 5 refused. Every certified y'
  passes dense-ldos with no correction and the same objective.

Not reviewed: the conversion of the 10λ GCD iterates to y.npy
(convert.json), the F(y) entry error model in `assemble`, and faer's
symbolic analysis. Only its supernode layout is checked, by `factor_dd`.
