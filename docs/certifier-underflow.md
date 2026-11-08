# Certifier: underflow, floating-point mode and permutation checks

2026-11-05, branch `certifier-underflow`. This branch closes the gaps in the certifier's error
model that the independent review (`docs/independent-audit-review.html`, section 04) and the
2026-11-03 review (`docs/certifier-sharpening.md`, findings 1, 3 and 4) found. Source sha256
moves from 68afc945… to d3b2ebd4…. No reported number changes.

## Changes

- **Propagated underflow is charged.** When q = d_k conj(x_jk), or a product inside b, leaves
  the normal range, its error of a few 2⁻¹⁰⁷⁴ is later multiplied by x_ik (up to 1e280).
  `QDd::new` now adds 16 · 2⁻¹⁰⁷⁴ to `rest`, which `add_term_dd` scales by |x_i|₁. The worst case
  per term is about 6.5 · 2⁻¹⁰⁷⁴ (`src/sparse_bound.rs`).
- **The floating-point mode is checked.** `exact::check_fp_env` refuses unless rounding is to
  nearest-even and subnormals are kept (no FTZ or DAZ). It runs at CLI start, at the start of
  `certify_sparse`, `certify_dense` and `certify_with`, and in every `par_map` worker. A refusal
  is a refusal, never a certificate.
- **Witness permutations are validated.** `bound::validate_perm` refuses a repeated or
  out-of-range index before either residual routine uses `inv_perm`.
- **The L block stays exact.** `sparse_bound::assemble` treated ℓ M as exact because ℓ is a
  power of two. That holds only while ℓ m stays in the normal range. It now refuses a spec where
  scaling leaves that range. The review found this gap; it predates this branch and needs an
  adversarial spec to reach.
- **Allowances are auditable.** Each `sparse-ldos` shift entry now records `assembly_error`,
  `shift_rounding`, `residual` and `margin` (σ / total error, rounded to nearest; `proven` is the
  exact test). total_err = (assembly_error + shift_rounding + residual)(1 + 4u).

## Tests

- `dd_residual_underflow_inside_a_factor_stays_within_its_bound`: the finding-1 witness with
  pivots near 1e-300, factor entries near 1e280, and low parts that push b and dl conj(xl)
  toward underflow. All 192 cases are checked in exact rational arithmetic. With the charge
  removed the test fails (excess 9.1e-44); with it, every entry is inside its bound.
- `dd_residual_refuses_a_repeated_permutation_index`: a repeated, an out-of-range and a short
  permutation are refused.
- `floating_point_environment_is_the_one_the_bounds_assume`.
- `coefficients_are_within_their_bounds_in_exact_arithmetic` (unit test in
  `src/dense_assemble.rs`). It checks a, b, χ⁻¹, φ and y_ν κ against exact rationals, on binary64
  data such as 0.01, 1100.3 and 0.66 and with multipliers from 1e-310 to 1e250.

`cargo test --release`: 13 test binaries pass. `cargo clippy --all-targets` is clean.

## Independent review

An Opus reviewer that did not write the change tried to break it. It found nothing that could
accept a false certificate.

- It searched 3.4M TwoProducts in the underflow range against exact arithmetic. The worst error
  was 1.58 · 2⁻¹⁰⁷⁴ per part. A further 327k `QDd` cases never exceeded `rest`.
- It probed `check_fp_env` under every MXCSR rounding mode and FTZ/DAZ setting on x86-64; each
  one fails.
- Its findings were applied: wrong numbers in a comment, stale derivation text, weak test inputs,
  the missing library-entry checks, the L-block range, and the incomplete JSON breakdown.

Still open:

- An exact-rational test of the whole sparse saddle assembly: the β L terms, the L block, the
  per-column summation, `equilibrate` and `congruence`. Only `Coefs` is covered.
- `spectral_bound`'s a w_j can underflow by 2⁻¹⁰⁷⁵ before a division by w_i ≥ 1e-6. That is at
  most about 5e5 · 2⁻¹⁰⁷⁴ per row, absorbed whenever the total error exceeds about 1e-300.
- The new underflow test detects a missing charge but does not pin its size: a charge of
  1 · 2⁻¹⁰⁷⁴ also passes, because ER is charged four times.

## Reruns

All 21 bundles (`bundles/*/verify.sh` with `CERTIFY` set to this branch) pass with unchanged
status, bound, objective and correction. The 7λ completion certificate
(`runs/20261104T2132Z-H100-completion-L281m-full`) reproduces 43.62300273604818 with the same
σ 6.4e-9 and proof error 6.7e-13; its margin is 9,548.

## Merged (2026-11-08)

Merged into master as 1a7fb5d9 with Ian's go-ahead. The certifier built from merged master (binary
sha256 b8a0eae4…) re-verifies all 22 bundles with unchanged status, bound, objective and correction
(`runs/20261108T032451Z-x3d-bundle-gate/bundle-gate.txt`), including ldos-L10-imchi2-gcd-eps1e-7 (56.403403).
