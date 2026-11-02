# verify2: a second certifier, written independently of certifier/

verify2 re-proves SDPA y-problem bounds in Python. It was written from the
certificate math alone, before anyone on the audit read certifier/ source, and
it uses a different proof of the smallest eigenvalue. A number that both
certifiers accept rests on two independent arguments.

## Use

```
verify2/env.sh python3 verify2/verify2.py --sdpa X.dat-s --meta X.json --y Y [--out R.json]
verify2/env.sh python3 verify2/recheck.py CERT.json ...   # re-verify certifier/ results by their input hashes
verify2/env.sh python3 verify2/test_planted.py            # planted bad duals on the G0 known answers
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
| Dense LDOS mode | yes | no (file mode only) |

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
