# certify: independent fp64 certifier for SDP bounds

`certify` turns an approximate dual vector from any SDP solver into a proven
bound, or refuses. It shares no code with `builder/` or the solvers, and it
trusts neither.

## Problem form

The instance is an SDPA sparse file (`.dat-s`). It encodes

    minimize c^T y   subject to   F(y) = sum_{i=1..m} y_i F_i - F_0  PSD.

Any y with F(y) PSD gives c^T y >= p*, the optimum. The decimal text in the
file is the instance. The certifier reads each matrix value as its nearest
binary64 number and charges that rounding to its error bound. It keeps c as
exact rationals.

The file format follows SDPA:

- Leading lines starting with `"` or `*` are comments.
- Line 1 is m, line 2 is the block count, and line 3 is the block sizes. Text
  after the first token on lines 1 and 2 is ignored. A negative size marks a
  diagonal (LP) block.
- The c vector may span lines.
- Each entry line is `matno blkno i j value`, where matno 0 is F_0. Lower
  triangle entries are mirrored to the upper triangle.
- The certifier refuses an entry repeated for the same matno, block and
  position. It refuses an off-diagonal entry in a diagonal block. It refuses
  any value that is not a finite decimal literal.

## Inputs

```
certify --sdpa X.dat-s --meta X.json --y Y [--out R.json]
```

`Y` holds the dual vector y, in the convention above: `F(y) = sum y_i F_i - F_0`.
The certifier accepts three formats:

- `.npy`: a little-endian float64 or float32 vector.
- `.mat`: MATLAB v5 (not v7.3/HDF5), with a real variable named `dual`.
- Anything else: a text file of m decimal numbers, separated by whitespace or
  commas.

`X.json` must contain:

```json
{
  "identity_direction_index": 1,
  "sense": {"scale": 1, "offset": 0},
  "sdpa_sha256": "<sha256 hex of X.dat-s>"
}
```

- `identity_direction_index` is nu, 1-based. The claim is that F_nu is
  positive definite on every block. The certifier checks the claim and
  refuses if it fails.
- `sense` maps the SDP value to the physical bound:
  `physical = scale * c^T y' + offset`. Scale and offset may be JSON numbers
  or decimal strings, and the certifier reads them exactly. A positive scale
  gives an upper bound on the figure of merit. A negative scale gives a lower
  bound, because c^T y' bounds p* from above.
- `sdpa_sha256` must match the file. This stops a metadata file from being
  paired with the wrong instance.

Extra keys are ignored.

## Guarantee

When `status` is `certified`, the certifier has proven the following. Let y'
be the binary64 vector in `correction` (y with y_nu replaced by
`y_nu_corrected`). Let F_i be the exact matrices denoted by the decimal text
of the file. Then F(y') is positive semidefinite in exact real arithmetic.
Therefore p* <= c^T y'. `certified_objective` is c^T y', computed exactly and
rounded up to binary64. `certified_physical_bound` is
`scale * c^T y' + offset`, computed exactly. It is rounded up for an upper
bound and down for a lower bound.

The proof has two independent parts, and both must pass:

1. **Weyl's inequality.** The certifier proves lambda_min(F_k(y)) >= l_k and
   lambda_min(F_nu,k) >= d_k > 0 on every block k. It then picks t' with
   l_k + t' d_k > 0 for all k. Since F(y') = F(y) + t' F_nu exactly,
   lambda_min(F_k(y')) >= l_k + t' d_k. The certifier checks that inequality
   in exact rational arithmetic.
2. **Direct re-check.** The certifier assembles F(y') at the rounded y' and
   proves lambda_min(F_k(y')) >= 0 on every block with the same machinery.

If F(y) is already proven PSD, then y' = y and nothing is added.

### How one block's lambda_min bound is proven

- **Assembly.** The certifier computes A~ = fl(sum coef_i f_i) entry by entry
  in a fixed order. For an entry with K terms, the bound is
  |A~ - A| <= gamma_{K+2} * sum |coef_i f_i| + (K + 2) * 2^-1074. That covers
  decimal parsing, the products, the summation and underflow. The norm bound
  ||A~ - A||_2 <= min(Frobenius norm, max row sum) is taken on that
  entrywise bound.
- **Diagonal blocks.** The bound is min_i (a~_ii - err_i), computed exactly.
- **Matrix blocks.** The certifier picks a shift s just below an estimate of
  lambda_min. It forms H~ = fl(A~ - s I) and gets a Cholesky factor L of a
  permuted copy, P H~ P^T, from faer. Blocks with n <= 1000 use faer's dense
  LLT, with faer's dense eigensolver as the estimate. Larger blocks use AMD
  ordering and faer's supernodal sparse LLT, with bisection on the shift. The
  certifier then recomputes the residual D = L L^T - P H~ P^T itself, in a
  fixed summation order, with a componentwise rounding bound. Because L L^T
  is PSD for any real L, lambda_min(H~) >= -||D||_2. The bound is

      lambda_min(A) >= s - ||A~ - A||_2 - (shift rounding) - ||D||_2,

  evaluated in exact rationals and rounded down.

faer is only a witness generator. A wrong, regularized or mis-permuted factor
gives a large residual, so the bound gets weaker but never wrong. The test
`wrong_witness_never_overstates` checks this. The certifier uses faer's
eigensolver only for the estimate and its shift, never in the proof. This is
why it skips the `n * eps * ||F||_F` perturbation argument. LAPACK-style
eigensolvers have no published guaranteed backward-error constant, and the
residual check needs none.

Every error bound computed in floating point carries a factor of at least 2
over the analytical bound. The factor covers rounding while evaluating the
bound itself. It is valid for fewer than about 10^9 terms in any one sum.

### Trusted base and assumptions

- Binary64 arithmetic is IEEE 754 with round-to-nearest. Rust guarantees this
  for `+ - * / sqrt` on `f64`, with no fast-math and no FMA contraction.
- Rust's `str::parse::<f64>` rounds correctly.
- `num-bigint` and `num-rational` do exact arithmetic correctly.
- The code in `src/` is correct, in particular `assemble.rs`,
  `bound.rs::residual_bound`, `bound.rs::bound_from_witness`, `exact.rs` and
  `certify.rs::run`. faer is not trusted.
- The hardware computes correctly.

When none of the methods can produce a proof, the certifier refuses. It never
prints an unproven number in `certified_objective`. All methods are rigorous
under the assumptions above. None is labelled "numerical, not rigorous".

### Refusals

The status is `refused: <reason>`, and the exit code is 2, when any of these
hold:

- An input cannot be read, or a file is malformed.
- The hash does not match.
- y has the wrong length or holds non-finite values.
- nu is outside 1..m.
- c_nu < 0. Raising y_nu would then lower c^T y without limit, so the claim or
  the instance is wrong.
- Some block of F_nu has no proven positive lambda_min (d_k <= 0).
- Assembly overflows.
- No Cholesky witness can be found.
- The direct re-check of F(y') fails after four margin increases.
- An internal panic occurs.

## Margins and their cost

The corrected point must clear tau_k on each block, where
tau_k = 8 * slack_k + 2^-30 * max|F_k(y)|. Here slack_k is the gap between the
estimate and the proven bound. The margin makes the direct re-check pass on
the first attempt. It costs about 1e-9 relative on the objective. On the
known-answer tests, certified minus optimum is between 2e-10 and 2.3e-9
relative. Each failed re-check multiplies the margin by 16, at most 4 times.

## Output

The output is JSON with sorted keys, two-space indent and floats in shortest
round-trip form. Repeated runs on the same inputs, with the same binary on the
same machine, give byte-identical output. faer runs single-threaded, since
the crate is built without rayon. A different CPU may select different SIMD
kernels in faer and print a different, equally valid, number.

Key fields:

- `inputs.*_sha256`: hashes of the three input files.
- `certifier.source_sha256`: hash of this crate's sources and lockfile. Pin
  this value.
- `m` and `block_sizes`.
- `raw_objective`: c^T y, rounded up.
- `lambda_min_estimate` and `lambda_min_lower_bound`: the minimum over blocks
  for F(y).
- `delta`: max(0, -lambda_min_lower_bound).
- `d`: the minimum over blocks of the proven lambda_min(F_nu).
- `c_nu`.
- `correction`: `applied`, `t`, `y_nu_raw`, `y_nu_corrected`,
  `objective_increase` and `attempts`.
- `certified_objective`, `certified_physical_bound` and
  `physical_bound_direction`.
- `blocks[]`: per-block estimates and proven bounds, before and after
  correction.
- `method`, `rigor` and `status`.

Exit codes are 0 for certified, 2 for refused, and 64 for a usage error.

## sandwich

```
certify sandwich --result R.json --fom VALUE [--tolerance T]
```

This compares a design's figure of merit with a certified result, exactly in
rationals. It exits 3 and prints `SANDWICH FAILED: VIOLATION ...` to stderr in
three cases:

- The direction is upper and the figure of merit is above the bound.
- The direction is lower and the figure of merit is below the bound.
- The result is not `certified`.

The tolerance defaults to 0. Pass a tolerance only to absorb a documented
simulation error in the figure of merit.

## Build, run, test

The toolchain is pinned by `flake.lock`: nixpkgs `d357a2b54f0b6dc4aeb4e993190a52cf151b6f24`
(2026-11-01), rustc and cargo 1.99.0. Crate versions are pinned by
`Cargo.lock`, including faer 0.24.4.

```
nix develop ./certifier -c cargo build --release --manifest-path certifier/Cargo.toml
certifier/bin/certify --sdpa X.dat-s --meta X.json --y Y > R.json
nix develop ./certifier -c cargo test --release --manifest-path certifier/Cargo.toml
```

`bin/certify` builds the binary on first use, then runs it.

The tests build every instance from scratch, with exactly known optima:

- **Known answers.** Hadamard-conjugated matrices have exact dyadic
  eigenvalues. The cases are a max-eigenvalue SDP (8x8), a block-diagonal
  8 + 4 + LP(3) instance with two variables (one case with a dense block
  binding, one with the LP block binding), and an LP whose optimum 3/10 is
  not a binary64 number. A 2000x2000 scrambled sum of 2x2 blocks covers the
  sparse path.
- **Planted bad duals.** There are 166 cases. Each instance gets duals below
  the optimum by 1e-3, 1e-9, 1e-14, 10 and 1e6, plus one ulp below, the
  negated vector, 1e300, and 30 random perturbations (6 for the sparse case)
  at scales from 1e-15 to 1. Every case must certify at or above the exact
  optimum, or refuse.
- **Refusals.** NaN, inf and -inf in text, .npy and .mat. Wrong length and
  empty y. nu pointing at a direction that is zero on some blocks. An
  indefinite F_nu. nu equal to 0 or m+1. c_nu < 0. A hash mismatch, a missing
  hash and missing sense. Duplicate entries, an LP off-diagonal entry, block
  and matrix numbers out of range, a NaN value, and a short c.
- **Formats.** text, .npy and .mat give identical certificates.
- **Determinism.** The CLI runs twice on dense, LP and sparse instances, and
  on a refusal, and must print byte-identical output.
- **Sandwich.** A figure of merit above the bound fails with exit code 3. A
  refused result fails too.
- **Scale.** A 141 x 142 grid Laplacian gives a sparse block of n = 20,022
  (about 60k nonzeros). With y_nu 1e-6 below the optimum, the run takes about
  1.0 s, including the correction and the direct re-check. With y_nu 1e-6
  above, it takes about 0.6 s. Both are wall time on a Ryzen 9 9950X, single
  thread.
