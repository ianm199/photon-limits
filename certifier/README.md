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
- Line 4 is the c vector: exactly m numbers on one line. A c split over
  lines is refused, because it cannot be told apart from a short c followed
  by an entry line.
- Each entry line is `matno blkno i j value`, where matno 0 is F_0. Lower
  triangle entries are mirrored to the upper triangle.
- The certifier refuses an entry repeated for the same matno, block and
  position. It refuses an off-diagonal entry in a diagonal block. It refuses
  any value that is not a finite decimal literal. It refuses a nonzero value
  of magnitude below 2^-1022, the smallest normal binary64 number, including
  a nonzero decimal that rounds to zero. Below that range the parse error is
  an absolute 2^-1075 instead of a fraction of the value, and a large y_i
  multiplies it past any relative bound. Exact zeros and every value of
  magnitude 2^-1022 or more parse with |fl(v) - v| <= u |fl(v)|.

## Inputs

```
certify --sdpa X.dat-s --meta X.json --y Y [--out R.json] [--trace-dual Z]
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
- `identity_direction_role` is optional. `"constraint"` declares row nu a
  constraint of the modeled problem, such as the G4 normalization.
  `"trace_bound"` declares it a redundant trace bound tr(F_nu X) <= c_nu = R
  added to the problem, as in G1. Absent, the role is undeclared. The role
  only changes `r_dependence`; see "Trace bound" below.

Extra keys are ignored.

`Z`, the optional trace dual, is a vector of m numbers in the formats of y,
with z_nu = 0. It proves R; see "Trace bound".

## Guarantee

When `status` is `certified`, the certifier has proven the following. Let y'
be the binary64 vector in `correction` (y with y_nu replaced by
`y_nu_corrected`). Let F_i be the exact matrices denoted by the decimal text
of the file. Then F(y') is positive semidefinite in exact real arithmetic.
Therefore p* <= c^T y'. `certified_objective` is c^T y', computed exactly and
rounded up to binary64. `certified_physical_bound` is
`scale * c^T y' + offset`, computed exactly. It is rounded up for an upper
bound and down for a lower bound. The JSON prints each bound as a decimal on
the safe side of that binary64 value (at or above it for an upper bound, at
or below it for a lower bound) that parses back to the same binary64 value.
The decimal text is therefore a valid bound when read exactly, as `sandwich`
reads it.

The proof has two independent parts, and both must pass:

1. **Weyl's inequality.** The certifier proves lambda_min(F_k(y)) >= l_k and
   lambda_min(F_nu,k) >= d_k > 0 on every block k. It then picks t' with
   l_k + t' d_k > 0 for all k. Since F(y') = F(y) + t' F_nu exactly,
   lambda_min(F_k(y')) >= l_k + t' d_k. The certifier checks that inequality
   in exact rational arithmetic.
2. **Direct re-check.** The certifier assembles F(y') at the rounded y' and
   proves lambda_min(F_k(y')) >= 0 on every block with the same machinery.

If F(y) is already proven PSD, then y' = y and nothing is added.

### Trace bound and R dependence

The guarantee above is about the file's SDP. In G1, row nu is not part of the
physics. It is a redundant constraint tr(F_nu X) <= c_nu = R, added so that
the identity direction exists. The certified objective then bounds the
problem without row nu only if R really bounds tr(F_nu X) there. That holds
whenever c_nu y'_nu != 0, even when no correction was applied.

`r_dependence` in the output reports this:

- `c_nu_y_nu` is c_nu y'_nu, rounded up. It is the part of the bound that
  rests on row nu.
- `r_free` is true only when the bound does not rest on R: c_nu y'_nu = 0,
  or the metadata declares row nu a `"constraint"` of the problem.
- `trace_bound.status` is `verified` when a trace dual proved R (below), and
  `not checked` otherwise.

**Proving R with `--trace-dual Z`.** Call a diagonal-block position a slack
of row nu when F_nu is positive there and every other F_i, F_0 included, is
zero there. (In G1 that is LP position 801.) The certifier removes those
positions and, on what remains, proves lambda_min(G_k) >= l_k for
G = sum_{i != nu} z_i F_i - F_nu, and lambda_min(F_nu,k) >= d_k > 0, with
the machinery below. With rho = max_k max(0, -l_k / d_k) < 1:

1. G_k >= l_k I >= (l_k / d_k) F_nu,k when l_k < 0, so
   sum_{i != nu} z_i F_i >= (1 - rho) F_nu on every block.
2. Take any X >= 0 with tr(F_i X) = c_i for all i other than 0 and nu.
   Zeroing X at the slack positions keeps it feasible and changes neither
   tr(F_0 X) nor any tr(F_i X), i != nu. For that X,
   (1 - rho) tr(F_nu X) <= sum_{i != nu} c_i z_i.
3. So tr(F_nu X) <= r_proven = sum_{i != nu} c_i z_i / (1 - rho), in exact
   rationals.
4. If r_proven <= c_nu and y'_nu >= 0, weak duality gives
   tr(F_0 X) <= sum_{i != nu} c_i y'_i + y'_nu tr(F_nu X) <= c^T y'.

So `verified` means: the certified objective bounds the SDP with row nu
deleted, and R is not an assumption. A trace dual that cannot reach
r_proven <= c_nu, or y'_nu < 0, refuses the whole certificate with
`trace bound not proven`. A trace dual for a row declared `"constraint"` is
refused.

A trace dual is the dual of max tr(F_nu X) over the SDP without row nu. For
G1, builder/trace_bound.py's auxiliary SDP gives one: its pixel multipliers
mu_i and lambda_Q at LP weight eps map to z_i = mu_i + eps and
z_{nd+1} = lambda_Q. runs/20261102T185043Z-desktop-certifier-audit-fixes holds them.

### How one block's lambda_min bound is proven

- **Assembly.** The certifier computes A~ = fl(sum coef_i f_i) entry by entry
  in a fixed order. For an entry with K terms, the bound is
  |A~ - A| <= gamma_{K+2} * sum |coef_i f_i| + (K + 2) * 2^-1074. That covers
  decimal parsing (relative, because values below 2^-1022 are refused), the
  products, the summation and underflow in the products. The norm bound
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

- An input cannot be read, or a file is malformed. This includes a c line
  without exactly m numbers and a nonzero matrix value below 2^-1022.
- The hash does not match.
- `identity_direction_role` is neither `"trace_bound"` nor `"constraint"`,
  or a trace dual is passed for a row declared `"constraint"`.
- y has the wrong length or holds non-finite values.
- nu is outside 1..m.
- c_nu < 0. Raising y_nu would then lower c^T y without limit, so the claim or
  the instance is wrong.
- Some block of F_nu has no proven positive lambda_min (d_k <= 0).
- Assembly overflows.
- No Cholesky witness can be found.
- The direct re-check of F(y') fails after four margin increases.
- A trace dual is passed and does not prove r_proven <= c_nu with
  y'_nu >= 0 (`trace bound not proven`), or it has the wrong length or a
  nonzero z_nu.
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
same machine, give byte-identical output. faer runs single-threaded: the crate enables rayon for the dense-ldos mode,
but the file mode sets faer's global parallelism to Par::Seq. A different CPU may select different SIMD
kernels in faer and print a different, equally valid, number.

Key fields:

- `inputs.*_sha256`: hashes of the input files (the trace dual too, when
  passed).
- `certifier.source_sha256`: hash of this crate's sources and lockfile. Pin
  this value.
- `m` and `block_sizes`.
- `raw_objective`: c^T y, rounded up and printed at or above it.
- `lambda_min_estimate` and `lambda_min_lower_bound`: the minimum over blocks
  for F(y).
- `delta`: max(0, -lambda_min_lower_bound).
- `d`: the minimum over blocks of the proven lambda_min(F_nu).
- `c_nu`.
- `correction`: `applied`, `t`, `y_nu_raw`, `y_nu_corrected`,
  `objective_increase` and `attempts`.
- `certified_objective`, `certified_physical_bound` and
  `physical_bound_direction`. Bounds are printed on their safe side (see
  Guarantee).
- `r_dependence`: `row_nu_role`, `c_nu_y_nu`, `r_free`, `trace_bound` and
  `note` (see "Trace bound and R dependence"). `trace_bound`, when verified,
  holds `r_proven`, `c_t_z`, `rho`, `row_nu_slack_positions_removed` and
  per-block bounds.
- `blocks[]`: per-block estimates and proven bounds, before and after
  correction.
- `method`, `rigor` and `status`.

Exit codes are 0 for certified, 2 for refused, and 64 for a usage error.

## dense-ldos mode

```
certify dense-ldos --spec S.json --g G.bin --y Y [--out R.json] [--threads N]
```

This mode certifies the dense LDOS family (G4 and G6a) without an SDPA file.
At 7λ that file would be about 1 TB. The certifier instead reads the problem
spec and the Green's matrix, and it assembles F(y) itself as an (N+1) × (N+1)
complex Hermitian matrix, where N is the number of pixels. It shares no code
with builder/ or the solvers. It implements the formulas below. Their source
is builder/ldos.py and docs/g4-ldos-anchor.md, read as a specification.

### Inputs

`G.bin` is G0 restricted to the design pixels: raw little-endian complex128,
N × N, row-major, entry (r, c) at byte 16(rN + c). Its sha256 must equal the
spec's `g_sha256`. The pixel order is whatever order G, E and g share. The
builder uses k = i·L + j.

`S.json`:

```json
{
  "format": "dense-ldos-v1",
  "n_px": 400,
  "g_sha256": "<hex>",
  "chi": {"re": 5.0, "im": 0.0001},
  "incident_field": {"re": [...N], "im": [...N]},
  "source_coupling": {"re": [...N], "im": [...N]},
  "rho_vac": 0.6602479580359494,
  "normalization": {"w_re": -0.0491801..., "w_im": 0.998789..., "kappa": 260},
  "sense": {"scale": 0.9154555816666179, "offset": 1},
  "identity_direction_index": 801
}
```

- `incident_field` is E_i on the pixels and `source_coupling` is
  g_c = G0[source, c].
- The normalization weights are w_re = sin θ and w_im = cos θ for the
  rotated normalization of build_g4.py. The spec carries the binary64
  weights, so the instance does not depend on a cos/sin implementation.
- Every spec number denotes the binary64 value nearest its decimal text.
  G.bin holds binary64 values. The instance is defined by those values.
  `sense` is read exactly, as in the file mode.
- `identity_direction_index` is optional. If present, it must equal 2N + 1.
- `normalization.w_rows` is optional: `{"re": [...N], "im": [...N]}`. When present, row r
  of F_ν uses (w_rows.re[r], w_rows.im[r]) in place of the uniform (w_re, w_im), so
  a_r = y_{2r+1} − y_m w_re,r and b_r = y_{2r+2} − y_m w_im,r. The uniform pair is still
  required and is then unused. The assembly and its error bounds are otherwise unchanged.
  `research/3d/sym_ipm.py` uses it: for lossless χ no uniform phase makes F_ν positive
  definite on every mirror block.
- `rho_vac` must be positive, and 4 rho_vac must be finite in binary64. The
  assembly forms 4 rho_vac, which is exact only below overflow; an overflow
  would make phi = -0 and drop the (s, c) objective term. Any overflow in the
  assembled entries or their error bounds refuses, as in the file mode.
- Extra keys are ignored.

`Y` is the same dual vector the SDPA files take (text, .npy or .mat), m = 2N + 1.

### The instance

Write w = (P, s) for P in C^N and s the normalization coordinate. Put
K = [[χ⁻¹ I − G, −E], [0, 0]], with K_j its row j and zeros elsewhere, and
Herm(M) = (M + Mᴴ)/2. In the order of the G4 SDPA files:

- F_{2j−1} = Herm(K_j) and F_{2j} = Herm(−i K_j). These are the real and
  imaginary parts of conj(P_j)(P_j/χ − (G P)_j − E_j s). The source is
  ldos.sdp_data and 2504.10469 App. A.
- F_m = −Σ_j (w_im F_{2j} + w_re F_{2j−1}) + κ e_s e_sᵀ is the identity
  direction, with per-row weights when `w_rows` is given. The source is
  build_g4.best_direction.
- F_0 = Herm(K_o)/ρ_vac with K_o[s, c] = −g_c/2, the objective. The source
  is ldos.sdp_data. The physical bound is scale · c·y + offset.
- c = (0, …, 0, κ). The problem is to minimize c·y subject to
  F(y) = Σ y_i F_i − F_0 ⪰ 0.

With a_r = y_{2r+1} − y_m w_re, b_r = y_{2r+2} − y_m w_im, γ_r = a_r − i b_r
and φ = −1/(4ρ_vac), the lower triangle of F(y) is:

| entry | value |
|---|---|
| (r, r), r < N | a_r Re(χ⁻¹ − G_rr) + b_r Im(χ⁻¹ − G_rr) |
| (r, c), r > c | −(γ_r G_rc + conj(γ_c G_cr))/2 |
| (s, c) | −conj(γ_c E_c)/2 − φ g_c |
| (s, s) | y_m κ |

`tests/dense_g4_extract.rs` rebuilds every F_0 … F_801 of the five G4 SDPA
files from this table. The pixel matrices match bit for bit. F_0 matches to
2e-19, and F_ν matches to 1.7e-18 on entries up to 260. The builder rounded
χ⁻¹ − G_jj and summed F_ν in its own order.

### Complex PSD equals PSD of the SDPA embedding, and the multipliers map one to one

The SDPA files use real coordinates x = (Re P, Im P, s) and, for each
Hermitian H_i above, the real symmetric matrix R(H_i). R(H) is the
2(N+1) embedding [[Re H, −Im H], [Im H, Re H]] with the row and column of
Im s removed. The facts below make the two forms equivalent.

1. **The map is linear and injective.** R(H) keeps Re H whole. It also
   keeps Im H, except for its row and column s. Hermitian symmetry restores
   Im H[s, c] = −Im H[c, s] from the kept column, and Im H[s, s] = 0. So
   R(Σ y_i H_i − H_0) = Σ y_i R(H_i) − R(H_0) for one and the same y. The
   multiplier of each file constraint is the multiplier of the matching
   Hermitian form, with the same index and the same scalar.
2. **PSD is preserved both ways.** xᵀ R(H) x = wᴴ H w for every w whose s is
   real. If H ⪰ 0, then R(H) ⪰ 0. Conversely, take any w. Write
   s = |s| e^{iφ} and put w' = e^{−iφ} w. Then w' has a real s, and
   wᴴ H w = w'ᴴ H w' = x'ᵀ R(H) x' ≥ 0. So R(H) ⪰ 0 implies H ⪰ 0.
3. **The smallest eigenvalues are equal.** The full embedding of H has
   every eigenvalue of H twice. R(H) is that embedding minus one row and
   column. By Cauchy interlacing, λ_min(R(H)) lies between the first and
   second eigenvalues of the embedding. Both equal λ_min(H). So δ, d and
   the Weyl correction are the same numbers in either form.

### Guarantee

When `status` is `certified`, let y' be y with y_m replaced by
`y_nu_corrected`. Then F(y'), defined exactly by the binary64 inputs above,
is positive semidefinite in exact arithmetic. So p* ≤ c·y', and
`certified_objective` is c·y' rounded up. The proof has the file mode's two
parts. Weyl gives λ_min(F(y) + t F_ν) ≥ l + t d, exactly. Then F(y') is
re-verified directly. When λ_min(F(y)) is already proven ≥ 0, the
correction is 0 and `certified_objective` equals `raw_objective` = c·y.

Each λ_min bound uses the file mode's argument, adapted to the complex form.

- **Assembly.** Each entry is computed in binary64 in a fixed order. Its
  error bound covers every rounding and underflow, starting from the binary64
  inputs. a_r, b_r, χ⁻¹ and φ are computed quantities with their own bounds.
  The terms are listed in `dense_assemble.rs`. Each bound is gamma_bound(k),
  which is 2ku. The norm bound is the Frobenius norm of the entry bounds,
  padded and doubled as in `SymNormAcc`.
- **Witness.** faer's dense complex LLT of fl(A~ − sI) is factored in place,
  with `Par::rayon`. faer is not trusted.
- **Residual.** D = L Lᴴ − H~ is recomputed in `dense_bound.rs` with H~
  regenerated entry by entry from G, in tiles of 64-term blocks, in
  compensated arithmetic. Each real product is rounded once and added to
  its running sum by TwoSum, whose exact error goes to a separate
  accumulator; blocks merge into the tile's sums by TwoSum as well. The
  leading sums plus the TwoSum errors equal the sum of the rounded products
  exactly. So per complex entry the computed residual errs by at most
  2u(1 + η) B_ij, B = |L||L|ᵀ (the products' own roundings, since
  |x_r y_r| + |x_i y_i| ≤ |x||y|), plus 2u(|a|₁ + |r|₁) for the final
  a = fl(h − S), r = fl(a − E), plus underflow, with
  η = 2u + γ_m m u, m = 4n + 4 (the plain sum of the TwoSum errors). The
  2-norm of a matrix is at most the spectral radius of any entrywise bound,
  so ‖fl(D) − D‖₂ ≤ 2u(1 + η) ρ(B) + ‖(2u(|a|₁ + |r|₁))_ij‖_F + underflow.
  ρ(B) is bounded by Collatz–Wielandt, ρ(B) ≤ max_i (Bw)_i / w_i for any
  positive w (from power iteration, untrusted), with B w = |L|(|L|ᵀ w)
  summed in floating point and raised by 1 + γ_bound(n + 2) per pass.
  `slack_parts.residual_rounding` in the output is this term. At 2λ it is
  5.3e-14, against 5.3e-11 for the earlier a priori bound
  2γ_DEPTH (‖H~‖_F + ‖L‖_F²); the compensated residual costs about 3× the
  time.
- **Bound.** λ_min(A) ≥ s − ‖A~ − A‖ − (shift rounding) − (‖fl D‖_F + rounding).
  It is evaluated in exact rationals and rounded down.

The trusted base adds `par.rs`, `dense_input.rs`, `dense_assemble.rs`,
`dense_bound.rs::{residual, bound_at}` and `dense_certify.rs::run`.

### Shift and estimate

- **n ≤ 2048 (complex).** The estimate is faer's dense eigensolver. The gap
  is scale·2^-40, growing 4× per failure, and the margin is the file mode's.
  This is the path the G4 conformance uses.
- **n > 2048.** One factor at s0 = −scale·2^-20 drives a block Krylov
  estimate on (L Lᴴ)⁻¹: 8 vectors per block, up to 24 blocks, full
  reorthogonalization. The estimate only picks where to start. The
  certifier brackets the Cholesky threshold: it walks down from
  est − max(scale·2^-48, 4 × the estimate's last change), the gap growing 8×
  per failure, until a shift factors; if the first one factors, it walks up
  instead (step max(gap, |s|·2^-10), growing 8×) until one fails. It then
  bisects until the bracket is below 2^-10 of the shifts or scale·2^-56,
  at most 48 steps. The proof is taken at the highest shift that factored,
  so the slack is the bisection tolerance plus the error terms: about
  2e-12 at 2λ, where the Krylov walk alone left 4e-10 to 8e-9.
- **Direct re-check of F(y') for n > 2048.** One witness at half the proven
  Weyl bound. No estimate is needed.

The default margin is the file mode's: τ = boost · (8 · slack + 2^-30 · max|F|).
`--margin tight` uses τ = boost · (4 · slack + 2^-52 · max|F|). The direct
re-check of F(y') still has to pass, so tight is equally sound. At R ≥ 1e7
the 2^-30 term dominates the correction, and G6a needs `--margin tight`.
See docs/g6a-dense-certifier.md.

### Output

The output has the file mode's keys. `inputs` holds `spec_sha256`,
`g_sha256` and `y_sha256`. The mode adds `mode`, `n_px` and `complex_size`.
Each block adds `slack_parts` and `d_slack_parts`: the shift, the gap, the
assembly, shift-rounding and residual terms, and `factorizations`.
`r_dependence` has `row_nu_role` `"constraint"` and `r_free` true: row nu is
the normalization of the instance, so no trace bound enters.

The output is deterministic, and it is the same for every thread count.
faer's LLT gives the same bits for Par::Seq and 2–16 threads
(tests/faer_determinism.rs, n = 2000 and 6000). The certifier's own sums
are reduced in task order. The test checks byte-identical JSON at 1, 3 and
8 threads.

### Memory and time

Memory is G plus one n × n work matrix: 2 × 16 n² bytes. That is 0.5 GB at
4k, 21 GB at 4λ and 197 GB at 7λ. For timings, see
docs/g6a-dense-certifier.md.

### Tests

- `tests/dense_tests.rs`. Synthetic instances whose optimum is known
  exactly (tests/synth/mod.rs). Every value is dyadic, so binary64 is exact,
  and check_exact confirms it in rationals. Coverage:
  - known answers on the eigensolver path and the Krylov path;
  - 60 planted bad duals, each certifying at or above the exact optimum or
    refusing (57 certified, 3 refused);
  - agreement with the file mode on the SDPA embedding of the same exact
    instance (1.2e-9 relative);
  - zero correction for a strictly feasible dual;
  - refusals: wrong length, NaN, hash mismatch, non-finite G, wrong G size,
    indefinite F_ν, bad format;
  - determinism across runs and thread counts, and text against .npy.
- `tests/dense_g4_extract.rs` (ignored). Writes G.bin and the spec from a G4
  SDPA file and checks every F_i.
- `tests/dense_experiments.rs` (ignored). Experiments E1–E4.
- `examples/dense_synth.rs`. Writes synthetic G.bin, spec and y files of
  any size.

## sparse-ldos mode

```
certify sparse-ldos --spec S.json --y Y [--out R.json] [--threads N] [--verbose 1]
```

This mode certifies the LDOS family in the field form of
docs/sparse-certificate.md, with no Green's matrix. The variable is
z = (u, P, s): the scattered field u on every grid point, the polarization P
on the design pixels and the normalization s. The physics is the sparse
linear equality L z = 0 with L = [M, -omega^2 Pi, 0], where M is the PML
Helmholtz operator on the grid and Pi places the pixels on the grid. On
null(L), u = omega^2 M^-1 Pi P, so (G P)_j = u at pixel j and g . P = u at
the source. The pixel and normalization constraints and the objective are
then local:

- (P_j, P_j): a_j Re chi^-1 + b_j Im chi^-1;
- (P_j, u at pixel j): -gamma_j / 2;
- (s, P_j): -conj(gamma_j E_j) / 2;
- (s, u at the source): -phi = 1/(4 rho_vac) for F(y);
- (s, s): y_m kappa,

with a_j, b_j, gamma_j and phi as in dense-ldos. On null(L) this quadratic
form equals the dense-ldos form at G = omega^2 (M^-1)[design, design]. So the
dual vector is the dense-ldos one, m = 2N + 1, and a feasible y bounds the
same relaxation, built on M instead of on a rounded G.

### Inputs

`S.json` is the dense-ldos spec without G, plus the grid:

```json
{
  "format": "sparse-ldos-v1",
  "grid": {
    "nx": 108, "ny": 100, "inv_h2": 1600.0, "omega_sq": 39.47841760435743,
    "inv_s_x_int":  {"re": [...nx], "im": [...nx]},
    "inv_s_x_half": {"re": [...nx], "im": [...nx]},
    "inv_s_y_int":  {"re": [...ny], "im": [...ny]},
    "inv_s_y_half": {"re": [...ny], "im": [...ny]}
  },
  "design": {"x0": 48, "y0": 40, "lx": 20, "ly": 20},
  "source": {"ix": 40, "iy": 50},
  "chi": {"re": 5.0, "im": 0.01},
  "incident_field": {"re": [...N], "im": [...N]},
  "rho_vac": 0.6602479580359494,
  "normalization": {"w_re": 0.0, "w_im": 1.0, "kappa": 1100.0},
  "sense": {"scale": 0.9154555816666179, "offset": 1},
  "identity_direction_index": 801
}
```

- Grid point (ix, iy) has flat index ix * ny + iy. Design pixel
  k = i * ly + j sits at (x0 + i, y0 + j). The source must lie outside the
  design square.
- The `inv_s_*` arrays are 1/s of the stretched-coordinate PML at integer
  points i and half points i + 1/2. The certifier reads them as data.
  `certifier/scripts/make_sparse_spec.py` writes them (order 3, R = 1e-8)
  from a dense spec and its grid description.
- M is defined as the binary64 values the certifier computes from these
  numbers, in this order, per axis with p_i = 1/s(i) and q_i = 1/s(i + 1/2):
  c+_i = p_i q_i, c-_i = p_i q_{i-1} (c-_0 = 0); off-diagonals
  -(c+-_i inv_h2); diagonal ((c+_x + c-_x) + (c+_y + c-_y)) inv_h2 - omega_sq.
  Complex products are (ac - bd, ad + bc). This is the backward difference
  of a forward difference, with f_n = 0 and no q_{-1} term. Every value in
  the instance is binary64, as in dense-ldos.
- The other fields mean what they mean in dense-ldos. `rho_vac` must be
  positive and 4 rho_vac finite.

### Guarantee

When `status` is `certified`, let y' be y with y_m replaced by
`y_nu_corrected`. Then F(y'), the field-form matrix above, is positive
definite on null(L), in exact arithmetic on the binary64 instance. Every X
feasible for the field-form SDP (X >= 0, L X = 0, the pixel and
normalization constraints) is supported on null(L), so
tr(F_0 X) = c . y' - tr(F(y') X) <= c . y'. `certified_objective` is
c . y' = kappa y'_m, computed exactly and rounded up, and the physical bound
is rounded and printed as in the other modes. Row nu is the normalization, a
constraint of the instance, so `r_dependence` reports `"constraint"` and the
bound has no trace bound R in it.

### How positivity on null(L) is proven

The certifier proves it from an inertia count, not from F + nu L^H L, whose
condition number is the square of the problem's and out of reach in
binary64 at these margins.

1. **The saddle-point matrix.** Let K = [[F + beta (E^H L + L^H E), L^H],
   [L, 0]], with E the selection z -> u and beta a power of two. K is
   T^H [[F, L^H], [L, 0]] T with T = [[I, 0], [beta E, I]], so it has that
   matrix's inertia, which is In(Z^H F Z) + (r, r, m_c - r) for Z a basis of
   null(L), r = rank L and m_c = rows of L. So if K has at least n positive
   eigenvalues (n = dim z), Z^H F Z is positive definite. The beta term
   puts 2 beta Re(l M_kk) on the diagonal of u_k, which the unpivoted
   factorization needs.
2. **Scaling.** L is scaled by a power of two l so its rows sum to at most
   1, and K by a power-of-two diagonal congruence S K S (equilibration).
   Both are exact and keep the inertia.
3. **Assembly.** K~ is assembled in binary64 with a bound on every entry's
   error: dense-ldos's error model for the F entries, gamma bounds for the
   sums with the beta and L terms (L itself is exact). ||K~ - K||_2 is
   bounded by `SymNormAcc`.
4. **Witness.** An unpivoted supernodal LDL^H of fl(K~ - sigma I) computed
   in double-double arithmetic (`dd_ldl.rs`), on faer's symbolic structure
   for a node ordering: AMD on the grid graph, with each grid point's u_k,
   then P_j, then lambda_k consecutive, and s last. So lambda_k's zero
   diagonal has received u_k's update before it is a pivot. Every entry of
   X and D is an unevaluated sum hi + lo of two binary64 numbers. Neither
   faer nor `dd_ldl.rs` is trusted.
5. **Inertia.** X D X^H, with X the unit lower factor and D its diagonal,
   has the inertia of D (Sylvester). The certifier counts the d_k = hi + lo
   below zero, from fl(hi + lo), which has the sign of the exact sum. If
   there are at most m_c, then X D X^H has at least n nonnegative
   eigenvalues.
6. **Residual.** R = X D X^H - P H~ P^T, H~ = fl(K~ - sigma I), is
   recomputed entry by entry over the filled pattern: for each term,
   q = d_hi conj(x_hi) exactly by TwoProduct, the leading products of
   x_hi with q exactly by TwoProduct and summed by TwoSum, the error terms
   and the first-order low-part products x_hi (d_lo conj(x_hi) +
   d_hi conj(x_lo)) and x_lo q_hi summed plainly, and the second-order
   rest bounded from the actual magnitudes. The rounding bound per entry is
   2u|R~_ij| plus terms of order u^2 (`sparse_bound.rs::residual_entries_dd`;
   derivation in docs/certifier-sharpening.md). ||R||_2 is bounded by the
   smaller of `SymNormAcc` and a Collatz-Wielandt bound on
   rho(|R~| + error), with weights from power iteration (any positive
   weights are valid).
7. **Weyl.** lambda_i(K) >= lambda_i(X D X^H) + sigma - ||K - sigma I -
   X D X^H||. When the assembly error, the shift rounding and the residual
   bound sum below sigma, K has at least n positive eigenvalues.

**Shift and weight.** The certifier tries the weights beta = 1/16, 1/4, 1/64,
1, 1/256 in turn. For each beta it counts negative pivots at the smallest grid
shift, sigma_min = scale 2^-52. The grid is sigma = scale 2^(-20 - 2j) for
j = 0 to 16. The count at sigma_min goes as follows.

- If the binary64 LDL^H has at most m_c negative pivots, `shift_b64` walks the
  grid from the largest shift down to the first that passes, then bisects 5
  times toward the last shift that failed.
- If the binary64 count exceeds m_c, the certifier repeats the count in
  double-double. A double-double count above m_c ends the search for this y
  with no further beta and no shift tried. The output records it as
  `proof.inertia_excess`. A failed correction attempt then costs two
  factorizations.
- If only the double-double count passes, `shift_dd` picks sigma. It takes the
  largest grid shift if the double-double count passes there. Otherwise it
  bisects 5 times in log scale between sigma_min and that shift.

The negative eigenvalues of K number the same for every beta, so an excess at
sigma_min rules out the other betas too. The one exception is a positive
eigenvalue below sigma_min that another beta would place higher.

The proof then builds the double-double witness at the chosen sigma. If the
witness has more than m_c negative pivots, sigma drops by 16, at most twice.
A shift at or below the assembly error is skipped, because the proof error is
at least that large. The first beta that proves wins. The counts only choose
which shifts to try; the proof uses the double-double witness alone. Only the
final sigma pays for the double-double factorization and the residual.

**Why double-double.** The unpivoted factorization of K - sigma I has
element growth: max_i (|X||D||X^H|)_ii reached 4.8e7 at 7λ and 1.5e8 at
10λ, roughly 1/sigma. A binary64 witness then has a residual of about
u times the growth, 1.6e-8 at 7λ and 3.1e-8 at 10λ, which is the size of
sigma itself. In double-double the residual is of order u^2 times the
growth, and the proof error is the assembly error (2e-13 to 4e-13).
docs/certifier-sharpening.md has the measurements.

**Correction.** If no proof succeeds at y, y_m is raised by
t = 2^-30 max(|y_m|, 1/kappa) 16^i until a proof at y' succeeds, then t is
bisected 6 times in log scale toward the last failure. Every certified y' is
proven directly; the search only picks where to look.

The trusted base adds `sparse_input.rs`, `sparse_bound.rs::{assemble,
equilibrate, residual_bound, spectral_bound, shifted, attempt}` and
`sparse_certify.rs::run`. `dd_ldl.rs` and faer only produce the witness.

### Output

The file mode's keys, with `inputs.spec_sha256` and `inputs.y_sha256`,
`mode`, `n_px`, `grid`, `shift` and `proof_error_bound` (the bound that had
to sit below `shift`), and `proof` (and `corrected_proof` after a
correction): the saddle size, the factor's nonzeros, the assembly error, the
L scaling, and every (beta, sigma) tried with its negative-pivot count and
error bound. The output is deterministic and independent of `--threads`,
which parallelizes the double-double factorization and the residual: every
entry of both has a fixed operation order whatever the thread count, and
faer's binary64 inertia counts run single-threaded.

### Conformance and cost

On the four instances certified by the dense IPM duals
(runs/20261102T200000Z-desktop-sparse-cert), sparse-ldos certifies the
dense-ldos value bit for bit, with no correction, at the first beta:

| Instance | Certified (sparse = dense) | sigma | proof error | saddle size | factor nnz | wall, 8 threads |
|---|---:|---:|---:|---:|---:|---:|
| 0.5λ, Im χ 1e-2 | 1.6465721695572666 | 5.2e-10 | 1.4e-12 | 22,001 | 1.1M | 0.6 s |
| 1λ, Im χ 1e-2 | 3.810093995839194 | 1.5e-9 | 1.1e-11 | 32,321 | 1.8M | 1.0 s |
| 1λ, Im χ 1e-4 | 4.5733051352065193 | 4.6e-10 | 1.4e-11 | 32,321 | 1.8M | 1.0 s |
| 2λ, Im χ 1e-2 | 12.693390764531515 | 1.5e-8 | 1.1e-9 | 60,161 | 3.9M | 2.0 s |

One proof attempt (one factorization and one residual, 8 residual threads,
desktop under load), from `examples/sparse_timing.rs` on timing instances
of the same family (`certifier/scripts/make_synth_sparse_spec.py`):

| L | saddle size | factor nnz | factor | residual | peak RSS |
|---|---:|---:|---:|---:|---:|
| 0.5λ | 22,001 | 1.1M | 0.04 s | 0.23 s | 0.21 GB |
| 1λ | 32,321 | 1.8M | 0.07 s | 0.40 s | 0.31 GB |
| 2λ | 60,161 | 3.9M | 0.14 s | 0.94 s | 0.60 GB |
| 3λ | 97,601 | 6.8M | 0.25 s | 1.65 s | 1.04 GB |
| 4λ | 144,641 | 11.1M | 0.44 s | 3.3 s | 1.70 GB |
| 5λ | 201,281 | 16.4M | 0.76 s | 6.0 s | 2.48 GB |
| 7λ | 343,361 | 30.6M | 1.3 s | 12.0 s | 4.49 GB |
| 10λ (100 λ²) | 628,481 | 62.7M | 2.4 s | 29 s | 8.99 GB |

The fit over 2λ to 5λ (factor nnz ~ n^1.19, factor time ~ n^1.44, residual
~ n^1.53, memory ~ n^1.17) predicted 31M, 1.7 s, 14 s and 4.6 GB at 7λ and
64M, 3.9 s, 34 s and 9.4 GB at 10λ; the measurements above confirm it. A
full proof takes about a dozen factorizations (inertia counts) and one
residual, so about 30 s at 7λ and 1.5 min at 100 λ² on one desktop.

What can still fail at 7λ is the margin, not the cost: the proof error
grows with the dual's size (1.4e-12 at 0.5λ, 1.1e-9 at 2λ, against shifts
of 5e-10 and 1.5e-8), so the dual must stay strictly feasible by more than
the proof error, as for dense-ldos. Only a real 7λ dual will show it.

### Tests

- `tests/sparse_tests.rs`. A 34 × 34 grid with a 4 × 4 design square; the
  test builds the sparse spec and, from the same operator by sparse LU, the
  dense-ldos spec and G.
  - Agreement: on strictly feasible duals both modes certify the same
    objective and physical bound, with no correction.
  - Planted bad duals: y_m scaled by 0.5, 0.1, 1e-3, 0 and -1, 24 random
    perturbations at 1e-15 to 1, and the negated dual. A dual that
    dense-ldos estimates infeasible never certifies unchanged, and every
    sparse certificate's y' is proven by dense-ldos with no correction.
  - Determinism across thread counts, and refusals: format, design outside
    the grid, source inside the design, 4 rho_vac overflow, rho_vac <= 0,
    short PML and field arrays, a wrong identity direction, an operator
    overflow, short and non-finite y.
  - (ignored) The 0.5λ instance's operator reproduces the G4 Green's
    matrix in instances/dense to 1e-13.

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
- **Audit reproductions** (`tests/audit_fixes.rs`). The five certifier
  issues of docs/correctness-audit.md, each with its reproduction: a
  subnormal decimal that certified -1e-24 where p* = 0 is refused; a c short
  by five numbers is refused; every printed bound sits on its safe side; a
  4 rho_vac that overflows is refused in dense-ldos mode. The R report:
  c_nu y_nu and `r_free` on a miniature of the G1 layout whose true trace
  bound is 2, a verified trace dual, a repaired slightly infeasible one,
  60 planted bad trace duals that never prove less than 2, and a c_nu below
  the true trace bound, which is refused.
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
