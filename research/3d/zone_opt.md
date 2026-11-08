# Zone optimizer with the E34 principal-symbol constraint

`zone_opt.py` minimizes the stored finite zone dual, subject to every finite
`Q_m > 0` **and** the continuum principal-symbol condition
`Q_infinity(x,xi) > c I` for every direction and band/radial zone. The latter is
now mandatory. It uses the unchanged `zone_certify.build_instance(...,
stream=True)` and saves ordinary full-layout multipliers for `zone_certify`.

**E34 is necessary, not sufficient, for a continuum certificate.** Neither a
finite certificate nor these principal-symbol LMIs control the remaining
compact term, interfaces, Schur complement or residual. The earlier Newton
results 14.936625/15.177499/15.245759 and the earlier smooth/polar results only
certify their finite models. The negative-symbol finding in
[the derivation](../../docs/derivation-2026-11-08-enclosures.md) supersedes their
use as full-ball witnesses.

The new lmax-8 sharp and cap solutions pass E34 (including exact rational LMI
verification) and finite certification. The existing continuum driver still
exits 2 on both because its **separate E36 shared-radial-tau disk test** finds
disjoint disks. This is not a negative E34 witness: local site auxiliaries need
not fit that stronger comparison-weight construction. That obstruction remains
for the continuum proof and is not included in this exact E34 optimization.

The exact formulation below supports `iso`, `pol`, and `diag`, which are local
diagonal tensors. `sym` is refused explicitly: its noncommuting off-diagonal
tensors are outside this equivalence. A sampled-direction cut collection or a
merely sufficient general-matrix condition is not silently substituted.

## Exact all-direction condition and its small LMIs

At one band/zone, write the three diagonal entries as `a_j=lambda1_j`,
`v_j=lambda2_j`, `L=diag(a-i v)`, and

```text
alpha = Re(chi)/|chi|^2, gamma = Im(chi)/|chi|^2, beta = 3 gamma,
d_j = beta - alpha a_j + gamma v_j,
Q_infinity(n) = diag(d) - Herm(L n n^T),  n real, |n|=1.       (E34)
```

The normalization is beta=3 gamma, as in the continuum driver. For a desired
floor c, introduce **two real scalars tau,b at each band/zone**, shared by its
three components. Enforce the three complex Hermitian LMIs

```text
M_j = [ d_j-c                         (tau+a_j+i(b-v_j))/2 ] > 0,
      [ (tau+a_j-i(b-v_j))/2          tau                 ]
```

with tau>0. This is equivalent to E34>cI for every direction, not a finite
collection of cuts and not the stronger requirement of a single radial tau.
The auxiliary variables here are local to each band/zone; they do not establish
the continuum comparison's global/radial-tau conditions (E36).

A derivation of necessity as well as sufficiency is useful. Complex directions
have the same possible symbol eigenvalues as real directions: diagonal unitary
phases commute with L and diag(d), and turn n into |n|. For a unit polarization
z, put `y_j=|z_j|^2`. Maximizing the adverse rank-one projection over n gives

```text
mu = min_{y>=0, sum y=1} [ d.y - (a.y + sqrt((a*a+v*v).y - (v.y)^2))/2 ].
```

The square root is evaluated stably as
`sqrt(sum(y*a*a) + sum(y*(v-v.y)^2))`. The objective in y is convex. For each y,
the displayed value also equals

```text
sup_{tau>0,b} sum_j y_j [ d_j - ((tau+a_j)^2+(b-v_j)^2)/(4 tau) ].
```

The expression is affine in y and concave in (tau,b). Convex-concave minimax
with the compact simplex therefore gives

```text
mu = sup_{tau>0,b} min_j [ d_j - ((tau+a_j)^2+(b-v_j)^2)/(4 tau) ].
```

Its strict superlevel set mu>c is exactly the three LMIs by Schur complement.
The purely imaginary scalar-L limit can have its supremum at tau=0; whenever
mu>c, a sufficiently small **positive** tau still supplies the strict lift.
No direction discretization enters this result.

`SymbolConstraint.minimum` enumerates the simplex vertices, minimizes on all
three edges by 55 vectorized derivative bisections, and evaluates the interior
stationary point when present. The primal value and the common-(tau,b) dual
value bracket the minimum in exact arithmetic. The trace records both and the
largest sitewise bracket width to expose numerical accuracy. This diagnostic
runs on the host, independently of the NumPy/CuPy LMI barrier calculations.

## Smooth bands and polar tying

The builder's partition has phi_b(theta)>=0 and sum phi_b(theta)=1, including
when several ramps overlap. At a fixed direction, the local symbol is affine
in lambda, including its constant beta I, so

```text
Q_infinity(theta,n) = sum_b phi_b(theta) Q_infinity(b,n).
```

Thus enforcing **every band value** suffices at **every ramp point** with the
same margin c. No ramp sampling or extra ramp constraints are required. One
can also interpolate tau and b, since each lifted M_j is affine. If all bands
have plateaus, this is also necessary for the actual angular field. For very
broad overlapping ramps that erase a plateau, enforcing its unused pure-band
vertex can be conservative. Both requested production layouts have plateaus.

`--band-smooth EPS` is the transition half-width in radians and is passed
unchanged to the builder. Certification must use the same EPS and band edges.

`--pole-iso` uses a binary expansion `lam=T p`: theta/theta and phi/phi share one
parameter in both lambda halves, in the two end bands, at every radial zone.
Initial projection averages each pair; derivatives use **sums** `T^T g` and
`T^T H T`. Newton solves, predictor tangents and centrality tests all use the
reduced coordinates. There is no projection after solving a Newton system.
The symbol auxiliaries are appended as independent coordinates.

Four diag bands and 16 zones have 384 full multipliers, 320 with polar tying,
and 128 symbol auxiliaries. Newton systems therefore have size **512 sharp
untied / 448 tied**. The requested ten-band tied model has 960 full
multipliers, 896 reduced multipliers and 320 auxiliaries: **1216** unknowns.
Full-layout `lam*.npy` files never contain auxiliary coordinates.

## Strict feasibility, initialization and warm starts

The shell start is isotropic. Its symbol minimum at a site is exactly
`d-max(a,0)`. The lmax-8 check's **unshifted** shell point has minimum
0.002585788835944687, safely above the default c. Initialization still checks
both the symbol and all finite blocks rather than assuming shell feasibility.

`--symbol-margin c` defaults to **1e-6**, an absolute symbol eigenvalue floor.
For chi=10+0.01i this is about 0.33% of beta=3 gamma, far above binary64
roundoff and far below the old SQP point's minimum 0.002197. It is a modest
numerical reserve, not an estimate of the needed compact-term reserve. The
continuum analysis may require a larger c. Nonpositive/nonfinite c is refused;
there is no production switch to disable E34.

`--warm-from LAM.npy` validates the ordinary full vector, averages polar pairs
when requested, and constructs local symbol auxiliaries. A failing principal
symbol is repaired along `zone_certify.anchor_dir(inst)`, which adds
**exactly s I to E34** for an absolute shift s. In the lift, tau is unchanged
and b increases by s/gamma. The initial repair uses the computed deficit plus
an interior reserve max(1e-8,0.1c); all finite Q blocks must then pass Cholesky.
Further anchor shifts are tried if needed. The anchor preserves polar ties.

Warm starts default to zero initial shift if feasible. Shell/zero starts and
the older `--lam` option retain the default absolute `--start-backoff 1e-3`.
An explicit `--start-backoff` overrides this minimum. Trace records distinguish
projection, raw symbol margin, anchor restoration, and finite-block failures.
`--symbol-check --lam FILE` instead checks that file **unchanged**, without
projection, restoration, instance construction or CuPy, and exits 2 on refusal.

Before continuation, the two symbol auxiliaries at each site are centered
with independent 2x2 Newton solves at fixed lambda. They are excluded from the
temporary affine forcing: they have no objective term, so a forcing on them
would persist in normalized centrality as t decreases. This keeps the original
initialization mechanism valid for the lifted problem.

Warm ladders retain band edges, weights and **rzones=16** while changing nrad.
The file has no model metadata: finite real shape is checked, but the caller
must supply matching geometry, susceptibility and layout. `rzones=cell` at 32
cells cannot load a 16-zone vector without an explicit embedding. Keep the
selected EPS, cap layout, polar flag, source order and c fixed through a ladder.
The default source order is explicitly resolved as `max(lmax+32,64)`, exactly
as in the certifier.

## Barrier, derivatives and cost

With active finite blocks A, the objective followed by the optimizer is

```text
F_t = D - t sum_{m in A} logdet Q_m - t sum_{sites,j} logdet M_j.
nu  = sum_{m in A} dim(Q_m) + 6 * number_of_sites.
```

Every trial checks **all** finite blocks and **all** symbol LMIs before
acceptance. Adaptive finite barriers start with the excited block and
permanently add obstructing blocks. Symbol barriers are always present.
Unexcited finite blocks carry positive barrier weight when included. Failed
symbol trials backtrack; they never masquerade as an omitted finite block.
`--barrier-blocks all` includes all finite barriers from the start.

For the symbol barrier, let
`delta_j=tau*(d_j-c)-((tau+a_j)^2+(b-v_j)^2)/4`. Evaluate its exact quadratic
gradient and constant Hessian and accumulate

```text
g_bar = -sum_j grad(delta_j)/delta_j,
H_bar = sum_j [grad(delta_j) grad(delta_j)^T/delta_j^2 - Hess(delta_j)/delta_j].
```

Both tau>0 and every delta_j>0 are required. These are exact log-determinant
derivatives of affine 2x2 Hermitian LMIs, including the lambda/auxiliary cross
terms. Local blocks have size `2*nweights+2`, at most eight here. Cost is
O(sites * (2*nweights+2)^2); unique block indices scatter them without GPU
atomics. The dense multiplier solve grows to the sizes above, but the large
finite-block factorizations and structured contractions still dominate.

For the finite objective, with y=Q^-1 r, A_i=partial_i Q, b_i=partial_i r and
V_i=b_i-A_i y, the exact contributions are

```text
g_i  = mult/4 * Re(2 b_i^H y - y^H A_i y),
H_ij = mult/2 * Re(V_i^H Q^-1 V_j).
```

Apply angular weights and radial masks to y and U y, use U's l-diagonal blocks,
then whiten V with one triangular solve and form its Gram matrix. No
`multipliers * n * n` derivative tensor is stored. For `N=nrad`, `A=angular
size`, `B=bands*nweights`, `Z=2*B*rzones`, and `n=A*N`, objective curvature costs
O(n^2 Z+n Z^2+n N Z). Barrier derivatives use X=Q^-1, Y=U X, W=U X U^H and
cell-pair contractions of O_b Y_ij O_c Y_ji and O_b W_ij O_c^H X_ji. The exact
complex contractions retain non-Hermitian stored-overlap roundoff. Per active
block their leading cost is

```text
O(n^3) + O(n^2 N) + N^2 (4 B A^3 + 2 B^2 A^2) complex multiply-adds.
```

`--tile-mib 128` bounds main cell-pair intermediates. Peak arrays scale as
O(n^2+n Z+N^2 B^2+(Z+2*sites)^2+tile_workspace). Only one dense m block resides
on the device; compact l-block U data, O and source coefficients are retained
on the host. Native float64/complex128 is used throughout, including CuPy.

The initial t is max(1,(D_start-1)/nu), overridable by `--barrier-start`.
The affine initialization centers the multiplier directions exactly, follows
an auxiliary objective, and removes that affine term before convergence can
be reported. Predictor steps differentiate stationarity using the full lifted
Hessian and are accepted only if the new decrement squared/t <=0.25. Otherwise
shorten the change in t. Accepted derivative evaluations are reused. Ordinary
centering requires decrement squared/t <=0.01 and Newton residual <=1e-5;
convergence additionally requires nu*t <= gap_tol*max(1,D), default gap_tol=1e-8.
The gap scale is not applicable during the affine initialization and is not an
interval optimality certificate even after it ends. No stopping tolerance was
relaxed to accommodate E34.

`--dry-plan` works without CuPy or instance construction. It includes the new
symbol variables in Newton cost/memory and exposes active-set scenarios,
derivative evaluations, amortized iteration times and costly predictor trials.
At lmax 24, four diag bands, 16 zones and 64/128 cells, device budgets remain
about **11.2/19.8 GB**, including the 8 GB runtime allowance. For four active
barriers, tentative H100 amortized times remain about **1–9 / 5–49 seconds**;
the added small LMIs are negligible beside the large matrices. These are
**untested predictions**, assuming effective native FP64 2–10 TFLOP/s plus the
stated wall-time allowances. A fresh predictor with two trial Hessians can
cost three derivative evaluations. The ten-band case needs its own dry plan.
For ten tied bands, the corresponding device budgets are **11.6/20.6 GB**
and four-active-block predictions **1.6–13.4 / 6.9–65.9 seconds**. GPU kernels,
cuSOLVER workspace and actual throughput remain untested locally.

## Checks, exact principal-symbol verification and local results

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B -I research/3d/test_zone_opt.py --check-case
RUN_DIR=runs/e34-check python -B -I research/3d/zone_opt.py --check
python -B -I research/3d/test_zone_opt.py --symbol-witnesses
```

`--check` fixes lmax=8,nrad=16,bands=4,diag,cell,source_lmax=64. It tests dense
reference finite/symbol derivatives, polar reduction, initialization and warm
transfer; solves the constrained problem; and cross-evaluates its finite
objective with the certifier's assembly/RHS. It no longer requires equality
with unconstrained SQP. `--check --sqp-reference` optionally adds SQP timings
(requires Clarabel), labels that result as lacking E34, and reports its symbol.
An inadmissible SQP reference is saved as `sqp-reference.npy`, not an optimizer
lambda. `--check` alone needs only NumPy/SciPy.

The sharp check converged in **84 iterations, 43 stages**, D=
**14.34545956563976**, versus the old finite-only D=14.32689926863444 (76
iterations). The E34 cost is **0.0185602970**, about 0.13%. Minimum symbol is
**1.0000281334e-6**, with primal/dual diagnostic gap below 2.8e-17. The original
objective is restored at iteration 75; ordinary stages require at most one
correction. Repeated solve times were 12.7–15.7 seconds on one numerical
thread. The full `--check` CLI passed with zero cross-evaluation difference.

The requested ten-band/EPS=.04/polar-tied layout also converged locally at
lmax=8,nrad=16: **131 iterations**, D=**11.109884553488033**, about 64.4 seconds
excluding construction. Its much richer source/multiplier space at this low
angular cutoff makes that value an unreliable lmax-24 prediction. All local
numerical jobs used one thread and a 170-second timeout. No lmax-24 production
solve or H100 execution was performed in this round.

Both saved check points passed `zone_certify` on all nine blocks with relative
backoff 1e-8: **14.345508281912657** (sharp) and **11.110244539803258** (caps).
The unbacked-off cap point has minimum symbol **1.0000047184e-6** and diagnostic
gap at most 1.03e-16. Both raw points pass the exact rational small-LMI check.
The independent continuum symbol search reports `no_negative_witness_found`
for each. Its E36 disk separations are nevertheless positive, about **0.05808**
(sharp) and **0.28510** (caps), causing CLI exit 2 with reason
`no positive radial-tau F_tau weight exists`. This distinction is essential:
an E34 pass does not establish that stronger proof weight or a full-ball bound.

For the four-band lmax-24 sharp case, my provisional prediction is
**D about 14.95–15.00**, an E34 penalty of roughly 0.01–0.06 against 14.936625,
and still roughly 0.83–0.88 below the old SQP certificate 15.834058. This
extrapolates the small-model increment; it is not a measured production result.
The old SQP point remains a feasible comparator for the same model and c.
The ten-band/smooth space is different and is not nested with the four sharp
45-degree bands, so there is no monotonicity argument comparing those optima.
Choose between their actual certified finite values, while retaining the
continuum proof's independent smoothness requirements.

The final optimizer output includes `symbol-aux.npy` in band-major/zone-major
order, shape (bands*rzones,2), columns (tau,b). `verify_lift` checks these tiny
LMIs with **exact rational arithmetic**: lambda and auxiliaries are exact
binary64 numbers, while chi and c use their printed decimals. It checks tau>0
and each exact determinant>0. A converged run fails closed if this final check
fails. `--symbol-check` constructs and verifies a lift without a finite model.
`symbol_exact_lift_verified=true` proves **only E34>cI** for these coefficients
and the defined nonnegative partition, not positivity of the full operator.

Agreement with `continuum_certify.principal_symbol_preflight` is tested on the
actual saved arrays, including its exact E40 fractions and polarization:

| point | all-direction minimum here | same-witness Rayleigh here | other checker |
|---|---:|---:|---|
| zo64 | -0.003668772527491204 | -0.003668739035605539 | verified negative; upper -0.003668739035605543 |
| old SQP | +0.002197043292878750 | +0.002197053311404532 | no negative witness; upper +0.002197053311404532 |

Thus **zo64 is refused and SQP accepted**, with an exact positive lift for SQP.
The small difference in minima comes from continuous direction minimization
versus the other checker's rational direction grid, not a sign, normalization,
frame, smoothing or backoff discrepancy. Reusing its exact direction and
polarization agrees within a few binary64 ulps; the E40 fraction evaluates
inside its rational interval exactly. The other checker's unsuccessful search
alone is not a positivity proof; the small-LMI lift supplies the stronger
all-direction condition here.

Every iteration logs `symbol_min`, `symbol_min_lower`,
`symbol_min_bracket_width`, the worst band/zone, requested margin and
`symbol_lift_slack_min`, alongside D, t, normalized decrement, finite-block
minimum eigenvalue estimates, solve residual/ridge and seconds per phase.
Finite eigenvalue diagnostics are inverse-iteration Ritz estimates, not
certified lower bounds. Symbol phase timings are separate. Watch failed
initialization, growing active sets, repeated predictor retries, large Newton
residuals/ridges, numerical bracket gaps and GPU pool high-water usage.
`status=converged` still requires all stopping checks and final exact E34
verification. The separate finite certifier remains necessary.

Backoff outputs are `lam+s*anchor` in absolute units by default; each backoff
reports its symbol margin as well as finite-block diagnostics. Relative units
use the excited Q infinity norm, matching GPU certifier convention; the CPU
certifier uses a spectral norm. Match actual shifts or saved effective arrays
when comparing independent certificates. An anchor backoff improves E34 by
s and preserves polar ties.

## Pod commands: requested models and the winning GPU ladder

Use Bash, fresh run directories, and an appropriate pod thread count. The
optimizer's empty `--backoff` skips its redundant scan before certification.
The certifier and continuum files are read-only and require no new polar flag.

```bash
set -euo pipefail
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
round="runs/$(date -u +%Y%m%dT%H%M%SZ)-e34"
common=(--lmax 24 --rzones 16 --weights diag --source-lmax 64)
caps=(0 10 30 50 70 90 110 130 150 170 180)
for kind in sharp caps; do
  model=(--bands 4 --band-smooth 0); tie=()
  if [[ "$kind" == caps ]]; then
    model=(--bands 10 --band-edges-deg "${caps[@]}" --band-smooth .04)
    tie=(--pole-iso)
  fi
  out="$round/$kind"
  RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device cpu \
    "${common[@]}" --nrad 16 "${model[@]}" "${tie[@]}" --symbol-margin 1e-6 --backoff
  python -B -I research/3d/zone_opt.py --symbol-check --rzones 16 \
    "${model[@]}" --symbol-margin 1e-6 --lam "$out/lam.npy"
  mkdir -p "$out-cert"
  RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device cpu \
    --stream --screen "${common[@]}" --nrad 16 "${model[@]}" --lam "$out/lam.npy"
done
```

On the H100, copy both runs and set `round` accordingly. The following chooses
the lower successful finite certificate. A sharp winner still needs the
continuum analysis's interface/tail treatment; use `best=caps` instead if that
proof requires smooth pole-isotropic weights. The E34 constraint alone does
not settle which variant admits a complete continuum proof.

```bash
set -euo pipefail
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
round=runs/REPLACE-WITH-CPU-E34-ROUND
best=$(python - "$round" <<'PY'
import json, sys
from pathlib import Path
choices = []
for name in ("sharp", "caps"):
    for line in (Path(sys.argv[1])/f"{name}-cert/trace.jsonl").read_text().splitlines():
        r = json.loads(line)
        if r.get("case") == "zone-certificate" and r.get("status") == "certified":
            choices.append((r["D_certified"], name))
if not choices:
    sys.exit("Neither model certified")
print(min(choices)[1])
PY
)
common=(--lmax 24 --rzones 16 --weights diag --source-lmax 64)
model=(--bands 4 --band-smooth 0); tie=()
if [[ "$best" == caps ]]; then
  model=(--bands 10 --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180 --band-smooth .04)
  tie=(--pole-iso)
fi
python -B -I research/3d/test_zone_opt.py --device gpu
for n in 64 128; do
  python -B -I research/3d/zone_opt.py --device gpu --dry-plan "${common[@]}" \
    --nrad "$n" "${model[@]}" "${tie[@]}" --symbol-margin 1e-6
done
ladder="runs/$(date -u +%Y%m%dT%H%M%SZ)-e34-h100-$best"
seed="$round/$best/lam.npy"
for n in 32 64 128; do
  out="$ladder/n$n"
  RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device gpu \
    "${common[@]}" --nrad "$n" "${model[@]}" "${tie[@]}" \
    --symbol-margin 1e-6 --warm-from "$seed" --backoff
  mkdir -p "$out-cert"
  RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device gpu \
    --stream --screen "${common[@]}" --nrad "$n" "${model[@]}" --lam "$out/lam.npy"
  seed="$out/lam.npy"
done
```
