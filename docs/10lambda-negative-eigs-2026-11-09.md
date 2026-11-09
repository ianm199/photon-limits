# 10λ duals: negative eigenvalues on null(L) (2026-11-09)

Question: why do the 10λ duals keep negative eigenvalues of F(y) on null(L) that the y_ν
correction cannot reach, and is there a certified 10λ bound in them?

Inputs: the tight completion-IPM duals on field-sym-L401-imchi2 (`--mirror`, ε 1e-10 iteration
64 and ε 1e-8 iterations 44 to 47), and the low-loss fast GCD duals on the 400-cell offset
instance (Im χ 1e-4). Background: docs/2d-10lambda-2026-11-07.md ("The tight 10λ dual does not
certify", "ε 1e-8 rerun") and docs/gcd-calibration.md ("10λ").

## Result

Both failures were an operator gap: each solver optimized a slightly different instance than the
spec the certifier checks. Both now have a certified 10λ bound, each from the certifier alone.

| Instance | Certified | How | Bundle |
|---|---:|---|---|
| 10λ axis field-sym-L401, Im χ 1e-2 | **55.549856119699826** | 0.96 × the ε 1e-10 completion dual + 0.04 × the certified GCD dual; no correction, σ 1.24e-10, error 1.34e-12 | bundles/ldos-L10-axis-imchi2-completion-blend |
| 10λ offset, 160,000 pixels, Im χ 1e-4, PML ln R −30 | **3376.6701341388608** | fast GCD run on the spec's own operator, y_m margin 1e-4; no correction, σ 3.12e-12, error 8.9e-13 | bundles/ldos-L10-imchi4-gcd-lnR30 |

- **Tight.** The instance is not mirror symmetric. The certifier's M has different boundary
  rules at the two outer PML edges, and 6.5e-6 of that asymmetry reaches U at 401 cells.
  `--mirror` solved the averaged instance. The averaged U couples a near-null even and odd pair
  of the exact operator, which gives one eigenvalue of −8.4e-8 (ε 1e-8 dual) or −7.6e-9 (ε 1e-10
  dual). The blend costs 0.056% over the uncertified dual value and sits 1.33% below fast GCD.
- **Low loss.** dolphindes grades its PML to ln R −30; our spec used R = 1e-8. At Im χ 1e-4 the
  R = 1e-8 operator is not passive: the P-part of the identity direction has six negative
  eigenvalues. Raising y_ν pushes those six down, and GCD cannot start on that operator. With
  ln R −30 the operator is passive, GCD runs on it directly, and its final dual certifies.
  160,000 pixels is 2.78× Princeton's largest published case.
- Spend: $12.80 (AWS c8a.16xlarge 2.30 h, $7.96; Runpod H100 1.21 h, $4.84). Ledger $438.85.

## Method

The certifier's F(y) on null(L) is congruent to the field form of completion/field.py written
with the exact map U = [A, −A E_i], where A is the Schur complement of the background block of
the certifier's M. research/negeig/core.py builds that A from the spec with iterative refinement
whose residuals are computed in double-double, so it is the binary64 rounding of the exact map.
Its inertia matched the certifier's count on every dual tried. The questions were then asked as
eigenpairs and inertia counts of explicit sparse operators in w′ = (E_D, s). All of it ran on one
AWS c8a.16xlarge through warm workers (research/negeig/worker.py, research/negeig/q.sh) that keep
the instance, the operators and the factorizations in memory between queries. A query took
1 to 12 minutes. One Runpod H100 ran the GCD solves.

## Claim ledger

| Claim | Start | Falsifier | Rung | Verdict | End |
|---|---:|---|---|---|---:|
| H1. The solver optimizes a different operator than the certifier checks | 0.6 | ‖F_solver − F_cert‖ along the bad eigenvectors far below their eigenvalues | 1: operator gap along the eigenvectors | **Holds** for both. Tight: gap +1.48e-7 against θ −8.38e-8, from `--mirror` averaging of a really asymmetric instance; the LU part of the hypothesis is refuted (U exact to 2.5e-15). GCD: dolphindes' Ginv differs by 3.9e-6 (PML grading) | 0.95 |
| H1a. The tight bad eigenvector is odd under the mirror | 0.35 | it is even | 1 | **Refuted.** Mixed parity, even fraction 0.59 (ε 1e-8) and 0.16 (ε 1e-10); replaced by P4, an even–odd pair mixed by the asymmetry | 0.02 |
| H2. Sign or scale error in the ε term or the mirror expansion | 0.25 | the solver's own operator at the expanded y has no eigenvalue below ε | 1 | **Refuted.** Smallest eigenvalue of the solver's own operator 1.113e-8 > ε 1e-8 | 0.02 |
| H3. The negative directions are genuine for this relaxation's dual | 0.15 | a repaired y or a solver run on the exact operator certifies | 3 | **Refuted.** Both instances certify, with no correction | 0.02 |
| H4 (new). At low loss the R = 1e-8 spec operator is not passive, which blocks y_ν and GCD | after test 3 | a passivity count of 0 on that operator | 1 | **Holds.** Six negative eigenvalues at R = 1e-8, none at ln R −30 | 0.9 |

## Predictions before each test

Test 1, accuracy of U (rung 0 to 1, no solve of the SDP):

- P1 (0.85). The refined U is mirror symmetric to below 1e-13 of max|U|. If not, the asymmetry
  of the instance files is in M or the spec and not in the LU solve.
- P2 (0.8). The instance file's U differs from the refined U by at least 3e-6 of max|U| in the
  perimeter block, about half its measured asymmetry 6.5e-6 or more.
- P3 (0.8). The refinement converges, which needs cond(M_bb) u below 1.

## Stage 1 progress

**Test 1: the instance files' U is exact, and the instance is not mirror symmetric.**
(research/negeig/queries/001-tight-exterior.py; output in the evidence dir, q/001-result.json.)

- The refinement converged at once. The first correction was 3.1e-15 of max|Y| and the second
  5e-29, so cond(M_bb) u is about 1e-15 and one plain LU solve is already exact to rounding. P3
  held.
- The file's U matches the refined U to 2.5e-15 of max|U| (161.1). Its perimeter block matches to
  2.9e-14 absolute against entries up to 146, its s column to 4e-13 against 14, its objective row
  to 1.5e-15. P2 is refuted: the solver had the certifier's U.
- **The refined U has the same asymmetry as the file's, 6.5e-6.** P1 is refuted. The incident
  field is asymmetric by 1.8e-6 as well. So the instance itself is not mirror symmetric; the
  asymmetry is not rounding in the exterior solve, as completion/mirror.py's docstring says.
  Mirror-averaging moves U by 3.3e-6 of max|U| away from the certified instance.
- The cause is the outer edge of the PML (queries/004-asym-cause.py). The certifier's M, like
  builder/ldos.py, has no q_{−1} term at the low edge of each axis (c−_0 = 0), while the high edge
  keeps c+_{n−1} = p_{n−1} q_{n−1} with f_n = 0. So the two outer edges carry different boundary
  conditions, and M differs from its mirror image by up to 11.6 in entries of about 3,200. With
  the last half-point inverse stretch in y set to 0, M is exactly symmetric and the refined A's
  asymmetry is exactly 0. The PML lets about 6.5e-6 of the edge difference back into the design
  at 10λ. The measured asymmetry grows with size: 2e-10 at L21, 7e-10 at L81, 4.3e-8 at L161,
  1.9e-6 at L281 (from the runs' result.json files).

Test 2, operators at the tight ε 1e-8 iteration-46 dual, if H1 holds:

- The exact operator F_X has exactly one eigenvalue below zero in the P-metric
  Id = UᴴU + e_s e_sᵀ (the certifier's excess is one).
- The solver's own operator F_s (mirror-averaged file U) has none below ε/2 = 5e-9.
- So the gap vᴴ(F_s − F_X)v / vᴴ Id v along the bad eigenvector v is at least |θ| + ε.
- H2 predicts instead that F_s also has an eigenvalue below ε/2 along v.

Added after test 1, before the eigenvectors were computed. Write U = U_s + U_a with U_s the
mirror-even part the solver used and U_a the odd part, about 3.3e-6 of max|U|. The multipliers
are mirror symmetric, so to first order in U_a the gap F_X − F_s couples the even and odd blocks
and vanishes on a vector of pure parity. A negative eigenvalue then needs an even and an odd
eigenpair of F_s, both near ε, that the gap mixes: the 2 × 2 block [[θ_e, δ], [δ*, θ_o]] goes
negative once |δ|² > θ_e θ_o.

- P4 (0.6). The bad eigenvector has mixed parity, even fraction between 0.2 and 0.8. This
  replaces H1a, which predicted an odd vector.
- P5 (0.6). Its gap to F_s is at least |θ|, and F_s itself has nothing below ε/2.

**Test 2 result: H1 holds for the tight dual, and the mirror averaging is the operator gap.**
(queries/002-tight-forms.py and 003-tight-eig.py; q/002-counts-tight-e8-it46.json,
q/003-eig-tight-e8-it46.json, q/003-solver-eig-tight-e8-it46.json, eigenvectors in q/003-vec*.npz.)

| Operator at the ε 1e-8 iteration-46 dual | Eigenvalues below 0 | Below ε/2 | Smallest eigenvalue (P-metric) |
|---|---:|---:|---|
| F_X, exact U (the certifier's operator) | 1 | | −8.381e-8, then 1.113e-8 |
| F_f, instance-file U | 1 | | same as F_X to 1e-20 |
| F_s, mirror-averaged file U (the solver's) | 0 | 0 | 1.113e-8, above ε = 1e-8 |

- The exact operator has exactly one negative eigenvalue, as the certifier counts. My operator
  reproduces the certifier's inertia.
- The solver's own operator is ε-feasible: nothing below 0.99 ε, smallest eigenvalue 1.113e-8. So
  the dual is feasible for the problem the solver solved. H2 is refuted; its falsifier held.
- Along the bad eigenvector v the gap vᴴ(F_s − F_X)v / vᴴ Id v is +1.48e-7. That exceeds
  |θ| + ε = 9.4e-8, as P5 required. The gaps to the raw file U and to a plain-LU rebuild are 1e-20.
  The next five eigenvectors have gaps of 4e-12 to 1.2e-11, a thousand times smaller than their
  eigenvalues.
- v has mixed parity: even fraction 0.59. P4 holds and H1a is refuted. Its two neighbours at
  1.113e-8 and 1.119e-8 are a nearly degenerate even and odd pair (even fractions 0.9986 and
  0.0014). That is the mechanism of P4: the asymmetric part of U couples near-null even and odd
  modes, and the coupling exceeds their geometric mean.
- v does not run through s: s fraction 2.4e-10. Its pixel polarization is spread over the whole
  design (P_n90 19,922 pixels, 42% of |P|² within 5 cells of the edge).
- Raising y_ν lifts v at 4.6e-4 per unit of y_m. Clearing −8.4e-8 that way needs Δy_m 1.8e-4, a
  0.34% raise. The certifier's correction did not find a proof at any raise. Why was not tested;
  the identity direction's s–P cross terms at κ 1100 may push other directions down.

Test 3, the low-loss GCD final dual on the offset instance (no mirror, L even):

- P6 (0.7). dolphindes' Ginv matches the refined A of the certifier's spec to below 1e-12 of
  max|A|, since one plain LU solve proved exact at 10λ. Then H1 is refuted for GCD.
- P7 (0.6). The six negative eigenvalues are tiny in the P-metric, below 1e-10, so the GCD
  iterate sits at the PSD wall of its own operator and agreement to rounding is not enough.

**Test 3 result: H1 holds for GCD too, through dolphindes' own PML.**
(queries/101-gcd-load.py, 102-gcd-dolphindes.py, 103-gcd-eig.py; q2/101-counts.json,
q2/102-result.json, q2/103-eig.json.)

- The exact operator at the final dual has exactly six eigenvalues below 0, as the certifier
  counts (234,246 against 234,240). All six lie below −1e-8: −6.11e-8, −5.56e-8, −3.06e-8,
  −2.86e-8, −1.55e-8 and −1.44e-8. They come in nearly degenerate pairs. The next eigenvalues are
  1.03e-9 and 1.14e-9. P7 is refuted.
- **dolphindes' Ginv differs from the certifier's A by 3.9e-6 of max|A|.** Its perimeter block is
  off by 6.3e-4 in entries up to 146. Its stencil part matches to 5e-11 and the best scalar fit is
  1 − 5e-12. Its incident field differs from the spec's by 1.4e-5, and its vacuum LDOS (0.78783067)
  from ours (0.78782938) by 1.6e-6. So P6 is refuted. dolphindes grades its PML with ln R = −30;
  the spec from gcd/make_spec_and_y.py uses R = 1e-8 and the certifier's edge rule. GCD therefore
  optimizes a slightly different instance, as the tight IPM does through `--mirror`.
- The bad eigenvectors do not run through s (s fraction 1e-13 to 6e-16). Their polarization sits
  at the design's edges: 71% to 75% of |P|² within 5 cells of the edge, peaks at the far edge
  x = 399 from the source. That is where the perimeter block acts.
- GCD is feasible on its own operator (queries/104-gcd-gap.py): dolphindes' operator at the same
  dual has no eigenvalue below 0, and 47 below 1e-9. So the margin is thin, and a 3.9e-6 operator
  change is enough to flip six directions.
- This also explains the ε 1e-7 run. That run kept A(d) − 1e-7 I positive definite on dolphindes'
  operator, and six negative eigenvalues of the certifier's operator remained. Five or more of
  them must lie in the s = 0 block, which is A(d) itself, so only an operator gap fits.

## Stage 2: smallest repro

Skipped. The warm worker answered the mechanism question directly at 10λ in under 15 minutes
per query, so a smaller failing size would not have made the loop faster. The size dependence
is already on record: the mirror asymmetry of the tight family grows from 2e-10 (L21) to 1.9e-6
(L281) and 6.5e-6 (L401), and the 7λ ε 1e-10 dual needed only a y_ν raise.

## Stage 3: ways out

**(b) Multi-direction repair with free pixel multipliers does not converge.** The objective is
κ y_m alone, so pixel multipliers cost nothing, and research/negeig/repair.py moves them to lift
the tracked bottom eigenvalues.

- Least-norm lift of the eigenvalues below 20τ (τ 2e-10, 32 tracked), on the ε 1e-10
  iteration-64 dual (queries/005-tight-repair.py). The bottom eigenvalue went −7.6e-9, −1.6e-9,
  −1.5e-9, −1.5e-9, −1.4e-9, −1.0e-9, −2.3e-9, −1.0e-9 over eight rounds, with 1 to 5 negative
  eigenvalues each round. Each step lifts its targets and pushes untracked members of the
  near-null cluster below zero; the iteration-64 dual has nine eigenvalues between 0 and 2e-10.
  The certifier refused the last iterate with two extra pivots.
- The same on the low-loss GCD dual (queries/105-gcd-repair.py, six tracked) made it worse: one
  step of relative size 6e-4 left 4,311 eigenvalues below zero. I stopped it.
- A subspace version that holds the whole tracked 64 × 64 block fixed needed a step of 1.5% of
  max|y| in its first round. I stopped it too.

**(a) For the tight dual: blend with a certified dual of the same instance.** F is affine in
the multipliers, so F((1 − t) y + t y_g) = (1 − t) F(y) + t F(y_g). The fast-GCD dual of
field-sym-L401 (certified 56.296378626336996) is strictly feasible on the exact operator: no
eigenvalue below 0, the smallest 6.1e-10 (queries/006-tight-blend.py). Along the bad eigenvector
of the iteration-64 dual (θ −7.6e-9, even fraction 0.16), vᴴ F(y_g) v is 6.0e-7.

| t | Eigenvalues below 0 | Below 1e-10 | Uncertified value of y_t |
|---:|---:|---:|---:|
| 0 | 1 | (10 below 2e-10) | 55.518751 |
| 0.002, 0.005, 0.01, 0.02 | 1 | 1 | |
| 0.05 | 0 | 0 | 55.5576 |

Prediction before the certificate (P9, 0.6): `certify` proves y_0.05 with at most a y_ν
correction below 1e-3 of the bound.

**(a) For the low-loss GCD dual: run GCD on the certifier's operator.** gcd/fast.py
`--operator spec` swaps dolphindes' vacuum operator for the spec's M and its 1/ω² (gcd/fast_setup.py).
On the pod, dolphindes' Ginv then matches the refined A of the spec to 1.8e-16 of max|A|, its
vacuum LDOS equals the spec's to all printed digits, and its incident field matches to 1.9e-14
(queries/106-gcd-spec-operator.py). Prediction before the run (P8, 0.65): a warm start from the
ε 0 run's best field on the spec operator gives checkpoint duals with no excess negative pivots,
certified within 0.5% of that run's GCD value 3376.615.

**The blend certifies: 55.55763239581063 on field-sym-L401-imchi2** (queries/007-tight-blend-cert.py;
q/007-cert-t0.05.json). `certify sparse-ldos` (certifier at master, source 82cb6753…) proves
y_0.05 from scratch with no correction: shift 1.48e-10, proof error 1.28e-12, a margin of 115.
P9 held. The y_t at t 0.03 is refused with one extra pivot, as its count predicted.

- This is the first certified tight-route bound at 10λ. It sits 1.31% below fast GCD's
  56.296378626336996 on the same instance and 0.070% above the iteration-64 dual value 55.518751,
  which is not certified.
- The cost of the blend is t times the gap between the two duals' values: 0.05 × 0.777 = 0.039.

y_0.04 also certifies: **55.549856119699826**, no correction, shift 1.24e-10, proof error 1.34e-12
(q/009-cert-t0.04.json). y_0.035 has no eigenvalue below 0 and one below 1e-10, so it was not
tried. verify2 `--residual dd` refuses y_0.05: its inertia count passes (235,209 negative
eigenvalues, the allowed number), and its residual bound 7.09e-10 sits just above its shift
6.19e-10 (q/008-v2dd-t0.05.json, 800 s on 16 threads). y_0.1 (certified 55.596513776364653)
went to verify2 for a second checker.

**Low loss: the spec operator is not passive, and GCD cannot start on it.** The first
`--operator spec` run spent 500 s in GCD's start-up loop. That loop raises the multiplier of the
global Im projector, the passivity direction, until A(d) factors; it never factored. On the CPU
pod (queries/107-passivity.py, 108-passivity-variants.py) the passivity form at Im χ 1e-4 has
**six negative eigenvalues** on the spec operator, the same count as the refused duals.

| Spec variant at L400, Im χ 1e-4 | Passivity form, eigenvalues below 0 |
|---|---:|
| make_spec_and_y.py as used (PML R = 1e-8, the certifier's edge rule) | 6 |
| the same with both outer half-point stretches set to 0 (symmetric edges) | 6 |
| PML graded to ln R = −30 (dolphindes' value) | 0 |
| both changes | 0 |

- So the obstruction for low loss is the weak R = 1e-8 PML. Its discrete exterior has six
  directions where the anti-Hermitian part of Ginv is a gain larger than the material loss
  Im χ / |χ|² = 4e-6. Every identity-direction raise adds this form, so a y_ν raise pushes those
  six directions down. That is why the y_ν correction "cannot reach" them. It also fits the count
  growing at large raises. At Im χ 1e-2 the material term is 100 times larger.
- The edge rule is not the cause here; it only breaks the mirror symmetry.
- GCD on dolphindes' operator (ln R −30, periodic edges) never saw these directions.
- Next: GCD on a spec with ln R −30 (gcd/make_spec_and_y.py now reads PML_LNR), warm-started from
  the ε 0 run's best field. Prediction (P10, 0.6): it starts feasible, and its checkpoints
  certify with no excess pivots, within 1% of the old GCD value 3376.615. This bounds a slightly
  different discrete instance: the PML grading differs from the 3λ to 7λ low-loss rows.

**GCD on the ln R −30 spec starts and stays feasible.** Run
runs/20261109T0435Z-h100-gcdlow-L10-lnR30-warm (one Runpod H100, 2,400 s limit, warm start from the
ε 0 run's best field, cap 600, `--operator spec`, PML_LNR −30). GCD's start-up loop passed at
once. The GCD value went 3379.98 at iteration 1 to a best of 3371.95 at iteration 22, below the old
run's 3376.615 on dolphindes' operator. The run stopped at its time limit at iteration 25, k 411.

On the exact operator of that spec (queries/109-lnr30-margin.py, spec sha256 bcad0615…), both the
best and the final dual have no eigenvalue below 0. P10's first half held.

| Dual | Below 0 | Smallest eigenvalue (P-metric) | Next | dF/dy_m of the smallest |
|---|---:|---:|---:|---:|
| best, iteration 22 | 0 | 1.8e-14 | 1.6e-12 | 0.48 |
| final, iteration 25 | 0 | 2.1e-14 | 5.9e-11 | 0.56 |

The smallest eigenvalue is the s-direction set by the y_m margin 1e-6 (s fraction 5e-12, the only
eigenvector that y_m lifts strongly). The pod's own checkpoint certificate (iteration 9) passed the
double-double count with a shift of 4.9e-14 and then could not prove it against the proof error, so
it walked the correction ladder until its 1,500 s timeout. A larger y_m margin lifts that one
direction at a cost of the margin times the bound.

**The final dual certifies: 3376.6701341388608** (runs/20261109T0435Z-h100-gcdlow-L10-lnR30-warm/certs/final-m1e-4,
certified on the AWS pod with 60 threads in 92 s). y_m margin 1e-4, no correction, shift 3.12e-12,
proof error 8.9e-13, a margin of 3.5. P10 held: 0.0016% above the old run's uncertified GCD value.

- The best field (GCD value 3371.95) does not prove at margins 1e-4 or 1e-3. Its double-double
  count passes at a shift of 1.95e-13, against a proof error of 4.0e-12. Its second-smallest
  eigenvalue in the P-metric is 1.6e-12, against 5.9e-11 for the final field. The margin was not
  the binding direction, so the y_m margin does not help it.
- This instance differs from the 3λ to 7λ low-loss rows in its PML grading (ln R −30 against
  R = 1e-8). The vacuum LDOS differs by 4.3e-7 relative. The certified value bounds this discrete
  instance only.
- verify2 was not run. It refuses every low-loss GCD dual through 7λ, with residual bounds far
  above σ.

## What did not work

- **Larger ε for the tight run** (2026-11-08, refuted there).
- **Free-pixel-multiplier repair** (stage 3b above). The tracked eigenvalues rose, and untracked
  members of the near-null cluster fell below zero.
- **The y_ν correction alone.** For the tight dual the cause was not tested. A likely one: at κ 1100 the identity
  direction's s–P cross terms make it indefinite, so a raise lowers other directions. At low loss it fails because the identity direction's P-part is the
  passivity form, which has six negative eigenvalues on the R = 1e-8 operator.
- **verify2 as a second checker for the tight blend.** It passes the inertia count on y_0.05 and
  y_0.1 but its residual bound (7.1e-10 and 3.1e-8, with factor growth 1.9e7 and 2.7e8) sits
  above its shift (6.2e-10 and 1.1e-9).

## Cheapest next steps

- A two-checker tight 10λ value needs a dual with no blend. Solve with `--mirror` on an exactly
  symmetric spec: the same instance with the last y half-point inverse stretch set to 0
  (queries/004-asym-cause.py shows the refined A is then exactly symmetric). That is a 4.5 h H200
  run, about $24.
- The low-loss 3λ to 7λ rows can be recomputed on ln R −30 specs, so the low-loss size series is
  one family. The R = 1e-8 rows certify, so this is about consistency only.
- The best low-loss field (3371.95) would certify after a short GCD continuation at a small ε,
  which gives the P-directions margin.

## Files

- research/negeig/: core.py (spec → M, exact exterior elimination, field forms, inertia counts,
  shift-invert eigenpairs, eigenvector diagnostics), repair.py, worker.py, q.sh, pod_setup.sh,
  queries/ (every query in the order it ran), pull.sh (the exact commands).
- Evidence: runs/20261109T0300Z-c8a.16xlarge-negeig (q/ for the tight instance, q2/ for low loss:
  each query's .py, .out, .done and result JSON; eigenvectors as .npz; certificates and verify2
  outputs). q2/105-gcd-repair.out was overwritten when the worker restarted; its numbers above come
  from the live log.
- GCD runs: runs/20261109T0435Z-h100-gcdlow-L10-lnR30-warm (the certified run),
  runs/20261109T0405Z-h100-gcdlow-L10-spec-warm (stuck in GCD's start-up loop on the R = 1e-8
  operator, stopped after 500 s), runs/20261109T0500Z-h100-gcdcheck (check.sh's GCD lane on the
  default path and a byte check of the default spec text after the gcd/ changes: both pass).
- Code changes: gcd/fast.py `--operator spec`, gcd/fast_setup.py (the spec's M in dolphindes),
  gcd/make_spec_and_y.py (PML_LNR), completion/mirror.py (docstring: the asymmetry is real).
