# Mode converter past 400 pixels: no trace bound for purity, and the floor formulation

2026-11-03. Instances from `builder/modeconv_floor.py`, solves by `ipm/sdpa_ipm.py` (and the
mirror-reduced `ipm/block_ipm.py`), certificates by `certifier/bin/certify` in SDPA file mode.
Every bound below is certified, R-free (trace multiplier 0, no correction), with its trace bound
proven by `--trace-dual` (`trace_bound.status = verified`), unless a row says otherwise. Background:
`docs/g5a-stanford-scaling.md` (the 1,560 and 3,660 px squares and their designs).

## Where this stands: parked (2026-11-04)

The mode converter is parked. The emitter (LDOS) problem is where the project pushes next.
Each finding below is rated by our confidence that it holds and that experts would care, before
any physicist review.

- **Our certifier routes fail for purity in larger squares (proved).** In the paper's
  formulation the relaxation has recession directions once the square grows, so every
  dual-feasible matrix is singular and neither the strict route nor the finite-R route can
  certify anything. "Why the purity relaxation has no trace bound" has the proof. This does not
  show that no ceiling below 1 exists: a singular dual slack can still prove a nontrivial
  ceiling (an independent review gave a 3 × 3 example with unbounded trace and ceiling ½).
  Whether a ceiling below 1 exists is open; facial reduction or a reduced-space certificate is
  the tool to try.
- **Conditional ceilings, tight but narrow (about 60%).** The 9× area ceiling sits 0.0009 above
  the best design. It holds only for designs that pass at least τ of the light and store at most
  M times their output power. The floor is easy to defend. The cap is a design-class choice that
  a reviewer can call arbitrary.
- **Purity is a weak engineering metric.** A device that converts 99.9% of a tiny output is
  useless. Engineers judge a converter by how much light ends up in the target mode.
- **Size.** 7,321 unknowns is 9× Stanford's published size and well below the 57,600 of the
  largest published tight 2D bound. Going further needs the double-double witness before about
  10,000 unknowns.

The emitter problem is the better one to push for three reasons. Its bounds need no design-class
conditions. It is already at 14,401 unknowns, and it is the route past 57,600 (G6a). Princeton
publishes values and code for the same problem, so a larger certified bound is checkable against
them.

If the mode converter is picked up again, start with a bound on the power converted into the
target mode. That objective has no zero denominator, so it likely needs neither the floor nor
the cap. Before that, ask a physicist two questions: is this degeneracy of the purity relaxation already known, and
is the converted-power bound the one they would want?

## Results first

**Our certifier routes cannot certify a purity ceiling below 1 for the 2/3 λ and 1 λ squares in
the paper's relaxation, with or without the phase equality.** Every solve stalls with tr X
running to 1e6–1e8, and the runaway directions have no output. Given such a direction, no trace
bound R exists and every dual-feasible matrix is singular, so neither certifier route can work
(proof in "Why the purity relaxation has no trace bound"). A singular dual can still prove a
ceiling, so this is a limit of our certification routes; a ceiling below 1 has not been ruled
out. The best designs
show the physical side: they reach high purity by passing almost no light. The trivial ceiling
of 1 already sits within 0.7% and 0.13% of them.

| Square, grid | Best purity design | Its transmission | Ceiling | Gap |
|---|---:|---:|---:|---:|
| 1/3 λ, λ/60, 400 px | 0.96591 | 3.51 | 0.97864 (certified; 0.97707 with the phase equality) | 0.0127 |
| 2/3 λ, λ/60, 1,560 px | 0.99284 grayscale, 0.98121 binary | 0.0125, 0.0088 | 1 (trivial) | 0.0072 |
| 1 λ, λ/60, 3,660 px | 0.99871 grayscale, 0.99641 binary | 0.041, not measured | 1 (trivial) | 0.0013 |

Transmission T is the purity denominator ‖W z_t‖² relative to the straight waveguide. The
straight waveguide sets the design pixels inside the waveguide slab to contrast 1 and the rest
to 0. The 400 px design passes 3.5 times the straight waveguide's output, because it also
redirects the line source's unguided field into the output line.

**Two constraints that every real design satisfies make the relaxation bounded at 2/3 λ.**
- The per-pixel phase equality Im(conj(y_i) z_i) = 0 removes "gain" directions.
- A transmission floor (output at least τ times the straight waveguide's) removes near-blocking
  designs.

Either one alone still stalls; with both, the interior-point method converges and the trace
bound is proven. That gives a purity ceiling for every design with T >= τ, which is the
question a chip designer asks.

**Certified floor ceilings, 2/3 λ square at λ/30 (380 px, n = 761), with same-grid designs:**

| τ | Certified ceiling | Proven R | Best grayscale design (T) | Gap | Best binary design (T) | Gap |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | **0.99782804** | 17,391 | 0.99488 (0.0100) | 0.0029 | 0.89510 (0.017) | 0.103 |
| 0.03 | **0.99775467** | 7,892 * | | | | |
| 0.1 | **0.99671685** | 2,778 | 0.99344 (0.1000) | 0.0033 | 0.98443 (0.114) | 0.0123 |
| 0.3 | **0.99508773** | 3,618 * | | | | |
| 1 | **0.99357895** | 353 | 0.99211 (1.0000) | 0.0015 | 0.97694 (1.223) | 0.0166 |
| 3 | **0.99234435** | 3,190 * | | | | |

\* proven by the τ = 0.01 aux dual, which is valid at every larger τ.

- The grayscale gaps are 0.15–0.33%. That is 4–9 times tighter than the published 400 px case
  (1.27%). The relaxation is close to tight for designs that pass light.
- The phase-only certificate at 400 px is reproduced: with the floor at τ = 0.1, which is
  inactive there, the certificate is **0.97706927** (R proven 65.9). The phase equality alone
  gave 0.9770677.
- 2/3 λ at λ/20 (169 px) and τ = 0.1 certifies **0.99671742**, which is the `./check.sh` case.
- **Resolution:** the 2× pair λ/30 → λ/60 moves the ceilings by −4.2e-4 (τ = 0.1) and −5.5e-4
  (τ = 1), even though the λ/60 square is 2.6% larger. Equal-area λ/20 → λ/30 moves them by
  −5.7e-7 and −6.7e-4 ("Resolution check"). The floor ceilings are converged to about 5e-4 to 1e-3.

**The full 1,560 px grid (2/3 λ at λ/60) is certified:** **0.99629845** at τ = 0.1 and
**0.99303377** at τ = 1, by both checkers. The best designs there are 0.99264 and 0.99044, so the
gaps are 0.37 and 0.26 points. These needed a fix to the interior-point iteration: with a fixed
centering exponent the solver drifted off the central path and crawled (200 iterations
unconverged). SDPT3's adaptive exponent and step fraction converge in 79–84 iterations
("The λ/60 crawl and its fix").

**Where it stops.**
- **The 1 λ square needed a third condition for our certifier routes.** A third family of
  unbounded relaxation directions survives the phase equality and the floor: unexcited, no
  output, lossless on aggregate. Maximizing polarization per unit output S = ‖y‖²/‖z_t‖² over
  real designs at a 0.1 floor reached 94,765 in the 1 λ square (still rising when stopped),
  against 43 at 2/3 λ. That suggests resonant designs but does not prove S is unbounded. The 1 λ
  ceilings are for a stated design class, S <= M; S is a Q-like proxy whose relation to physical
  Q is not derived. The best purity designs have S = 5–117, so M = 1,000
  keeps all of them ("A third family at 1 λ").

**Certified 1 λ ceilings (phase equality, floor τ, cap M; R-free):**

| Grid | τ | M = 100 | M = 1,000 | Best design in class (S) |
|---|---:|---:|---:|---:|
| λ/20, 441 px | 0.1 | **0.99951025** | **0.99957198** | 0.99892 (40) |
| λ/20 | 1 | **0.99947855** | **0.99955987** | 0.99867 (8.8) |
| λ/30, 930 px | 0.1 | **0.99943964** | **0.99952783** | |
| λ/30 | 1 | **0.99932348** | **0.99950235** | |
| λ/60, 3,660 px | 0.1 | | **0.99955531** | 0.99867 (117) |

The gaps to real designs are 0.06–0.09%, the tightest in this work. The ceilings rise with M
(0.99965 at 1e4, 0.99994 at 1e5 for λ/20, τ = 0.1), because the relaxation spends the whole
stored-energy budget.

Designs under the floor at λ/60, from forward simulations:

| Square | τ | Best grayscale (T) | Best binary (T) |
|---|---:|---:|---:|
| 2/3 λ, 1,560 px | 0.1 | 0.99264 (0.100) | 0.98998 (0.151) |
| 2/3 λ, 1,560 px | 1 | 0.99044 (1.000) | 0.95830 (1.370) |
| 1 λ, 3,660 px | 0.1 | 0.99867 (0.100) | 0.99636 (0.163) |
| 1 λ, 3,660 px | 1 | 0.99349 (1.000) | none met the floor |

## Why the purity relaxation has no trace bound

The G1 files encode max tr(P X) s.t. tr(Q X) = 1, tr(A_i X) <= 0, X ⪰ 0, with Q the output
norm, P the projection onto the target mode (0 ⪯ P ⪯ Q, since purity is at most 1) and A_i the
per-coordinate pixel constraints. Call D ⪰ 0, D ≠ 0, a recession direction when
tr(Q D) = 0 and tr(A_i D) <= 0 for every i: X + t D stays feasible for every t, so tr X is
unbounded.

**Claim.** If a recession direction exists, every dual-feasible matrix is singular, so no
strictly feasible dual exists and no finite R exists.

*Proof.* Let F = ν Q + Σ λ_i A_i − P ⪰ 0 with λ ⪰ 0. Then tr(P D) = 0, because
0 <= tr(P D) <= tr(Q D) = 0. So tr(F D) = Σ λ_i tr(A_i D) <= 0. Both F and D are PSD, so
tr(F D) >= 0, hence tr(F D) = 0 and F D = 0. ∎

The certifier has two routes, and the claim closes both. The R route repairs a slightly
negative λ_min(F(y)) at cost R·δ and needs R < ∞. The strict route needs a proven λ_min > 0.
The claim says nothing about whether a singular F exists with a useful objective. Example:
maximize tr(P X) with P = diag(1, 0, 0), tr(Q X) = 1 for Q = diag(1, 1, 0), and
tr(A X) <= 0 for A = diag(1, −1, 0). The ceiling is ½, X = diag(½, ½, t) is feasible for every
t >= 0, and ν = λ = ½ gives F = 0, which proves ½ exactly.
Conversely, when no recession direction exists, the feasible set is compact, R is finite and
a strictly feasible dual exists. That is the standard conic duality statement, and the
certificates below prove it per instance: a proven trace bound is a proof of boundedness.

Two families of recession directions occur, and each needs its own constraint.

**Near-blockers (α ≠ 0).** A design that cancels the output field has z_t = 0 at nonzero
excitation. The output line sees only a few strong directions: the singular values of the
design-to-output propagator fall from 5.4 to 4.4e-4 within eight modes
(`research/modeconv/near_blocker.py`). So a design with 1,560 free contrasts can cancel the
output almost completely: the blocker search reached 5.7e-5 of the output of an empty square,
and was still improving. Physical designs therefore come close to recession directions, with
tr X per unit output above 1e5. This is also why the best purity designs in larger squares pass so little light.

**Gain directions (α = 0).** The G1 relaxation gives the real and imaginary coordinate of a
pixel separate contrasts. That is a complex susceptibility, gain included, so the relaxation
admits a polarization with no excitation and no output. Falsifier, run on the 2/3 λ square at
λ/30 with the floor and without the phase equality
(`research/modeconv/stall_direction.py`): the IPM stalls with tr X = 6.9e6, and the top
eigenvectors of X have α² = 4e-15, output power 2e-7 and a net phase residual
Σ Im(conj(y_i) z_i) = +0.107 per unit ‖y‖². For a lossless pixel that residual is exactly 0. A
nonzero sum is net power produced by the pixels.

**The two constraints.**

- Phase equality, per pixel: Im(conj(y_i) z_i) = 0. A pixel has one real contrast θ_i, so
  conj(y_i) z_i = θ_i |z_i|² is real (docs/r-reduction.md C2; re-proven in
  docs/correctness-audit.md (b)). It is a quadratic equality tr(C_i X) = 0 with
  C_i = Sym(e_{u_i} g1ᵀ) + Sym(e_{v_i} g2ᵀ). A physical design satisfies it to 2e-17
  (`research/modeconv/check_floor_rows.py`).
- Transmission floor: α² <= K = 1/(τ P_ref). A design at unit output power has
  α = 1/‖z_t(θ)‖, so every design with ‖z_t(θ)‖² >= τ P_ref satisfies it. P_ref is the
  straight waveguide's ‖z_t‖². The check script confirms X_aa = 1/P(θ) on physical designs.
  A recession direction must have D_αα = 0, so the floor removes the near-blockers.

Each one alone leaves the other family. On the 2/3 λ square at λ/30 with τ = 0.1 (n = 761):

| Phase equality | Floor | Result (`ipm/sdpa_ipm.py`, trace row pinned at 0) |
|---|---|---|
| no | no | stalls at 120 iterations, tr X 7.5e6, dual 1.0067 |
| no | yes | stalls at 120 iterations, tr X 6.9e6, dual 1.0022 |
| yes | no | stalls at 120 iterations, tr X 6.7e7, dual 1.0062 |
| yes | yes | converges in 65 iterations, tr X* = 136, certified 0.99671685 |

Runs: `runs/20261103T151500Z-desktop-modeconv-floor-testbed/combos/`.

**Proving R.** The auxiliary problem max tr(F_ν X) over the same rows without the trace row is
finite once both constraints are in. Its dual z, padded with z_ν = 0 and passed as
`--trace-dual`, makes the certifier prove tr(F_ν X) <= r_proven. The aux rows differ from the
main rows only in c, and c enters only through K. So a dual at a smaller τ is a valid trace dual
at every larger τ, with a smaller r_proven. The τ = 0.01 dual proves R for τ = 0.03, 0.3 and 3
in the table above. The files carry c_ν = 1e8, and the certifier refuses any trace dual that
does not prove r_proven <= c_ν. Every certificate here is also R-free (y_ν = 0, no correction),
so it holds without the trace row at all. The proven R is the statement that the set is bounded.

## Resolution check

The square's pixel count comes from rounding its side to the grid. So refining the grid also
changes the design area by a few percent, and the ceiling is sensitive to area. A square
centered on the waveguide axis has an odd number of pixel rows. The effective sides of the
2/3 λ square are:

| Grid | Pixels | Side (rows × cols, λ) | Area (λ²) | τ = 0.1 ceiling | τ = 1 ceiling |
|---|---:|---|---:|---:|---:|
| λ/20 | 169 | 0.650 × 0.650 | 0.4225 | **0.99671742** (89 it.) | **0.99425382** (62 it.) |
| λ/30 | 380 | 0.633 × 0.667 | 0.4222 | **0.99671685** (62) | **0.99357895** (70) |
| λ/40, side 0.63 | 625 | 0.625 × 0.625 | 0.3906 | **0.99582496** (74) | |
| λ/40, side 2/3 | 729 | 0.675 × 0.675 | 0.4556 | **0.99712679** (97) | **0.99447450** (68) |
| λ/60 | 1,560 | 0.650 × 0.667 | 0.4333 | **0.99629845** (84, mirror-reduced) | **0.99303377** (79, mirror-reduced) |

The λ/40 τ = 1 and side-0.63 rows and both λ/60 rows were solved with the adaptive step rules
("The λ/60 crawl and its fix"). Under the old rule the side-0.63 and λ/40 τ = 1 runs stopped
unconverged at 200 iterations, with certificates of 0.99727440 and 0.99452305.

- **The 2× pair λ/30 → λ/60 moves the ceiling by −4.2e-4 at τ = 0.1 and −5.5e-4 at τ = 1.** The
  λ/60 square has 2.6% more area, which on its own would raise the ceiling, so the grid effect is
  at least that large. The floor ceilings are converged to about 5e-4 to 1e-3.
- **At equal area, the 1.5× pair λ/20 → λ/30 moves the ceiling by −5.7e-7 at τ = 0.1 and −6.7e-4
  at τ = 1.** λ/20 and λ/30 have the same area to 0.07%. The τ = 0.1 agreement alone would
  overstate convergence.
- **The 2× pair λ/20 → λ/40 brackets.** λ/40 allows 25 or 27 rows against λ/20's 13 (26 would be
  needed). Interpolated linearly in the side, the two λ/40 squares give 0.99648 at λ/20's side
  of 0.65, against 0.99672 at λ/20: −2.4e-4 for the 2× refinement.
- For scale: in the published 1/3 λ square, λ/60 → λ/120 moved the purity-only bound by 0.004
  (docs/g5a-stanford-scaling.md), at equal area (20 and 40 rows).
- Designs against the grid: the best λ/60 floor designs (0.99264 at τ = 0.1, 0.99044 at τ = 1)
  sit 0.0008 and 0.0017 below the best λ/30 designs, each evaluated by a forward solve on its
  own grid.

## The λ/60 crawl and its fix

With a fixed centering exponent (σ = (μ_aff/μ)³), `ipm/sdpa_ipm.py` on the 1,560 px floor
instance (τ = 0.1, n = 3,121, m = 4,682) reached primal and dual feasibility by iteration 48.
After that, both step lengths stayed at 0.005–0.08 for 150 iterations. The run ended at 200
iterations with gap 0.115 (primal 0.9423, dual 1.0569, tr X = 644). A start at x0 = 1 stalled at
the same point. The 400 px λ/60 case crawled the same way but finished: 207 iterations against
62 at λ/30.

Mechanism, confirmed with `--centrality` (`research/modeconv/ipm_variants.py`, 400 px): the
eigenvalues of X^½ S X^½ / μ spread from about 0.01 to 300 by iteration 45 and stayed there. A
centered iterate keeps them near 1. So the iterates left the central path, and the Mehrotra
steps could not bring them back.

**The fix is SDPT3's step rules,** now the only path in `ipm/sdpa_ipm.py` and
`ipm/block_ipm.py` (`centering`, `step_fraction`):

- the centering exponent is 1 after a short predictor step (min(ap, ad) < 1/√3), and
  max(1, 3 min(ap, ad)²) otherwise, capped at 3 once μ <= 1e-6;
- the fraction of the step to the boundary is 0.9 + 0.09 min(ap, ad) of the previous
  iteration, in place of a fixed 0.95.

After a short step, the solver centers more and steps more cautiously; after long steps it
behaves as before.

| Case | Old rule | Exponent rule only | Both rules |
|---|---:|---:|---:|
| 400 px, λ/60, τ = 0.1 | 207 | 87 | **61** (same 0.9770677472) |
| 2/3 λ, λ/40 side 0.63, τ = 0.1 | 200, unconverged | | **67** |
| 1 λ, λ/20, τ = 0.1, M = 100 | 300 | | **67** (same 0.99951025) |
| 1 λ, λ/30, τ = 1, M = 100 | 300, unconverged | | **75** |
| 2/3 λ, λ/40 side 2/3, τ = 1 | 200, unconverged | | **68** |
| 2/3 λ, λ/60 (1,560 px), τ = 0.1 / 1 | 200, unconverged / not run | | **84 / 79** |

The two earlier variants (pure centering after a short step, dropping the corrector after a
short affine step) helped at 400 px (about 150 iterations) but broke 1,560 px, because they fired
in the first iterations. They are removed. Centrality still spreads to about 190 at times under
the new rules, but the steps stay at 0.6–1.0, so the iteration recovers.

With the mirror split, the 1,560 px solves take 1.7–1.9 s per iteration on 32 threads of a
c8a.16xlarge: 2.4–2.7 minutes per solve. `./check.sh` passes 11 of 11 with the new default.
`runs/20261103T234500Z-desktop-modeconv-ipm-variants`,
`runs/20261104T000000Z-c8a.16xlarge-modeconv-crawl-fix`.

## A third family at 1 λ: high-Q resonances, and the stored-energy cap

At 1 λ the two constraints are not enough. The 1 λ square at λ/30 (930 px, n = 1,861, τ = 0.1)
diverges. Primal infeasibility grows from 1.8 to 5,810 after iteration 60, and tr X reaches
9.7e8. The top eigenvectors of the runaway X (`research/modeconv/stall_direction.py`) have:

- eigenvalue 1.7e8;
- α² = 1e-9 (no excitation);
- output power 3e-10 (no output);
- net phase residual Σ Im(conj(y_i) z_i) = 1.1e-5 (lossless on aggregate).

The same divergence appears at λ/20 (441 px): the solve stalls at 65 iterations with
tr X = 7.2e10. The certifier output on that run (1.588, with a correction) uses the file's
placeholder R, so it is not a bound.

**Why: at α = 0 the relaxation only sees per-pixel complex conditions.** With no excitation the
problem is invariant under a global phase, so the recession cone is effectively circular. It sees:

- the complex disk Re(conj(y_i) z_i) >= |y_i|²;
- the phase equality;
- zero output.

Summed over pixels, the phase equalities force Σ Im(conj(y) z) = 0, so the polarization radiates
nothing. A large square has many sources that barely radiate (high-order multipoles), and its
strong reactive response can satisfy the disk constraint along them. Physically, that is a
high-Q resonance.

**Do real designs reach that much polarization per unit output?** If they do, the relaxation
family has physical counterparts, and a valid constraint must keep those designs. `research/modeconv/stored_energy.py` maximizes
S(θ) = ‖y‖² / ‖z_t‖² over real designs with T >= 0.1. S is the trace of the normalized SDP point,
less α².

| Square at λ/20 | Largest S found | Relaxation |
|---|---:|---|
| 2/3 λ (169 px) | 43 (4 starts, 1 s each) | bounded, R proven 1,968 |
| 1 λ (441 px) | 13,733 (4 starts), then **94,765** from one longer run, still rising | unbounded (tr X to 7e10) |

Real designs in the 1 λ square reach large S while passing 10% of the light, and S kept growing
in every longer run. That is an observation, not a proof that S is unbounded: on a fixed binary
grid there are finitely many patterns, and for continuous θ a uniformly nonsingular system gives a
finite maximum. Observed growth, an exact relaxation recession direction and numerical divergence
are different mechanisms, and which one is present at 1 λ is not established.
`runs/20261103T220000Z-desktop-modeconv-stored-energy`.

**The certified ceilings use a stated design class.** Add ‖y‖² <= M ‖z_t‖², a cap on
polarization norm per unit weighted output. With the output normalized, it is the linear row
tr(E_y X) <= M (`builder/modeconv_floor.py --cap M`). S behaves like a quality factor, but it is
not stored electromagnetic energy over transmitted power: relating it to Q or response time
needs the energy normalization, magnetic energy and the flux definition, which we have not
derived. The cap bounds tr X directly,
by M plus the floor's K.

The best purity designs store little energy, so a modest M keeps them all:

| Designs | S of the best purity designs |
|---|---:|
| 1 λ, λ/20, τ = 0.1 (purity 0.9988–0.9989) | 11–40 |
| 1 λ, λ/20, τ = 1 | 0.8–9 |
| 1 λ, λ/60, τ = 0.1 (0.99855, 0.99867; binary 0.99636) | 50, 117; binary 35 |
| 1 λ, λ/60, τ = 1 (0.99349) | 4.7 |
| 1 λ, λ/60, no floor (0.99871, T = 0.04) | 160 |

M = 1,000 contains every design found, at every grid, with at least 6× margin.

**The capped ceiling depends on M.** The relaxation spends the whole budget: tr X reaches M at
the optimum. The ceiling therefore rises with M:

Certified purity ceilings for the 1 λ square with the phase equality, the floor and the cap.
All are R-free. The trace bound is proven for the λ/20 rows by one aux dual (τ = 0.1, M = 1e4,
valid for every smaller M and larger τ), and for the λ/30 rows by one at τ = 0.1, M = 1,000
(R = 367 to 3,603):

| Grid | τ | M = 100 | M = 1,000 | M = 1e4 | M = 1e5 |
|---|---:|---:|---:|---:|---:|
| λ/20 (441 px) | 0.1 | **0.99951025** (R 1,412) | **0.99957198** (R 4,418) | **0.99965392** (R 34,483) | **0.99993764** (dual at stop; relaxation >= 0.99972) |
| λ/20 | 1 | **0.99947855** (R 1,092) | **0.99955987** (R 4,099) | **0.99964622** (R 34,164) | |
| λ/30 (930 px) | 0.1 | **0.99943964** | **0.99952783** | | |
| λ/30 | 1 | **0.99932348** (75 it.; the old rule stopped at 300 with 0.99942456) | **0.99950235** | | |
| λ/60 (3,660 px) | 0.1 | | **0.99955531** (158 it., mirror-reduced; R-free, trace bound not proven at this size) | | |

Gaps to the best real designs in the class (all have S well below M):

| Grid, τ | Best grayscale design (S) | Ceiling at M = 100 | Gap | Ceiling at M = 1,000 | Gap |
|---|---:|---:|---:|---:|---:|
| λ/20, 0.1 | 0.99892 (40) | 0.99951 | 0.00059 | 0.99957 | 0.00065 |
| λ/20, 1 | 0.99867 (8.8) | 0.99948 | 0.00081 | 0.99956 | 0.00089 |
| λ/60, 0.1 | 0.99867 (117) | (outside M = 100) | | 0.99956 | 0.00089 |

Best binary designs: λ/20 τ = 0.1, 0.99163 (S 6.5); τ = 1, 0.98242 (S 2.9); λ/60 τ = 0.1, 0.99636 (S 35).

- **The ceilings are within 0.06–0.09% of real designs.** This is the tightest gap in this
  work: the 1 λ square is large enough that designs nearly reach the class ceiling.
- **M matters at the 1e-4 level between 100 and 1e4.** M = 1e5 lets the relaxation reach
  0.99994. At these sizes the floor matters less than the cap: τ = 1 is only 8e-6 to 3e-5 below
  τ = 0.1.
- **Resolution, λ/20 → λ/30 → λ/60 at τ = 0.1, M = 1,000:** 0.99957198, 0.99952783, 0.99955531.
  The square's area also changes: 1.05², 1.033 × 1.0 and 1.017 × 1.0 λ². So across a 3×
  refinement, the capped ceiling stays within 4.4e-5. That includes the λ/30 → λ/60 2× pair,
  which moves by +2.7e-5 even though the λ/60 square is 1.6% smaller. At M = 100,
  λ/20 → λ/30 moves by −7.1e-5.
- **3,660 px, the published grid at 9× the area:** the mirror-reduced solve (blocks 3,721 and
  3,600) converged in 158 iterations, 28 minutes on 28 threads of a c8a.16xlarge. The
  certificate on the full 6.2 GB file proves λ_min >= 7.35e-10 against an ε shift of 1e-9.
  The proof slack there is 2.65e-10, a margin of 2.8×, so the double-double witness becomes
  necessary past this size (see the Solver section). The best design in the class, 0.99867
  (S 117), is 0.00089 below the ceiling.
  `runs/20261103T223000Z-c8a.16xlarge-modeconv-cap/g1f-60-d3-t0.1-M1000`.

So the 1 λ ceiling holds for a stated class: designs that pass at least τ of the straight
waveguide's output and store at most M times their output power in polarization. Strongly
resonant designs fall outside it, and their stored energy has no bound we can prove.

## Can a sampled-frequency objective replace the cap? Not in this lifted form

The hope was that requiring performance over a band of frequencies would exclude high-Q designs
by physics, since a resonance only works in a narrow band. The lifted formulation below cannot do
it, and the reason is structural. This is a statement about finitely many sampled frequencies in
this relaxation; it does not show that a continuous-band requirement, or a different
formulation, cannot bound the problem.

**The formulation** (`research/modeconv/broadband.py`). One design θ is shared by K frequencies.
Each frequency f has its own polarization and field x_f = (u_f, v_f, α_f), normalized to unit
output at f, with that frequency's physics rows, phase equalities, normalization and floor.
Every pair of frequencies f < g is tied, per pixel, by the shared θ:
y_f,i z_g,i − y_g,i z_f,i = 0 and y_f,i conj(z_g,i) − z_f,i conj(y_g,i) = 0, real and imaginary
parts, because y_f,i = θ_i z_f,i at every frequency. A real design satisfies them to 6e-17. The
objective is band-averaged purity.

**Why it cannot work.** The cross-frequency rows touch only the off-diagonal blocks X_fg. Take a
single-frequency recession direction D_ff at one frequency, place it in that diagonal block, and
put zeros everywhere else. That direction satisfies every row of the joint problem: its own
block's rows by construction, and the coupling rows because it has no off-diagonal part. It also
leaves every frequency's output, purity and floor unchanged, since D_ff has no excitation and no
output. So the joint relaxation keeps the whole recession family. The same holds for any
condition written through outputs, such as a worst-case objective or a per-frequency purity
floor. The physics agrees: a near-bound mode couples weakly to the guide, so it stores large
energy at one frequency without spoiling the scattering at that frequency or any other.

**Falsifier, run.** 1 λ square at λ/10 (121 px), K = 2 (λ and λ/1.02), τ = 0.1, no cap: the
solve stalls at 60 iterations with tr X = 5.5e9 and 7.5e9 in the two frequency blocks. The top
eigenvector of X lies 100% in one block, with α² = 2e-20. That is exactly a single-frequency
recession direction in one block. A K = 3 run did not fit the 2-minute desktop limit and was
not run elsewhere; the argument above covers any K.

**Control, certified.** Where the single-frequency set is bounded, the joint formulation behaves:
on the 2/3 λ square at λ/20 (169 px), K = 2, τ = 0.1, the solve converges in 59 iterations with
block traces 81 and 32. Both checkers certify a band-averaged purity ceiling of **0.99613675**
over λ and λ/1.02, R-free with no correction. The single-frequency certificate on the same grid
is 0.99671742, so asking for two frequencies lowers the ceiling by 5.8e-4.

**Recommendation.** Keep the cap, and describe it as what it is: a cap on polarization norm per
unit of weighted output. It behaves like a cap on response time (Q), but that link is not
derived. In this relaxation only a condition on the polarization itself can cut these
directions, because they have no excitation and no output. Broadband objectives are still worth using where
the problem is bounded: they tighten the ceiling, as the control shows.
`runs/20261104T001500Z-desktop-modeconv-broadband`.

## Solver: what carried over from the emitter work

- **Structured interior point: carried.** `ipm/sdpa_ipm.py` now takes constraints that live in
  two rows, as sums of two row terms. The phase equality is one: it lives in the Re and Im rows
  of its pixel. The Schur matrix comes from the same four GEMMs over terms, folded onto
  constraints. Against a dense reference the operators match to 8e-16
  (`research/modeconv/check_floor_rows.py`). The SDPA reader now uses numpy's C parser
  (identical parse, about 40 GB less memory at 3,660 px). Where the relaxation is bounded, the
  method converges where solver-rs and cuLoRADS stalled. Their 1,560 px stalls in
  docs/g5a-stanford-scaling.md were on the purity-only problem, which has no strictly feasible
  dual, so the formulation explains them.
- **Mirror symmetry: carries, through the relaxation.** A converting design is not
  mirror-symmetric, but the problem is, to 1e-15 at 1,560 px and 2e-14 at 3,660 px
  (`research/modeconv/mirror_check.py`). Purity does not see the sign flip of the odd mode, so
  the relaxation's optimum can be taken invariant, and X splits into even and odd blocks.
  The 400 px G1 square is not centered on the grid, so it does not apply there.
  `research/modeconv/mirror_solve.py` sums each mirror pair of constraints into one multiplier,
  solves the two-block problem with `ipm/block_ipm.py`, and expands y back. The certificate is
  checked on the full file. On the 2/3 λ square at λ/30 the reduced iterates match the full
  solver to 1e-12, and the expanded dual certifies 0.99671685089818 (full solver
  0.99671685090412). At 1,560 px the blocks are 1,601 and 1,520, and the Schur step costs
  0.5 s per iteration against 4.6 s for the full solver (desktop, 16 threads). After the
  Schur step, the step-length eigenvalue solve dominated; a Lanczos threshold fixes that.
- **FFT products: carry in principle.** G_design is 31% away from translation-invariant.
  The free-space part is exactly Toeplitz (3e-15), and the waveguide correction has numerical
  rank 77 at 400 px and 87 at 1,560 px (1e-14 of ‖G‖). That is the "Toeplitz plus low rank"
  shape the emitter's FFT products use (`research/modeconv/toeplitz_check.py`). Not
  implemented: iteration count bounds the CPU route here.
- **GPU, TF32, dual-stall stopping: not used.** These runs were CPU only. The iteration count
  is the bottleneck.
- **Double-double witness: not needed yet, needed next.** The binary64 proof slack in SDPA file
  mode is 2.5e-11 at n = 761, 6.4e-11 at n = 3,121 and 2.65e-10 at n = 7,321. Against an
  ε shift of 1e-9 those leave margins of 40×, 15× and 2.8×. A larger ε costs about ε·tr X* in
  purity (tr X* <= M + K, so 1e-6 at M = 1,000 for ε = 1e-9). Past n ≈ 10k, the SDPA-mode
  certifier needs the double-double witness of docs/certifier-sharpening.md, or a larger ε.

## Second checker

`research/modeconv/second_check.sh` rebuilds each instance on the desktop and proves the stored y with
both `certifier/` and `verify2/`. All ten agree to the last digit, all with no correction:

- 2/3 λ at λ/30: τ = 0.01, 0.1 and 1.
- 1/3 λ at λ/60 (400 px): τ = 0.1.
- 1 λ at λ/20: τ = 0.1 with M = 100 and 1,000; τ = 1 with M = 1,000.
- 1 λ at λ/30: τ = 0.1 with M = 100 and 1,000; τ = 1 with M = 1,000.

A second batch, run on the pod after the step-rule fix, also agrees to the last digit for all
five cases (`runs/20261104T000000Z-c8a.16xlarge-modeconv-crawl-fix/check/summary.jsonl`):

- 2/3 λ at λ/60: τ = 0.1 and τ = 1.
- 2/3 λ at λ/40: side 2/3 with τ = 1, and side 0.63 with τ = 0.1.
- 1 λ at λ/30: τ = 1 with M = 100.

`runs/20261103T230000Z-desktop-modeconv-second-check/summary.jsonl`.

The 3,660 px certificate is checked on a c8a.16xlarge (0.26 h, $0.91). A fresh rebuild in the same
pip environment with 4 BLAS threads reproduced the certified file byte for byte (sha256 4d8b5c6b…,
6.2 GB, build 3 min 24 s). Both checkers certify 0.9995553111988851 on it with no correction:
`certifier/` in 6 min 31 s, `verify2/` in 2 min 48 s using 32.6 GB of memory.
`runs/20261103T234000Z-c8a.16xlarge-modeconv-second-check-3660`.

## Check script

`./check.sh` has a fifth lane, `modeconv`. It builds the 2/3 λ square at λ/20 with the phase
equalities and τ = 0.1, solves it with `ipm/sdpa_ipm.py` (x0 = 100), solves the aux problem in
memory, and certifies with `--trace-dual`. `check/expect.py --trace-verified` then requires
`certified`, no correction, `r_free`, a verified trace bound, and 0.9967174244 within 1e-8. The
lane takes 11 s alone and 47 s inside the full check. The full check passed 11 of 11 in 159 s
on a loaded desktop.

## Reproduce

    # one certified case, end to end (desktop for n <= ~800; pods above)
    research/modeconv/floor_case.sh OUT NAME 30 2/3 0.1 1e-9
    # reuse an aux dual from a smaller tau of the same case
    AUX_Z=OUT/NAME/z_main.npy research/modeconv/floor_case.sh OUT NAME2 30 2/3 1 1e-9
    # mirror-reduced main solve; certify the written y on the full file
    research/modeconv/mirror_solve.py --n 60 --d-size 2/3 --tau 0.1 --kind main --out RUN
    # designs under a floor
    research/modeconv/floor_design.py --case 30x48-d2 --tau 0.1 --seed 1 --binarize --out D.txt

## Files and spend

- `builder/modeconv_floor.py`: floor, phase and cap rows, `build`, in-memory `solve-aux`.
- `ipm/sdpa_ipm.py`: two-term rows, C-parser reader.
- `ipm/block_ipm.py`: multi-block structured IPM; centering and corrector options.
- `research/modeconv/`: `floor_case.sh`, `mirror_solve.py`, `floor_design.py`, `pod.sh`,
  `stored_energy.py`, and the diagnostics `near_blocker.py`, `transmission.py`, `push_purity.py`, `check_floor_rows.py`,
  `stall_direction.py`, `mirror_check.py`, `toeplitz_check.py`, `ipm_variants.py`.
- Runs:
  - `runs/20261103T150000Z-desktop-modeconv-near-blocker`
  - `runs/20261103T151500Z-desktop-modeconv-floor-testbed` (λ/30 sweep, 400 px, the four
    combinations)
  - `runs/20261103T153500Z-c8a.16xlarge-modeconv-floor` (1,560 px solve, designs at λ/60 and
    λ/30, variants, the 1 λ stall)
  - `runs/20261103T213500Z-c8a.8xlarge-modeconv-floor-res` (λ/20 and λ/40 resolution cases, 1 λ at λ/20)
  - `runs/20261103T220000Z-desktop-modeconv-stored-energy` (S of real designs, 2/3 λ against 1 λ)
  - `runs/20261103T221500Z-desktop-modeconv-cap` (first capped 1 λ certificates, λ/20 designs with S)
  - `runs/20261103T223000Z-c8a.16xlarge-modeconv-cap` (λ/20 and λ/30 cap sweeps with trace proofs,
    3,660 px)
  - `runs/20261103T230000Z-desktop-modeconv-second-check` and
    `runs/20261103T234000Z-c8a.16xlarge-modeconv-second-check-3660` (verify2)
  - `runs/20261103T234500Z-desktop-modeconv-ipm-variants` and
    `runs/20261104T000000Z-c8a.16xlarge-modeconv-crawl-fix` (step-rule fix, 1,560 px, second checks)
- Instance files are not kept. They rebuild from the commands above, and each run's
  `inst/*.json` holds the sha256 of the file it certified. The bytes depend on the Python
  environment: pod pip numpy against the desktop's pinned nix shell.
- Pods, all c8a CPU: 0.86 h $2.97 (floor runs), 0.29 h $0.51 (resolution), 0.65 h $2.25 (1 λ
  cap runs), 0.26 h $0.91 (3,660 px verify2), 0.25 h $0.85 (step-rule fix and 1,560 px); $7.49 in
  all. The ledger is at $180.77 including other sessions, a little over the $180 line, which Ian
  allowed for CPU work. No GPU.
