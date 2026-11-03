# Mode converter past 400 pixels: no trace bound for purity, and the floor formulation

2026-11-03. Instances from `builder/modeconv_floor.py`, solves by `ipm/sdpa_ipm.py` (and the
mirror-reduced `ipm/block_ipm.py`), certificates by `certifier/bin/certify` in SDPA file mode.
Every bound below is certified, R-free (trace multiplier 0, no correction), with its trace bound
proven by `--trace-dual` (`trace_bound.status = verified`), unless a row says otherwise. Background:
`docs/g5a-stanford-scaling.md` (the 1,560 and 3,660 px squares and their designs).

## Results first

**The paper's relaxation, with or without the phase equality, cannot certify a purity ceiling
below 1 for the 2/3 λ and 1 λ squares.** Every solve stalls with tr X running to 1e6–1e8, and
the runaway directions have no output. Given such a direction, no trace bound R exists and every
dual-feasible matrix is singular, so neither certifier route can work (proof in "Why the purity
relaxation has no trace bound"). The best designs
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
- **Resolution:** λ/20 and λ/30 squares have equal area. Their ceilings differ by 5.7e-7 at
  τ = 0.1 and by 6.7e-4 at τ = 1 ("Resolution check"). An equal-area 2× pair does not exist on
  these grids, so the floor ceilings are resolution-checked to about 1e-3.

**Where it stops.**
- **1,560 px (2/3 λ at λ/60): not certified.** The relaxation is bounded there: tr X stays at
  644. But the interior-point method loses centrality and crawls. After 200 iterations the
  primal sits at 0.9423 and the dual at 1.0569. A certificate at that point (1.0569) is above
  the trivial ceiling and worthless ("The λ/60 crawl"). The crawl already appears in some λ/40
  instances. The fix belongs in the interior-point iteration.
- **3,660 px (1 λ): not certified, and not certifiable with these two constraints.** A third
  family of unbounded directions survives both of them. It is unexcited, has no output, and is
  lossless on aggregate ("A third family at 1 λ").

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
| λ/40, side 0.63 | 625 | 0.625 × 0.625 | 0.3906 | **0.99727440** (200, not converged: relaxation in [0.99342, 0.99727]) | |
| λ/40, side 2/3 | 729 | 0.675 × 0.675 | 0.4556 | **0.99712679** (97) | **0.99452305** (200, not converged: relaxation in [0.99419, 0.99453]) |
| λ/60 | 1,560 | 0.650 × 0.667 | 0.4333 | not certified (crawl, 200) | not run |

- **At equal area, 1.5× refinement moves the ceiling by 5.7e-7 at τ = 0.1 and by 6.7e-4 at
  τ = 1.** λ/20 and λ/30 have the same area to 0.07%. Both moves are downward, as in the
  published 1/3 λ square. So the floor ceilings are grid-converged to about 1e-3. The τ = 0.1
  agreement alone would overstate that.
- **The 2× pair, λ/20 against λ/40, cannot be made at equal area.** λ/40 allows 25 or 27 rows
  against λ/20's 13 (26 would be needed). The 27-row square has 8% more area and a ceiling
  4.1e-4 higher. The 25-row square crawled like the λ/60 case, so the bracket did not close.
- For scale: in the published 1/3 λ square, λ/60 → λ/120 moved the purity-only bound by 0.004
  (docs/g5a-stanford-scaling.md), at equal area (20 and 40 rows).
- Designs against the grid: the best λ/60 floor designs (0.99264 at τ = 0.1, 0.99044 at τ = 1)
  sit 0.0008 and 0.0017 below the best λ/30 designs, each evaluated by a forward solve on its
  own grid. The λ/60 square has 2.6% more area.

## The λ/60 crawl (1,560 px)

`ipm/sdpa_ipm.py` on the 1,560 px floor instance (τ = 0.1, n = 3,121, m = 4,682): primal and
dual are feasible by iteration 48. After that, both step lengths stay at 0.005–0.08 for 150
iterations, and the run ends at 200 iterations with gap 0.115 (primal 0.9423, dual 1.0569,
tr X = 644). A start at x0 = 1 stalls at the same point. The 400 px λ/60 case crawls the same
way but finishes: 207 iterations against 62 at λ/30.

Mechanism, confirmed with `--centrality` (`research/modeconv/ipm_variants.py`, 400 px): the
eigenvalues of X^½ S X^½ / μ spread from about 0.01 to 300 by iteration 45 and stay there. A
centered iterate keeps them near 1. So the iterates leave the central path, and the Mehrotra
steps cannot bring them back.

Variants on 400 px λ/60 (`ipm/block_ipm.py`):

| Variant | Iterations | Result |
|---|---:|---|
| base (as `sdpa_ipm.py`) | 207 | 0.9770677472 |
| pure centering step after a step below 0.1 | 159 | 0.9770677472 |
| no second-order corrector after an affine step below 0.1 | 152 | 0.9770677472 |

Neither variant rescues 1,560 px. Both trigger in the first iterations there, where the first
steps are already short, and the iterates never reach feasibility. The open options are a
neighborhood-following safeguard that only starts once the iterates are feasible, the NT
direction, and Gondzio centrality correctors. The 400 px case is the fast test (about 75 s on 8
threads).

## A third family at 1 λ

At 1 λ the two constraints are not enough. The 1 λ square at λ/30 (930 px, n = 1,861, τ = 0.1)
diverges. Primal infeasibility grows from 1.8 to 5,810 after iteration 60, and tr X reaches
9.7e8. The top eigenvectors of the runaway X (`research/modeconv/stall_direction.py`) have:

- eigenvalue 1.7e8;
- α² = 1e-9 (no excitation);
- output power 3e-10 (no output);
- net phase residual Σ Im(conj(y_i) z_i) = 1.1e-5 (lossless on aggregate).

So the relaxation holds a polarization with no source and no output, balanced pixel by pixel
on average. Physically that would be a bound mode of the lossless structure. In the relaxation
it can be a mixture of nonradiating sources.

The floor cannot remove it, because it lives at α = 0. A further valid constraint is needed. The
candidates are:

- products of pixel constraints (a second Lasserre or RLT level, expensive);
- a stored-energy cap ‖y‖² <= M α². It is a modeling choice: it restricts the design class to
  resonances below a given Q. That is a defensible engineering class, and it changes the
  question again.

The same divergence appears at λ/20 (441 px, n = 883): the solve stalls at 65 iterations, with
tr X = 7.2e10 and primal infeasibility growing to 474. So the family comes with the square's
size and appears on both grids. The certifier output on that run (1.588, with a correction) uses the
file's placeholder R, so it is not a bound.
`runs/20261103T213500Z-c8a.8xlarge-modeconv-floor-res/g1f-20-d3-t0.1`.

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
- **Double-double witness: not needed.** The binary64 proof slack in SDPA file mode is
  2.5e-11 at n = 761 and 6.4e-11 at n = 3,121 (sparse LLT path, 33 s). Against an ε shift of
  1e-9 that leaves margins of 40× and 15×. The ε shift costs about ε·tr X* < 1e-6 in purity.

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

- `builder/modeconv_floor.py`: floor and phase rows, `build`, in-memory `solve-aux`.
- `ipm/sdpa_ipm.py`: two-term rows, C-parser reader.
- `ipm/block_ipm.py`: multi-block structured IPM; centering and corrector options.
- `research/modeconv/`: `floor_case.sh`, `mirror_solve.py`, `floor_design.py`, `pod.sh`, and
  the diagnostics `near_blocker.py`, `transmission.py`, `push_purity.py`, `check_floor_rows.py`,
  `stall_direction.py`, `mirror_check.py`, `toeplitz_check.py`, `ipm_variants.py`.
- Runs:
  - `runs/20261103T150000Z-desktop-modeconv-near-blocker`
  - `runs/20261103T151500Z-desktop-modeconv-floor-testbed` (λ/30 sweep, 400 px, the four
    combinations)
  - `runs/20261103T153500Z-c8a.16xlarge-modeconv-floor` (1,560 px solve, designs at λ/60 and
    λ/30, variants, the 1 λ stall)
  - `runs/20261103T213500Z-c8a.8xlarge-modeconv-floor-res` (λ/20 and λ/40 resolution cases, 1 λ at λ/20)
- Instance files are not kept. They rebuild from the commands above, and each run's
  `inst/*.json` holds the sha256 of the file it certified. The bytes depend on the Python
  environment: pod pip numpy against the desktop's pinned nix shell.
- Pods: c8a.16xlarge 0.86 h $2.97, c8a.8xlarge 0.29 h $0.51; $3.49 in all, ledger $171.67. No GPU.
