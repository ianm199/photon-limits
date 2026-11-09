# Results register

As of 2026-11-08, repository head 36e0b217. This page is the one source of truth for which numbers
are real. Many numbers changed within hours on 2026-11-07/08 and were corrected in place across
docs. Quote a number from this page and from nowhere else. Where this page and another doc
disagree, section 3 says which one is stale.

The first compile of this page recomputed nothing on a pod. Its checks were all read only:

- The ledger total was summed with jq over the `type: pod` lines of `ledger.jsonl`.
- Five 3D certified values were compared with their run files (15.266431, 12.954397, 12.293893,
  14.936625, 12.650528). All agree with `research/3d/README.md` to six decimals.
- Every bundle manifest was compared with the tables in `README.md` and `bundles/README.md`.
- `verify2/results/*.jsonl` and `runs/20261108T032451Z-x3d-bundle-gate/bundle-gate.txt` were read
  for the second-checker and merged-master claims.
- Later on 2026-11-08, eleven sparse bundles through 7λ were re-recorded with a `verify2-dd`
  check (verify2 `--residual dd`) next to the merged-master certifier, and each `verify.sh` passed.
  The six through 4λ ran on the desktop; 5λ to 7λ ran their checks on the AWS pod of slot bund.
  This promoted H2, H3 and 6.5λ to CLAIM. The 7λ axis ε 1e-10 dual was bundled the same day with
  certifier checks only, because verify2 refuses it.

## Conventions

Every bound is an upper bound on a discrete instance (grid, PML, source placement) or on a
truncated model. None is a continuum bound. Every design value is the value of a real structure.
Every 2D LDOS value is on one of two instance families: `offset` (source half a cell off the axis,
the ladder and dolphindes convention) or `axis` (odd cell count, mirror symmetric). Values from
different families do not rank against each other.

Status vocabulary. Each row has exactly one.

| Status | Meaning |
|---|---|
| CLAIM | Bundled, and re-checked by two independent checkers. |
| CERTIFIED-1 | Certified by the main certifier only (`certifier/`, or `zone_certify.py` in 3D). |
| CERTIFIED-FINITE | 3D only. Certified on a truncated model. It is not a bound on the ball. |
| VALIDATED | Design side. A grid series and solver agreement back it. In the scale and cost table it means measured in a run trace or the ledger. |
| ESTIMATE | A float value, a figure reading or an extrapolation. |
| CANDIDATE | Needs a merge, a review or a rerun before it can be quoted. |
| SUPERSEDED | Replaced by a better number on the same instance. The row says by what. |
| REFUTED | A later check showed the statement false. The row says how. |

Confidence is the probability that the value and status hold as written. It is mine unless the
row cites a doc. The falsifier is the observation that would change the status.

Abbreviations. B:name is the directory `bundles/name/` (manifest.json, verify.sh), made at
589f732e unless noted. V2 is `verify2`. E34 is the continuum principal-symbol condition and
"interface" is the radial-interface condition, both in `docs/derivation-2026-11-08-enclosures.md`
and `research/3d/README.md`. BOR is the body-of-revolution FDFD solver in `research/3d/bor_design.py`.

## 1. Headline numbers

| # | Number | Status | Scope the writeup must carry |
|---|---|---|---|
| H1 | 10λ emitter bound **56.40340288924479** | CLAIM | A verified upper bound on the 160,000-pixel offset-family LDOS instance at Im χ 1e-2 (λ/40 grid, dipole 8 cells from the design edge). Fast GCD at ε 1e-7 made the dual, and y_ν was raised 1.01%. The corrected dual also certifies with no correction. Two checkers accept it. |
| H2 | 4λ tight bound **27.601784** (27.60178390307106) | CLAIM | The tight completion interior point bound on the 25,600-pixel offset instance at Im χ 1e-2. Two checkers accept it in bundle ldos-L4-imchi2-completion: the merged-master certifier and V2 `--residual dd` (margin 2.0e6). Fast GCD certifies 27.607937 (+0.022%) on the same instance. |
| H3 | 1λ low-loss bound **4.573305135201875** | CLAIM | The setup Princeton's paper states (Im χ 1e-4, dipole 0.2λ, λ/40). Two checkers accept the field-form dual in bundle ldos-L1-imchi4-princeton: the merged-master certifier and V2 `--residual dd` (margin 2.9e11). The dense check is the certifier again; V2 has no dense LDOS mode. A proved bracket [4.5729808, 4.5733051] on the relaxation optimum sits under it. The Fig. 2a reading of about 4.37 falls below that bracket for our reconstruction of the setup, and the cause is open. |
| H4 | Mode converter bound **0.9771** (60×96 with the per-pixel phase equality, bundle modeconv-60x96-phase, two checkers), 0.9786440515511001 (60×96, corrected formulation) and 0.9747946136319208 (120×192) | CLAIM | Corrected formulation. The 60×96 bound is for the capped problem (`r_free` false, trace bound not checked) and the 120×192 bound is R-free after a null polish. The published 0.981 is an unconverged solver output. The bound moves −0.0038 under 2× refinement, so it has not converged. |
| H5 | 3D ball bound **15.266431** | CERTIFIED-FINITE | Certified on the l ≤ 24, 128-cell, source l_max 64 spherical-wave model of the R = 0.3λ ball (χ = 10 + 0.01i, tangential dipole at 0.1λ), 4 bands, E34 imposed. It is the strongest point that passes both known continuum necessary conditions. It is not a bound on the ball. The published 8-shell value is 20.8. |
| H6 | 3D ball bound **12.954534** | CERTIFIED-FINITE | Same model family at 128 cells, l_max 24: 10 bands with tied 10° caps, E34 and interface cuts; every rung of its ladder (12.650528, 12.870512, 12.936829 at 16, 32, 64 cells; 13.055077 at l_max 48, 32 cells) passes both known continuum necessary conditions (runs/20261108-H100-cut-caps-*). Richardson radial limit about 12.960 at l_max 24; the angular step 24 → 48 is +0.185 at 32 cells. It is not a bound on the ball. |
| H7 | 3D design floor **7.00** | VALIDATED | Radiated-power enhancement at f = 1 of an axisymmetric χ = 10 design in the R = 0.3λ ball (the 6.996 mask scaled by 0.99965). BOR reads 7.000 at λ/1200 and still rising. It is a single-frequency design on a Q ≈ 80 resonance. Meep reads taller peaks, and the floor takes BOR's lower value. |
| H8 | 3D robust design floor **4.007** | VALIDATED | Worst case over f ± 1% for an axisymmetric design in the same ball. BOR gives 4.007 over a grid series. Meep with padded Blocks reads at least 4.01 over 0.99 to 1.01. |
| H9 | 7λ tight bound **43.62300273604818** (axis instance field-sym-L281, 78,961 pixels) | CLAIM | The first two-checker tight per-pixel bound past Princeton's largest, 57,600 unknowns. Completion interior point at ε 2e-8 on one H100, Im χ 1e-2, field form, no correction. Bundle ldos-L7-axis-imchi2-completion-eps2e-8: merged-master certifier (σ 6.40e-9, error bound 6.7e-13) and V2 `--residual dd` (σ 2.63e-8, error bound 6.1e-12, margin 4.3e3). Sharper single-checker numbers on the same instance: tight ε 1e-10 **43.083377** (CERTIFIED-1, bundled, V2 refuses its dual) and fast GCD 43.425382 (CERTIFIED-1). The axis family does not rank against offset values such as 43.686921 at 7λ. |

Gap, computed from the rows above: H5 over H7 is 2.18, H6 over H7 is 1.85, H5 over H8 is 3.81.
Design over bound is 7.00 / 15.266431 = 0.46.

Do not quote these as results. Each is stale, refuted or uncertified.

- 59.632340 or 67.316660 as the 10λ number (SUPERSEDED by 56.403403).
- 56.296379 ranked against 56.403403. They are different instances.
- 55.518751 at 10λ (an uncertified dual that the certifier refuses).
- 27.703616 as the best 4λ fast GCD value, and 43.623003 as the best 7λ axis value (it is the best two-checker 7λ axis value, H9; 43.083377 is sharper with one checker).
- 1172.688187 at 4λ low loss (CANDIDATE until rerun on merged master).
- Any 3D value near 16.4, 15.834 or 16.12 as "the bound". They rest on SQP multipliers that the
  Newton optimizer beat (C20).
- 14.936625 or 15.263497 as evidence of a tighter ball bound. They violate E34.
- 13.45 (withdrawn), 3.38 (refuted), and "6.98 unconfirmed" (confirmed, now 7.00).
- Voxel ball values such as 1,061.5. They are grid error.
- Princeton's 4.37 as a valid bound, and 0.981 as a converged mode converter bound.
- The spend cap as $200 or $300. The ledger total is $380.95 (2026-11-08 17:56Z).

## 2. Tables by area

### 2.1 2D LDOS emitter

Setup: arXiv 2504.10469 LDOS problem, λ/40 grid, 40L × 40L pixels, χ = 5 + i Im χ, dipole 0.2λ from
the design edge. Im χ is 1e-2 unless the row says 1e-4. Families are marked `offset` or `axis`.

Two checkers means the certifier plus one of: V2 sparse mode (`verify2/results/sparse_gate.jsonl`),
V2 `--residual dd` (`verify2/results/dd-bundles.jsonl`), or V2 SDPA mode.

| Quantity | Value | Status | Evidence | Reproduce | Conf | Falsifier |
|---|---|---|---|---|---:|---|
| 0.5λ, offset | 1.6465721695572666 | CLAIM | B:ldos-L0p5-imchi2-tight, with a verify2-dd check (margin 3.9e15); V2 sparse legacy also agrees | `bundles/ldos-L0p5-imchi2-tight/verify.sh` | 0.98 | An exact inertia count finding a negative eigenvalue of F(y) on null(L) |
| 1λ, offset | 3.810093995839194 | CLAIM | B:ldos-L1-imchi2-tight (sparse and dense), with a verify2-dd check (margin 2.2e12); V2 sparse legacy also agrees | `bundles/ldos-L1-imchi2-tight/verify.sh` | 0.98 | Same |
| 2λ, offset | 12.693390763829062 | CLAIM | B:ldos-L2-imchi2-tight, with a verify2-dd check (V2 prints 12.693390763829061, margin 2.6e7); V2 sparse legacy also agrees | `bundles/ldos-L2-imchi2-tight/verify.sh` | 0.98 | Same |
| 2.5λ, offset | 16.918908743836906 | CLAIM | B:ldos-L2p5-imchi2-sparse-ipm, with a verify2-dd check (d7e4e7d6; V2 prints 16.918908743836905, margin 9.5e7) | `bundles/ldos-L2p5-imchi2-sparse-ipm/verify.sh` | 0.97 | Same |
| 3λ tight, offset | 20.694912963058635 | CERTIFIED-1 | B:ldos-L3-imchi2-tight (dense, 3.3 GB G, tarball not built). Alternate certificate 20.694912953915214 has no surviving spec | `bundles/ldos-L3-imchi2-tight/verify.sh` (4 min, 7 GB) | 0.95 | A dense F(y) with a negative eigenvalue; V2 has no dense mode |
| 3λ fast GCD, offset | 20.68942204331695 | CERTIFIED-1 | `runs/20261103T0615Z-h100-gcdfast-L3-g-m15k1000/certs/best-m1e-4/cert.json`. Spec b67c8e2e… is gone, so no bundle (`bundles/README.md:124`) | none | 0.9 | A rebuilt spec certifying a different value |
| 4λ tight, offset | 27.60178390307106 | CLAIM | B:ldos-L4-imchi2-completion (completion IPM, one H100), re-recorded 2026-11-08 with checks certify (merged master, source 82cb6753) and verify2-dd (d7e4e7d6: σ 4.72e-8, error bound 2.33e-14, margin 2.0e6). V2 sparse legacy also agrees | `bundles/ldos-L4-imchi2-completion/verify.sh` | 0.98 | As above |
| 4λ tight dense, offset | 27.601783938664042 | CERTIFIED-1 | `runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu`. G (10.5 GB) was not kept | none | 0.9 | As above |
| 4λ fast GCD, offset | 27.607937 | CERTIFIED-1 | `HANDOFF.md:307`; `docs/constraint-selection-survey.md:206`. Cap 1,500, one hour, A10G. No bundle | none recorded | 0.9 | As above |
| 4λ fast GCD ε 1e-7 | 27.614351 | CERTIFIED-1 | `docs/week-results.md:43`; `runs/20261104T0345Z-H100-gcdfast-L4-e7-k600`. No bundle | none recorded | 0.9 | As above |
| 4λ fast GCD ε 1e-5 | 27.703616 | SUPERSEDED | By 27.614351, then 27.607937. Spec f2e10da7… is gone (`bundles/README.md:125`) | none | 0.95 | n/a |
| 5λ, offset | 35.22764478035901 | CLAIM | B:ldos-L5-imchi2-gcd, with a verify2-dd check (margin 4.0e5); V2 sparse legacy also agrees | `bundles/ldos-L5-imchi2-gcd/verify.sh` | 0.97 | As above |
| 6.5λ, offset | 48.39282063667613 | CLAIM | B:ldos-L6p5-imchi2-gcd, with a verify2-dd check (σ 1.01e-7, error bound 1.8e-13, margin 5.7e5), recorded on the bund pod 2026-11-08 | `bundles/ldos-L6p5-imchi2-gcd/verify.sh` (4 min on 16 threads) | 0.97 | As above |
| 7λ, offset, ε 1e-5 | 43.68692110280283 | CLAIM | B:ldos-L7-imchi2-gcd-eps1e-5, with a verify2-dd check (margin 8.8e3; legacy V2 margin was 137) | `bundles/ldos-L7-imchi2-gcd-eps1e-5/verify.sh` | 0.97 | As above |
| 7λ, offset, ε 1e-4 and first run | 46.332068545096441; 50.85566361276596 | SUPERSEDED | By 43.68692110280283. B:ldos-L7-imchi2-gcd-eps1e-4, B:ldos-L7-imchi2-gcd-first, each with a verify2-dd check (margins 244 and 2.0e5) | `bundles/<name>/verify.sh` | 0.97 | n/a |
| 7λ, axis, tight ε 2e-8 | 43.62300273604818 | CLAIM | H9. B:ldos-L7-axis-imchi2-completion-eps2e-8 (2026-11-08): certify (merged master, σ 6.40e-9, error 6.7e-13, no correction) and verify2-dd (σ 2.63e-8, error bound 6.1e-12, margin 4.3e3). The two-checker value; 43.425381803699864 and 43.083377448529426 are sharper single-checker values on the same instance. `runs/20261104T2132Z-H100-completion-L281m-full` | `bundles/ldos-L7-axis-imchi2-completion-eps2e-8/verify.sh` (6 min on 16 threads) | 0.97 | A negative eigenvalue of F(y) on null(L) from any exact count |
| 7λ, axis, fast GCD ε 1e-7 | 43.425381803699864 | CERTIFIED-1 | `runs/20261105T0008Z-H100-gcdfast-L281-e7-c1500-ckpt58`. Correction applied, margin 168, κ 1e11. No bundle | none recorded | 0.9 | As above |
| 7λ, axis, tight ε 1e-10 | 43.083377448529426 | CERTIFIED-1 | B:ldos-L7-axis-imchi2-completion-eps1e-10: merged master (source 82cb6753) reproduces the branch value and correction exactly (t 1.23e-7, σ 7.48e-13, error bound 6.10e-13), and the corrected y′ certifies directly. V2 `--residual dd` refuses y′: σ 3.41e-12 against a residual bound of 5.55e-11 (`runs/20261108T1706Z-c8a-bund-L281m-eps1e-10-recert`). Raising y_ν 10× or 100× more makes the certifier refuse | `bundles/ldos-L7-axis-imchi2-completion-eps1e-10/verify.sh` (3.5 min on 16 threads) | 0.9 | An exact count finding a negative eigenvalue of F(y′) on null(L); a sharper second checker deciding it |
| 10λ, offset, ε 3e-4 | 67.316660354035563 | SUPERSEDED | By 59.63 and 56.403. B:ldos-L10-imchi2-gcd-eps3e-4. V2 margin only 8 (legacy residual) | `bundles/ldos-L10-imchi2-gcd-eps3e-4/verify.sh` | 0.97 | n/a |
| 10λ, offset, ε 1e-4 | 59.632339585071165 | SUPERSEDED | By 56.40340288924479. Still a valid direct proof with no correction. B:ldos-L10-imchi2-gcd-eps1e-4; V2 margin 109 | `bundles/ldos-L10-imchi2-gcd-eps1e-4/verify.sh` | 0.98 | n/a |
| 10λ, offset, ε 1e-5 warm | 56.55681726246573 | SUPERSEDED | By 56.40340288924479. `docs/2d-10lambda-2026-11-07.md:92`. No bundle | none recorded | 0.95 | n/a |
| **10λ, offset, ε 1e-7** | **56.40340288924479** | CLAIM | B:ldos-L10-imchi2-gcd-eps1e-7 (6d87f31a). Certifier: corrected y and the corrected y′ directly (σ 4.557e-10, error 6.90e-13). V2 `--residual dd` (d7e4e7d6): certified, σ 1.89e-9, error bound 9.81e-11, margin 19.3, 757 s (`runs/20261108T130111Z-x3d-v2dd-L10`, fdf5188f). Merged master re-verifies it (`runs/20261108T032451Z-x3d-bundle-gate`) | `bundles/ldos-L10-imchi2-gcd-eps1e-7/verify.sh` (about 8 to 13 min); V2: `bash research/3d/v2dd_gate.sh` | 0.97 | A negative eigenvalue of F(y′) on null(L) from any exact count |
| 10λ, axis, fast GCD ε 1e-7 | 56.296378626336996 | CERTIFIED-1 | `runs/20261108T0500Z-H200-gcdfast-L401-e7-c600`. Correction applied. The blended tight dual (55.549856) is 1.33% lower on this instance. No bundle | none recorded | 0.9 | As above |
| 10λ, axis, tight ε 1e-10 | 55.518751 | ESTIMATE | `runs/20261108T0013Z-H200-completion-L401m-eps1e-10`. The certifier refuses this dual: one eigenvalue on null(L), −7.6e-9 in the P-metric. The solver solved the mirror-averaged instance, and the instance is not mirror symmetric (`docs/10lambda-negative-eigs-2026-11-09.md`) | none | 0.95 | n/a |
| **10λ, axis, tight dual blended with the fast-GCD dual** | **55.549856119699826** | CERTIFIED-1 | B:ldos-L10-axis-imchi2-completion-blend. y = 0.96 × (ε 1e-10 iteration-64 completion dual) + 0.04 × (the certified fast-GCD dual of the same instance); merged master certifies it with no correction (σ 1.24e-10, error 1.34e-12). 1.33% below fast GCD 56.296378626336996 and 0.056% above the uncertified 55.518751. Weights 0.05 and 0.1 certify too (55.55763239581063, 55.596513776364653); V2 `--residual dd` refuses both (residual bound above its shift). `runs/20261109T0300Z-c8a.16xlarge-negeig`, `docs/10lambda-negative-eigs-2026-11-09.md` | `bundles/ldos-L10-axis-imchi2-completion-blend/verify.sh` (1 min on 24 threads) | 0.9 | An exact count finding a negative eigenvalue of F(y) on null(L); a sharper second checker deciding it |
| Low loss 0.5λ, offset | 1.6530915137294482 | CLAIM | B:ldos-L0p5-imchi4-lowloss; V2 SDPA mode. Proved bracket [1.6530866, 1.6530915] (`docs/matched-1l-bracket.md:11`) | `bundles/ldos-L0p5-imchi4-lowloss/verify.sh` | 0.98 | As above |
| Low loss 0.5λ, G4 values | 1.653806; 1.654020 | SUPERSEDED | By 1.6530915137294482 on the G4 instance (`HANDOFF.md:169`) | n/a | 0.8 | n/a |
| Low loss 1λ, offset | 4.573305135201875 | CLAIM | B:ldos-L1-imchi4-princeton, re-recorded 2026-11-08 with checks certify (sparse), certify-dense and verify2-dd (σ 1.68e-9, error bound 5.8e-21, margin 2.9e11). V2 checks the field form only | `bundles/ldos-L1-imchi4-princeton/verify.sh` | 0.98 | As above |
| Low loss 1λ, proved lower end | 4.5729808 | CERTIFIED-1 | `docs/matched-1l-bracket.md:6-10`. An exactly repaired primal iterate proven PSD in binary64. It bounds the per-pixel Shor relaxation from below | `research/bracket/primal_bracket.py` | 0.9 | A PSD proof failing under an exact eigenvalue count |
| Low loss 1λ, ε 1e-13 | 4.5732840470 | CANDIDATE | `HANDOFF.md:311`. Underflow branch build, no bundle | none recorded | 0.85 | A merged-master rerun that differs |
| Low loss 2λ, offset | 205.11629476243178 | CERTIFIED-1 | B:ldos-L2-imchi4-lowloss (dense). Alternate certificate 205.11629456644624 has no surviving G | `bundles/ldos-L2-imchi4-lowloss/verify.sh` (47 s) | 0.95 | As above |
| Low loss 3λ, offset | 687.1631559922779 | CERTIFIED-1 | B:ldos-L3-imchi4-lowloss (dense) | `bundles/ldos-L3-imchi4-lowloss/verify.sh` (4 min, 7 GB) | 0.95 | As above |
| Low loss 4λ, axis, ε 3e-11 | 1172.6881873190742 | CANDIDATE | `docs/week-results.md:247`. Branch build 4278f5f1, proof error 5.4e-12 (the sparse assembly floor). No bundle | none recorded | 0.85 | A merged-master rerun that differs |
| Low loss 4λ, axis, ε 1e-10 | 1178.0370650768444 | SUPERSEDED | By 1172.6881873190742 | n/a | 0.9 | n/a |
| Low loss 3λ, offset, R = 1e-8, fast GCD | 696.7444210499181 | CERTIFIED-1 | `runs/20261108T1857Z-h100-gcdlow-L3-k1500/certs/best-m1e-6/cert.json`, through the correction (+0.022). Weaker than the tight 687.1631559922779 on the same instance, so it is the GCD calibration point (+1.39%), not a best value. V2 `--residual dd` refuses it (residual bound 5.5e-8 against σ 9.3e-11). `docs/gcd-calibration.md`, "Low loss at Princeton's sizes and beyond" | `gcd/lowloss_seq.sh` on a GPU pod | 0.9 | An exact count finding a negative eigenvalue of F(y′) on null(L) |
| Low loss 4λ, offset, R = 1e-8, fast GCD | 1170.0161578148466 | CERTIFIED-1 | `runs/20261108T1857Z-h100-gcdlow-L4-k1500/certs/best-m1e-6/cert.json`, through the correction (+0.063). The only certified 4λ low-loss bound on the offset family. Princeton's reading is 1,300 ± 40 | Same | 0.9 | Same |
| Low loss 5λ, offset, R = 1e-8, fast GCD | 1609.451994898406 | CERTIFIED-1 | `runs/20261108T1857Z-h100-gcdlow-L5-k1500/certs/best-m1e-6/cert.json`, no correction (σ 1.3e-11, error bound 1.5e-13). V2 `--residual dd` refuses it (9.5e-7 against 7.3e-11) | Same | 0.9 | Same |
| Low loss 6λ, offset, R = 1e-8, fast GCD | 2023.5137483872407 | CERTIFIED-1 | `runs/20261108T1857Z-h100-gcdlow-L6-k1500-chunk/certs/best-m1e-6/cert.json`, no correction (σ 6.0e-12, error bound 2.1e-13). Princeton's largest size; their reading is 2,140 ± 80 | Same | 0.9 | Same |
| Low loss 7λ, offset, R = 1e-8, fast GCD | **2395.670155382079** | CERTIFIED-1 | B:ldos-L7-imchi4-gcd, recorded on the gcdlow pod on 2026-11-08 with the certifier only (no correction; σ 3.0e-12, error bound 5.5e-13, margin 5.4). V2 `--residual dd` refuses it (residual bound 1.3e-5 against σ 9.1e-12). 78,400 pixels, 1.36× Princeton's largest published case | `bundles/ldos-L7-imchi4-gcd/verify.sh` (about 2 min) | 0.9 | Same |
| Low loss 10λ, offset, fast GCD at ε 0 and ε 1e-7 (R = 1e-8 spec) | none. GCD values 3376.615 (ε 0) and 3404.883 (ε 1e-7), uncertified | ESTIMATE | Six negative eigenvalues of F(y) on null(L): GCD optimized dolphindes' operator (PML ln R −30), and the R = 1e-8 spec operator is not passive at this loss (its passivity form has six negative eigenvalues). `docs/10lambda-negative-eigs-2026-11-09.md` | none | 0.9 | n/a |
| **Low loss 10λ, offset, PML ln R −30, fast GCD on the spec operator** | **3376.6701341388608** | CERTIFIED-1 | B:ldos-L10-imchi4-gcd-lnR30. `runs/20261109T0435Z-h100-gcdlow-L10-lnR30-warm` (`--operator spec`, PML_LNR −30, warm start, 2,400 s on one H100); final field at y_m margin 1e-4, no correction, σ 3.12e-12, error 8.9e-13. 160,000 pixels, 2.78× Princeton's largest published case. `docs/10lambda-negative-eigs-2026-11-09.md` | `bundles/ldos-L10-imchi4-gcd-lnR30/verify.sh` (about 2 min on 60 threads) | 0.9 | An exact count finding a negative eigenvalue of F(y) on null(L) |
| Low loss 3λ, offset, PML ln R −30, fast GCD | 695.6814086976296 | CERTIFIED-1 | B:ldos-L3-imchi4-gcd-lnR30. `runs/20261109T1245Z-h100-gcdlow-L3-lnR30-k1500/certs/best-m1e-6/cert.json` (`--operator spec`, 602 s on one H100), no correction (σ 1.9e-13, error bound 2.7e-14). −0.15% from the R = 1e-8 value 696.7444. V2 `--residual dd` refuses it (residual bound 3.2e-9 against σ 1.3e-12). `docs/gcd-calibration.md`, "Low loss on the ln R −30 spec" | `bundles/ldos-L3-imchi4-gcd-lnR30/verify.sh` (21 s on 16 threads) | 0.9 | An exact count finding a negative eigenvalue of F(y′) on null(L) |
| Low loss 4λ, offset, PML ln R −30, fast GCD | 1167.924622123379 | CERTIFIED-1 | B:ldos-L4-imchi4-gcd-lnR30. `runs/20261109T1245Z-h100-gcdlow-L4-lnR30-k1500/certs/best-m1e-6/cert.json` (1,512 s), no correction (σ 1.9e-13, error bound 1.7e-13). −0.18% from the R = 1e-8 value 1170.0162. V2 `--residual dd` refuses it (residual bound 1.9e-7 against σ 8.8e-13) | `bundles/ldos-L4-imchi4-gcd-lnR30/verify.sh` (36 s) | 0.9 | Same |
| Low loss 5λ, offset, PML ln R −30, fast GCD | 1610.4143785681406 | CERTIFIED-1 | B:ldos-L5-imchi4-gcd-lnR30. `runs/20261109T1245Z-h100-gcdlow-L5-lnR30-k1500/certs/final-m1e-6/cert.json` (2,116 s), through the correction (+0.00025; σ 2.0e-13, error bound 1.5e-13). The same field certifies 1610.5735 with no correction at margin 1e-4. +0.06% from the R = 1e-8 value 1609.4520. Certifier only | `bundles/ldos-L5-imchi4-gcd-lnR30/verify.sh` (31 min) | 0.9 | Same |
| Low loss 6λ, offset, PML ln R −30, fast GCD | 2019.8431036708296 | CERTIFIED-1 | B:ldos-L6-imchi4-gcd-lnR30. `runs/20261109T1245Z-h100-gcdlow-L6-lnR30-k1500/certs/final-m1e-6/cert.json` (2,447 s), no correction (σ 9.7e-14, error bound 9.5e-14). −0.18% from the R = 1e-8 value 2023.5137. Certifier only | `bundles/ldos-L6-imchi4-gcd-lnR30/verify.sh` (about 2 min) | 0.9 | Same |
| **Low loss 7λ, offset, PML ln R −30, fast GCD** | **2395.1990239306957** | CERTIFIED-1 | B:ldos-L7-imchi4-gcd-lnR30. `runs/20261109T1245Z-h100-gcdlow-L7-lnR30-k1000/certs/best-m1e-4/cert.json` (3,654 s), margin 1e-4, no correction (σ 6.2e-12, error bound 3.0e-13). −0.02% from the R = 1e-8 value 2395.6702. 78,400 pixels, 1.36× Princeton's largest published case. With the 10λ row, 3λ to 7λ and 10λ certify on one PML grading. Certifier only | `bundles/ldos-L7-imchi4-gcd-lnR30/verify.sh` (about 2 min) | 0.9 | Same |
| Design floors, Im χ 1e-2 | 1λ 3.5509, 2λ 10.503, 3λ 17.036. Verified lower bounds 3.5508835443, 10.502796339, 17.036266860. Headroom 7.30%, 20.86%, 21.48% | VALIDATED | `docs/design-floors.md:9-16`; `docs/design-lower-bounds.md:9-16`. Two scorers agree to 1e-13, and an interval proof encloses each value | `builder/design_floors.py` (see `docs/design-floors.md:97-104`) | 0.97 | A third solver disagreeing by more than 1e-6 on a saved mask |
| Design floors, Im χ 1e-4 | 1λ 3.8333, 2λ 24.366, 3λ 74.956. Headroom 19.30%, 8.42×, 9.17× | VALIDATED | Same files | Same | 0.97 | Same. The 8 to 9× gap says nothing yet about ceiling looseness (confidence 0.5 that it is optimizer weakness) |
| Fast GCD against tight | 4λ: +0.022% (27.607937). 7λ axis: GCD 0.79% above tight ε 1e-10. 10λ axis: GCD 1.34% above the blended tight bound 55.549856 | ESTIMATE | `docs/week-results.md:239-241`; `docs/10lambda-negative-eigs-2026-11-09.md` | none | 0.8 | n/a |
| Princeton Fig. 2a, Im χ 1e-4 | 0.5λ 1.66, 1λ 4.37, 2λ 235, 3λ 782, 4λ 1,300, 6λ 2,140 (largest, 57,600 unknowns) | ESTIMATE | `docs/g5b-princeton-reference.md:38-46`. Raster readings with ±1 to 6% error | none | 0.8 | A numeric table from the authors |
| Princeton 1λ reading 4.37 | 4.37 | REFUTED | For our reconstruction: the relaxation optimum lies in [4.5729808, 4.5733051] (`docs/matched-1l-bracket.md:6`), and dolphindes gives 4.5955. Four explanations stay open (instance difference, figure reading, a tighter relaxation, a figure error) | `audit/dolphindes_pixel_dual.py` | 0.85 | A stated 1λ setting under which dolphindes gives 4.37 |
| Size past the published frontier | 160,000 unknowns at Im χ 1e-2 against 57,600 at Im χ 1e-4 | ESTIMATE | `HANDOFF.md:309`: 2.78× the pixels at 100× the loss. At Im χ 1e-4 the largest certified here is 160,000 (10λ offset with a ln R −30 PML, fast GCD, CERTIFIED-1, 2.78× the published 57,600) | none | 0.9 | n/a |

### 2.2 2D mode converter

Setup: the Stanford 60×96 mode converter (400 design pixels at λ/60 resolution).

| Quantity | Value | Status | Evidence | Reproduce | Conf | Falsifier |
|---|---|---|---|---|---:|---|
| Published bound | 0.981 (original Julia 0.9815) | REFUTED | It reproduces only at SCS ε 1e-4. The converged SDP of the coded formulation certifies 0.979039, and the coded constraint has a factor-2 error (`HANDOFF.md:165`) | none | 0.9 | A converged solve of the published formulation near 0.981 |
| Published-code formulation, converged | 0.97903894795094782 | CLAIM | B:modeconv-60x96-published-code (correction applied). V2 prints 0.9790383848265026 because its correction margin is smaller | `bundles/modeconv-60x96-published-code/verify.sh` | 0.97 | As in 2.1 |
| Corrected formulation, 60×96 | 0.97864405155110013 | CLAIM | B:modeconv-60x96; V2 SDPA mode, same binary64 value. The bundle bounds the capped problem (`r_free` false) | `bundles/modeconv-60x96/verify.sh` | 0.97 | As in 2.1 |
| Corrected plus phase equality | 0.97706772598900505 | CLAIM | B:modeconv-60x96-phase; V2 same. Capped problem | `bundles/modeconv-60x96-phase/verify.sh` | 0.97 | As in 2.1 |
| Twice the resolution, 120×192 | 0.9747946136319208 | CLAIM | B:modeconv-120x192; V2 same. R-free after a null polish (`HANDOFF.md:170`). Moves −0.0038 to −0.0043 from 0.9786, so not converged | `bundles/modeconv-120x192/verify.sh` (68 s) | 0.95 | A 240×384 bound still moving by more than 1e-3 |
| Best design, 60×96 | 0.9659 | VALIDATED | `HANDOFF.md:165`. Consistent with all 36 G1 certificates by the sandwich check | `certifier/bin/certify sandwich --result R.json --fom 0.9659` | 0.8 | A sandwich violation |
| Best designs at 1,600 px | 0.9431 | ESTIMATE | `HANDOFF.md:170`. Source text only | none | 0.6 | Re-scoring the saved mask |
| GPU solver agreement | cuLoRADS on an L4 certifies 0.978666 (CSDP 0.978645) | CERTIFIED-1 | `HANDOFF.md:167` | none | 0.9 | Another GPU type disagreeing (G3 found raw duals agree to 3e-7) |
| Design-class ceilings | 2/3λ at λ/30: 0.99782804 (τ 0.01) to 0.99357895 (τ 1). 1,560 px: 0.99629845 (τ 0.1). 3,660 px: 0.99955531 (τ 0.1, M 1000) | CERTIFIED-1 | `HANDOFF.md:170`. These bound a design class (transmission floor and stored-energy cap). The purity-only relaxation has no certifiable ceiling. The work is parked | `research/modeconv/floor_case.sh` | 0.85 | A design in the class above the ceiling |
| Larger-square designs | 0.9928 grayscale and 0.9812 binary at 1,560 px; 0.9987 and 0.9964 at 3,660 px | ESTIMATE | `HANDOFF.md:170`. They beat the 400 px bound by design alone | none | 0.6 | Re-scoring |
| "No purity ceiling below 1" | n/a | REFUTED | Withdrawn 2026-11-04: a singular dual slack can still prove a ceiling (`HANDOFF.md:309`). Today's statement: purity alone defeats our certifier routes, and a ceiling below 1 is not ruled out | n/a | 0.9 | n/a |

### 2.3 3D ball, bound side

Instance: arXiv 2008.08168 Fig. 2(b). Radius R = 0.3λ, χ = 10 + 0.01i, tangential dipole at d = 0.1λ,
radiated-power enhancement η_rad. A certified value here bounds a truncated spherical-wave model.
Only E34 and the radial-interface condition are known necessary conditions. Neither is sufficient.
Obligation 2 of the continuum chain is unfinished, so no row bounds the ball itself.

| Quantity | Value | Status | Evidence | Reproduce | Conf | Falsifier |
|---|---|---|---|---|---:|---|
| Global bound, continuum | R = 0.3λ: 63.33. R = 0.2λ: 4.961 | ESTIMATE | Ours, the authors' `emdb-sphere` (63.3326) and a Codex derivation (63.3314, shares our G) agree. l_max 24 → 32 moves it 0.005 (C10, `research/3d/README.md:906`) | `research/3d/sphere_bound.py` | 0.97 | A converged spherical-wave global bound far above 62 |
| Eight shells at the paper's radii | 20.82 (paper reads about 20) | ESTIMATE | `research/3d/README.md:203` | `research/3d/sphere_zones.py` | 0.9 | Same |
| Scalar shells, one per radial cell | 19.21 at 128 cells; 18.94 at 16 cells | ESTIMATE | `research/3d/README.md:204`, `:374`, `:753-754` | Same | 0.85 | Tensor-weighted shells, which are untried |
| SQP, 4 bands, 16 cells, l_max 24 | 15.834058023491333 | SUPERSEDED | By 14.936625 (Newton) and 14.945395 (E34) on the same instance (C20, C21). Still a valid upper bound on its model. Passes E34 and the interface test | `runs/20261106T212434Z-x3d-cert4-b4` (`xfer_jobs.sh b4`) | 0.9 | n/a |
| SQP, 8 bands, 16 cells | 15.815265831277824 | SUPERSEDED | By Newton optima. `runs/20261106T212436Z-x3d-cert4-b8` | `xfer_jobs.sh b8` | 0.9 | n/a |
| SQP, 4 bands, 32 cells | 16.121196 | SUPERSEDED | By 15.177499 and 15.181342 (`runs/20261106T213854Z-x3d-cert-n32`) | n/a | 0.9 | n/a |
| The 16.49-multiplier ladder | 16.3483, 16.361208, 16.363379, 16.3652, 16.366016 (32 cells, l_max 24 to 128); 16.422843 at backoff 2e-6 | SUPERSEDED | By C20. The multiplier is a short SQP point (`research/3d/README.md:558-604`) | `runs/20261107T1925Z-H100-cert-n32-l128` | 0.9 | n/a |
| "Continuum value plausibly 16.5 to 16.6" and "total about 16.92" | 16.5 to 16.6; 16.92 | SUPERSEDED | Both extrapolate the SQP multiplier (`research/3d/README.md:610`, `:629`) | n/a | 0.9 | n/a |
| Newton, 4 bands, no E34 | 14.936625 (16 cells), 15.177499 (32), 15.245759 (64), 15.263497 (128); 14.674711 (l_max 8); 15.215666 (32 cells, l_max 48) | CERTIFIED-FINITE | C20. They violate E34 (local Rayleigh quotient below −0.00367 at 64 cells), so they say nothing about the ball | `runs/20261108T001245Z-x3d-zo16-fixed/config.json` | 0.9 | n/a |
| Newton with polar caps, no E34 | 13.800343 untied, 13.838855 tied (16 cells, 10° caps); 14.440691, 14.551235 (5° caps) | CERTIFIED-FINITE | `research/3d/README.md:710-715`. They violate E34 | `runs/20261108T00315*-x3d-cap*` | 0.9 | n/a |
| **E34, 4 sharp bands** | 14.945395, 15.181342, 15.248861, **15.266431** (16, 32, 64, 128 cells; l_max 24; source l_max 64) | CERTIFIED-FINITE | C21 (73793bb8, 3598ac84). E34 verified in exact rationals and by an independent symbol search. Passes the interface test (+7.3e-5 at 32 and 128 cells). Steps 0.236, 0.068, 0.018. An Opus review found no refutation | `runs/20261108-H100-e34-sharp-n128` (`cert.log`) | 0.9 | An E34 or interface witness on a saved point |
| E34 4-band radial limit | about 15.272 | ESTIMATE | h² Richardson on the ladder above | n/a | 0.7 | A 256-cell rung |
| E34, 10 bands with 10° caps, uncut | 12.650231, 12.870314, 12.936678, 12.954397 (16, 32, 64, 128 cells); 13.054900 (l_max 48, 32 cells); 13.087373 and 13.124766 (artifacts lost) | CERTIFIED-FINITE | Fails the radial-interface test (64 cells: −3.458e-5), so it is not continuum feasible (c7c00015). Without E34 the 16-cell value is 12.437844 | `runs/20261108-H100-e34-caps-n128` | 0.9 | n/a |
| **E34 plus interface cuts, 10 bands** | **12.650528** (16 cells, l_max 24, 24 cuts, 2 rounds) | CERTIFIED-FINITE | 2f258a81; `runs/20261108T055143Z-x3d-loop-caps`. Passes both known conditions. 0.0003 above the uncut optimum | `bash research/3d/cut_loops.sh caps` | 0.85 | A witness on the saved point |
| E34, 12, 16 and 24 equal bands | 12.679623 (12 bands), 12.284350 (16 bands) at l_max 48, 16 cells; 24 bands: 12.036915, 12.252236, 12.317555 (l_max 48; 16, 32, 64 cells), 12.293893 (l_max 96, 32 cells) | CERTIFIED-FINITE | The 24-band cut loop stopped at its round limit with witnesses remaining (finite value 11.951246), so the layout is not yet feasible. 12 and 16 bands are untested | `runs/20261108-H100-e34-eq24-l96-n32` | 0.85 | A converged cut loop on 24 bands |
| SQP points also pass both tests | 15.834058, 16.121196 | SUPERSEDED | The SQP multipliers pass E34 and the interface test (+0.0023), and the 4-band E34 ladder is the strongest point that does (`research/3d/README.md:664`, `:679-681`) | n/a | 0.9 | n/a |
| Any bound on the ball itself | none | CANDIDATE | Obligation 2 of the continuum chain is unfinished. Codex puts 0.30 on it closing (`research/3d/README.md:740`) | n/a | 0.30 | n/a |
| Voxel cube, χ = 5 + 0.1i | 27 voxels full 3×3 1.96086; 512 voxels per component 8.13673, full 3×3 6.08525 (raw 6.08465); χ = 12: 92.498 and 54.486 | CERTIFIED-1 | `research/3d/README.md:83-91`; `runs/20261105T195712Z-x3d-scale-L8`. Bounds the voxel cube instance | `bash research/3d/scale.sh 8 12 2` | 0.9 | A dense-ldos refusal |
| Voxel ball, global radiated bound | R = 0.5λ centroid rule 1,061.5; strict rule at most 279.4; R = 0.3λ λ/24 170.9 | REFUTED | As a ball bound: the Yee grid at λ/20 to λ/24 overshoots the continuum 63.33 by 1.4 to 2.7× (C10). Near-dipole voxels set the value | `research/3d/ballgrid.sh` | 0.95 | n/a |
| "Full" 3×3 zone value | 13.45 | REFUTED | Withdrawn: weights mixing φ̂ with r̂ or θ̂ flip sign between m = 1 and m = −1, and only m ≥ 0 was built (`research/3d/README.md:741`) | n/a | 0.95 | n/a |

### 2.4 3D ball, design floor

Axisymmetric binary masks on λ/200 or λ/400 pixels in (ρ, z), scored by BOR. A "band minimum" is the
worst η_rad over f ± 1%, where f scales every length of the design and the dipole distance.

| Quantity | Value | Status | Evidence | Reproduce | Conf | Falsifier |
|---|---|---|---|---|---:|---|
| Single-frequency optimum found | 7.03 (λ/400-pixel refinement of the 6.996 mask, scaled 0.9998; λ/1200 reads 6.977, 7.022, 7.028) | VALIDATED | C18d, `docs/design-floors.md:139`, `runs/20261108T002748Z-floor-shrink-p400`. Extrapolates to 7.03 to 7.06. Local searches only | `python research/3d/bor_design.py validate --mask runs/20261107T233934Z-floor-opt-p400-f3/mask.npz --shrink 0.9998 --s 1 2 3 --freqs 0.996 0.998 1.0 1.002 1.004` | 0.6 | An axisymmetric search above 7.1 at f = 1 with a pinned resonance |
| **Point design, scaled by 0.99965** | **7.000** (λ/1200). As built 6.976, 6.993, 6.996, 6.996, 6.995, 6.995 (λ/400 to λ/1400); conservative 6.9956 | VALIDATED | C18b. Peak at 1.00028 → 0.99982 over six grids, extrapolated 0.99965 to 0.99975. The same fit recovers the exact layered peak to 6e-5. Energy balance 7e-8. `runs/20261107T233905Z-floor-shrink-f3`, `runs/20261107T233224Z-floor-spec-f3-s7`, 60cae3f3 | `python research/3d/bor_design.py validate --mask runs/20261106T231749Z-bor-s2-lay-f3/mask.npz --shrink 0.99965 --s 2 3 4 5 6 --freqs 0.994 0.996 0.998 1.0 1.002 1.004 1.006` | 0.8 | An independent solver placing the resonance more than 0.2% from 0.9997, or reading η_rad(1) more than 2% below BOR |
| Point design, "6.98 unconfirmed" | 6.98 | SUPERSEDED | By C18b (7.00). The frequency is pinned and Meep agrees after the Block fix | n/a | 0.8 | n/a |
| Band-robust designs | ±0.5%: 4.979. ±1%: **4.007**. ±2%: 3.044. At f = 1 they read 6.247, 5.241, 3.552 | VALIDATED | `runs/20261107T061344Z-bor-val-band10-lay` and siblings (7bc0edd4); grid series λ/400 to λ/1000, energy balance 1e-6. `docs/design-floors.md:133-135` | `python research/3d/bor_design.py validate --mask runs/20261107T044042Z-bor-band10-lay/mask.npz --s 2 3 4 5 --freqs 0.99 0.995 1 1.005 1.01` | 0.8 | A third solver reading more than 1% below BOR over the band |
| Meep on the ±1% design | peak 5.41 at 1.003; at least 4.01 over 0.99 to 1.01 (res 400, padded Blocks) | VALIDATED | C18a, `runs/20261107T234226Z-floor-meep-b10-r400p`. The earlier Meep shift was a bug (C18c) | `research/3d/meep_eta.py` with `--pad` | 0.8 | Meep at res ≥ 1000 settling more than 1% below BOR in resonance frequency |
| Meep peak heights | 7.51 against BOR 6.99 at f = 1 (curved mask, res 800); 5.69 against 5.05 (staircase, res 400) | CANDIDATE | Open: Meep heights run 8 to 20% above BOR. The floors take BOR's lower values, which pass the exact Mie and layered gates (`docs/design-floors.md:192-196`) | `runs/20261107T235315Z-floor-meep-cur-r800p` | 0.6 | A third solver deciding the height |
| Earlier Meep resonance shift | resonances 1.5 to 3% low (0.971 at res 400) | REFUTED | A bug in `meep_eta.py`: Meep reads a grid point on the shared face of two touching Blocks as outside both. Padding by 1e-7λ fixes it (C18c, 802e5e3c) | `research/3d/meep_eta.py --pad` | 0.85 | Padded Blocks still placing a pixelated resonance more than 0.5% below BOR |
| Exact best layered sphere | 3.700481519 | VALIDATED | C15. Radial-only masks are diagonal in l, so multilayer Mie is exact. Two seeds reach it at 512 and 1024 cells. Best found; optimality is unproven (12 starts stop at 3.60) | `research/3d/layered_design.py` | 0.9 | A layered design above 3.7 |
| R = 0.2λ designs | BOR point design 2.198; filled ball and best layered 1.363; global bound 4.961 | VALIDATED | `runs/20261106T223657Z-bor-val-R02-half` | `research/3d/bor_design.py` | 0.85 | Same |
| Zone mask "design" | 3.38 (2.97 at l_max 48) | REFUTED | The compressed indicator is not idempotent, so the mask need not satisfy the model's constraints. Its residual is 0.57 to 1.00 at every basis against 1e-14 for the filled ball (C14) | `research/3d/sphere_design.py --check-trace` | 0.95 | n/a |
| Published design near this instance | about 15 at R = 0.5λ, Im χ 0.01, against an 8-shell bound of about 90 (ratio 0.17) | ESTIMATE | `docs/lit-review/2026-11-07-novelty-and-floors.md:94-100`. Figure reading ±0.1 decade. No published design exists at R = 0.3λ | none | 0.55 | The 2008.08168 supplement |

### 2.5 Certifier and tooling

| Quantity | Value | Status | Evidence | Reproduce | Conf | Falsifier |
|---|---|---|---|---|---:|---|
| certifier-underflow merged | 1a7fb5d9 (2026-11-08 03:22Z). Merged-master binary sha256 b8a0eae4… re-verifies all 22 bundles, exit 0 on each | CERTIFIED-1 | `runs/20261108T032451Z-x3d-bundle-gate/bundle-gate.txt`; 6fd85781; `docs/certifier-underflow.md:71-75` | `research/3d/bundle_gate.sh` | 0.97 | Any bundle failing on merged master |
| Bundles with two checkers | 18 of 23: L0p5, L1, L1-princeton, L2, L2p5, L4, L5, L7 (3), L10 (3), L0p5-imchi4, and the 4 mode converters | CLAIM | `verify2/results/sparse_gate.jsonl`, `dd-bundles.jsonl`; `bundles/README.md:82-105` | `verify2/env.sh python3 verify2/recheck.py CERT.json` | 0.95 | Any V2 refusal on its bundle |
| Bundles with one checker | 5 of 23: L3, L2-imchi4, L3-imchi4 (dense mode, V2 has none), L6p5 (no V2 run) and L7-imchi4-gcd (V2 `--residual dd` refuses it) | CERTIFIED-1 | `bundles/README.md:82-105` | `bundles/<name>/verify.sh` | 0.95 | A V2 run promoting L6p5 |
| verify2 `--residual dd` | Certifies 56.40340288924479 (σ 1.89e-9, error 9.81e-11, margin 19.3). Written without reading `certifier/src` | CLAIM | d7e4e7d6; `runs/20261108T130111Z-x3d-v2dd-L10`; 15 unit tests pass (`verify2/results/dd-tests.txt`) | `bash research/3d/v2dd_gate.sh` | 0.95 | An exact count finding a negative eigenvalue |
| verify2 legacy residual at 10λ ε 1e-7 | Refused: error bound 5.8e-9 against shift 1.9e-9, 996 s | SUPERSEDED | By `--residual dd`. The inertia count passed (234,240 negative eigenvalues, the allowed number) | n/a | 0.95 | n/a |
| 10λ ε 3e-4 margin under V2 legacy | margin 8 (shift 6.0e-8, error bound 7.4e-9) | CANDIDATE | `bundles/README.md:146-149`. A `--residual dd` run on this bundle has not been made | `verify2/env.sh python3 verify2/sparse_ldos.py --spec S.json --y Y --residual dd` | 0.7 | The dd run certifying with a wider margin |
| Exact-rational audit of the error accounting | Max true/claimed 0.5 on nine witnesses | CANDIDATE | Branch `certifier-exact-check`, c2534f2e. Unmerged, unreviewed (`docs/2d-10lambda-2026-11-07.md:271-273`) | read the commit | 0.8 | A witness with ratio above 1 |
| Exact-rational test of the whole sparse saddle assembly | Only `Coefs` is covered | CANDIDATE | `docs/certifier-underflow.md:57-58` | n/a | n/a | n/a |
| Correction search at 10λ | Sound | CERTIFIED-1 | `docs/2d-10lambda-2026-11-07.md:60-80`: a y′ is accepted only by a direct double-double proof at y′. 56 tests pass. Confidence 0.95 in the doc | `cargo test --release` in `certifier/` | 0.95 | A y′ accepted while F(y′) has a negative eigenvalue on null(L) |
| Zone certificate, bounded arithmetic | 15.834058023491333 and 15.815265831277824 (C16) | CERTIFIED-1 | Self-test sits 6e-12 above 60-digit values and refuses an infeasible point. A Codex review found no underbound | `research/3d/zone_certify.py` self-test | 0.85 | A self-test value below 60-digit arithmetic |
| Zone certifier, CPU against GPU | 16.363378848199915 and …964 (l_max 64); 15.488146541871942 against 15.488146533874936 (l8/n32) | VALIDATED | `runs/20261107T1925Z-H100-*` | `zone_certify.py --device gpu` | 0.9 | A digit-level split above the rounding bound |
| Structured zone certifier | CPU path bit-identical to the old code at 8 threads on the l24/n32 and l24/n128 instances | VALIDATED | `runs/20261107T2311*-x3d-gate-*`. An Opus review found no underbound for well-formed instances | same | 0.9 | A bit difference |
| E34 verification | No negative witness on any saved E34 point | CERTIFIED-1 | `continuum_certify.py --symbol-probe`; `runs/20261108T021157Z-x3d-review-checks` | `bash research/3d/review_checks.sh` | 0.9 | A witness |

### 2.6 Scale and cost

In this table VALIDATED means the quantity was measured in a run trace or in `ledger.jsonl`.

| Quantity | Value | Status | Evidence | Reproduce | Conf | Falsifier |
|---|---|---|---|---|---:|---|
| Spend to date | 138 pods, 142.18 h, **$373.72** | VALIDATED | `jq -s '[.[]\|select(.type=="pod")]\|{n:length,hours:(map(.hours)\|add),usd:(map(.usd)\|add)}' ledger.jsonl`. The cap was $200, then $300 (Ian, 11-03), then a $400 ceiling for the night of 11-07 | the jq command | 0.95 | A ledger line added after 13:14Z on 11-08 |
| Tight 10λ on one H200 | 65 iterations, 16,500 s with the probe (16,000 s solve), 255 s per iteration, 138 GB device peak, 162 GB host RSS, about $24 | VALIDATED | `runs/20261108T0013Z-H200-completion-L401m-eps1e-10`; `docs/2d-10lambda-2026-11-07.md:186-198`. Prediction was 62 iterations and 16,500 s. Its dual is refused | `completion/cipm.py --schur-ooc --ooc-device-gb 40 --block 1536` (see the run's `config.json`) | 0.95 | n/a |
| Tight 10λ rerun at ε about 1e-8 | stopped at iteration 47, $23.74 | REFUTED as a fix | Late checkpoints refuse with the same null(L) eigenvalue | same flags, ε 1e-8 | n/a | n/a |
| Tight 7λ on one H100 | 4,032 s, 72.3 GB, $4.47 of solve, $5.84 for the pod | VALIDATED | `runs/20261104T2132Z-H100-completion-L281m-full`; `docs/week-results.md:181-194` | see the run's `config.json` | 0.95 | n/a |
| Tight 4λ dense on one H200 | 7,768 s at 140 GB, $11.4 of solve, $15.37 for the pod | VALIDATED | `docs/cost-to-frontier.md:92` | see the run | 0.95 | n/a |
| Fast GCD at 10λ, offset | 2,076 s, 80.8 GB, $5.16 on p5.4xlarge ($2.30 at Runpod's price) | VALIDATED | `docs/cost-to-frontier.md:104` | see `runs/20261104T0345Z-H100-gcdfast-L10-e7-k1000/config.json` | 0.9 | n/a |
| 10λ out-of-core Schur factorization | 36 s against 35 s scaled in core | VALIDATED | `docs/2d-10lambda-2026-11-07.md:168-170` | the 7λ check `runs/20261108T0000Z-H200-completion-L281m-ooc-check` | 0.9 | n/a |
| 14λ tight, one B200 | 14.5 to 27 h, $110 to $215 | ESTIMATE | The probe did not run: it needs about 515 GB of host RAM and Runpod B200 pods cap at 283 GB (`docs/cost-to-frontier.md:187-211`). Probe spend $0.97 | none | 0.5 | A 2×B200 probe |
| 20λ fast GCD | under $100 per bound on an H200 | ESTIMATE | `docs/cost-to-frontier.md:217-226`. Looseness at about 185 constraints is unmeasured | n/a | 0.5 | A 20λ run |
| 3D ball finite models | 512 cells × l_max 24 or 64 cells × l_max 128: $22 to $115 | ESTIMATE | `docs/cost-to-frontier.md:243-250` | n/a | 0.5 | A run |
| 3D voxel 1λ cube, per component | $10 to $20 | ESTIMATE | `docs/cost-to-frontier.md:252-263`. The constraint-set build is unmeasured at that size | n/a | 0.4 | A run |
| Cost exponents | completion IPM 1.60 ± 0.02 (GPU) and 1.87 ± 0.05 (CPU) in N; fast GCD 1.34 ± 0.11; zone_opt 1.51 ± 0.10 in cells | ESTIMATE | `docs/cost-to-frontier.md:163-171`. Two to four points each | n/a | 0.6 | A larger point off the fit |
| "Scale is a money problem", unqualified | n/a | REFUTED | `docs/cost-to-frontier.md:20-24` puts 0.15 on it. It fails past 14λ tight, at low loss past 7λ, and in 3D | n/a | 0.15 | n/a |
| "Scale is a money problem", 2D at Im χ 1e-2 | The next doubling past 10λ costs $100 to $200 per tight bound | CANDIDATE | Confidence 0.55 in the doc. Its own falsifier ("a 10λ completion dual that the certifier refuses") fired at ε 1e-10, and the ε 1e-8 rerun decides it | the rerun | 0.4 | The rerun certifying |

## 3. Contradictions and stale text

Each row names the place that states a number or status which a later result changed. The last
column gives the statement to use.

| # | Where | It says | Use instead |
|---|---|---|---|
| 1 | `README.md:53`, `:55-56` | The 10λ entry is 59.632340. A later 56.403403 has "one checker" and "no bundle yet". | 56.40340288924479 is the 10λ CLAIM. Bundle ldos-L10-imchi2-gcd-eps1e-7 exists, the corrected y certifies directly, and verify2 `--residual dd` is the second checker. 59.632340 is SUPERSEDED. |
| 2 | `bundles/README.md:98` | The verify2 column for the 56.40 bundle reads "sparse: refused, error bound 3× the shift". | verify2 `--residual dd` certifies it (d7e4e7d6, margin 19.3). |
| 3 | `bundles/README.md:142-145` | "Two sparse bundles have no verify2 run": L1-imchi4-princeton and L2p5. | Both pass verify2 `--residual dd` (`verify2/results/dd-bundles.jsonl`). The only sparse bundle without a verify2 run is L6p5. |
| 4 | `bundles/README.md:146-149` | The 67.32 margin of 8 needs a triple-double residual. | The double-double residual exists but has not been run on that bundle. The value is SUPERSEDED anyway. |
| 5 | `bundles/README.md:124-125` | The unbundleable 3λ and 4λ GCD values are "README results table" entries, 4λ being 27.703615913011568. | The README table now shows 27.607937 at 4λ. 27.703616 is SUPERSEDED by 27.614351 and 27.607937. |
| 6 | `docs/2d-10lambda-2026-11-07.md:76-80` | verify2 refuses y′, "verify2 cannot take these duals", and the claim's falsifier is "verify2". | The same file's last section (`:266-273`) reverses this. verify2 `--residual dd` certifies 56.40340288924479 with margin 19.3. |
| 7 | `docs/overnight-2026-11-07.md:82` | "56.403403 claimed (bundle; one checker, verify2 refuses the corrected dual)." | Two checkers accept it. |
| 8 | `docs/week-results.md:18-22` | The correction change "awaits an independent review". | The review is done (`:85-88`). The claim is 56.40340288924479. |
| 9 | `docs/week-results.md:82-84` | "What remains for a sharper 10λ claim: the independent review." | Done 2026-11-07 (`:85-88`). |
| 10 | `docs/week-results.md:279-281` | "verify2 refuses it: its error bound is 3× its shift." | verify2 `--residual dd` certifies it. |
| 11 | `docs/week-results.md:207-209` | "The cheaper method gives the tighter one at 7λ" (GCD 43.425 against tight 43.623). | The tight completion IPM at ε 1e-10 gives 43.083377 (CERTIFIED-1, bundled), 0.79% below GCD (`:239-241`). 43.623 is SUPERSEDED. |
| 12 | `docs/week-results.md:191` against `:252` and `docs/cost-to-frontier.md:68` | The 7λ ε 2e-8 run took 57 iterations in one place and 58 in another. | Both 7λ traces end at iteration index 57. Say 58 iterations counting iteration 0, or 57 after it. |
| 13 | `docs/cost-to-frontier.md:114`, `:281`, `:305-307` | verify2 refused the 10λ dual, "the second checker already fails at 10λ", and "past 7λ every number rests on one checker". | verify2 `--residual dd` certifies the 10λ 56.403 dual in 757 s on 16 threads. |
| 14 | `docs/cost-to-frontier.md:71-78` | The 10λ tight run is pending at 33 iterations. | It finished: 65 iterations, 16,000 s of solve, dual 55.518751, refused by the certifier. |
| 15 | `docs/cost-to-frontier.md:30-32` against `:290-292` | The first says a refused 10λ completion dual refutes the restricted claim. The second says the completion IPM "passes at 10λ". | The falsifier fired at ε 1e-10. No certified tight 10λ bound exists until the ε 1e-8 rerun. |
| 16 | `docs/cost-to-frontier.md:52-53` | $300.78 in the ledger, with two pods not yet in it. | 138 pods, 142.18 h, $373.72. |
| 17 | `HANDOFF.md:312` | Verify2 refuses y′. Ledger $370.60. | verify2 `--residual dd` certifies it. The ledger reads $373.72. `docs/2d-10lambda-2026-11-07.md:263` also says $370.60 and `docs/overnight-2026-11-07.md:62` says $372.86. |
| 18 | `HANDOFF.md:311` | The 4λ low-loss and 7λ ε 1e-10 numbers "stay CANDIDATE until the branch is merged". | The branch merged as 1a7fb5d9. The 7λ ε 1e-10 number reproduces on merged master and is bundled (CERTIFIED-1, B:ldos-L7-axis-imchi2-completion-eps1e-10). The 4λ low-loss number stays CANDIDATE: no bundle, no merged-master rerun. |
| 19 | `HANDOFF.md:63` against `:87`, `:177`, `:205-206` | The spend cap is $300 in Rules and $200 elsewhere. | The cap went $200 → $300 (11-03) → a $400 night ceiling (`docs/overnight-2026-11-07.md:5-6`). The ledger is $373.72. No doc records a cap after 11-07. |
| 20 | `HANDOFF.md:94` | Certifier source sha256 68afc945… "at the current commit". | That hash predates the merge. Branch builds report 82cb6753… (d5b92407), and the merged-master binary hashes to b8a0eae4…. |
| 21 | `HANDOFF.md:169` (G4) | 0.5λ low loss certified 1.6538 and 1.654020. | 1.6530915137294482 on the same instance (B:ldos-L0p5-imchi4-lowloss). |
| 22 | `HANDOFF.md:142-150` | Fast GCD is the default for large 2D and the tight IPM is a ruler. | At 7λ axis the tight IPM at ε 1e-10 is tighter than GCD. At 10λ only GCD certifies. GCD is cheaper, and neither dominates. |
| 23 | `docs/correctness-audit.md:237-239` | Places the mismatch in the figure and calls our instance right. Confidence 0.85. | `HANDOFF.md:309` withdrew that inference. The proved bracket says 4.37 cannot be valid for our instance and relaxation, and four explanations stay open (`docs/matched-1l-bracket.md:21-34`). |
| 24 | `docs/gpu-engineering-notes.md:10` | The 10λ H200 run "is not in the repo", with no `runs/*L401m*` folder and no ledger line. | `runs/20261108T0013Z-H200-completion-L401m-eps1e-10` and the `twod` ledger line exist. |
| 25 | `docs/gpu-engineering-notes.md:267` | verify2 cannot take the 10λ ε 1e-7 dual. | verify2 `--residual dd` certifies it. |
| 26 | `docs/gpu-engineering-notes.md:242`, `:269`, `:367` | certifier-underflow is "not merged" and 56.403 "rests on the unmerged build". | Merged as 1a7fb5d9. Merged master re-verifies all 22 bundles. |
| 27 | `docs/gpu-engineering-notes.md:13`, `:357` | Ledger $300.78 (128 pods) and $207.56. | $373.72 (138 pods). |
| 28 | `docs/design-floors.md:126`, `:207-208` | The finite-model bound is 16.4 to 16.5, and the design is 0.43 of it. | 16.4 is an SQP value (SUPERSEDED). The strongest finite-model points passing both conditions are 15.266431 (128 cells) and 12.650528 (16 cells). The design over bound ratio is 0.46 against 15.266431. |
| 29 | `docs/lit-review/2026-11-07-novelty-and-floors.md:20`, `:101`, `:106` | "Your robust 4.0 over a 16.4 bound is 0.24." | 4.007 / 15.266431 = 0.26, and the 7.00 point design gives 0.46. Both rest on finite-model bounds. |
| 30 | `docs/lit-review/2026-11-07-novelty-and-floors.md:161` | "Compute your design's nominal-f value." | Done. The ±1% band design reads 5.241 at f = 1, and the point design reads 7.00 (`docs/design-floors.md:128-139`). |
| 31 | `research/3d/README.md:113` | "A1, first result: the global bound does not reproduce yet." (1,061.5 against about 220). | C10 closed it. The R = 0.3λ global bound is 63.33 three ways, and the voxel overshoot is grid error (`:746-752`). |
| 32 | `research/3d/README.md:229-231` | The gap is 4.0× against a certified 15.83, and 2.3× against the 6.98 design "whose resonance the two solvers do not yet agree on". | 15.83 is SUPERSEDED. The gap is 3.81× to 4.007 and 2.18× to 7.00 against 15.266431. The solvers agree on the resonance (C18b, C18c). |
| 33 | `research/3d/README.md:330-338` | "What the floor is now": the 6.98 point design is unconfirmed. | Confirmed by C18b. The scaled mask reads 7.000. |
| 34 | `research/3d/README.md:610`, `:629` | The continuum value is plausibly 16.5 to 16.6, and the budget totals about 16.92. | Both extrapolate the SQP multiplier that C20 beat. Do not quote them. |
| 35 | `research/3d/README.md:681` against `:687-688` | The 24-band arrays are untested. | The 24-band cut loop stopped with witnesses remaining, so the layout is not yet feasible. |
| 36 | `research/3d/README.md:689` | Heading "Best E34 point so far": 24 equal bands, 12.317555. | It is the lowest uncut E34 value, and the layout fails the interface condition. The strongest points passing both are 15.266431 and 12.650528 (16 cells). |
| 37 | `research/3d/README.md:698-700` | These optima violate E34, and "re-optimization with E34 as a constraint is the next step". | Done: C21 (`:655-667`). The list below `:701-715` is the unconstrained Newton family, which fails E34. |
| 38 | `research/3d/README.md:908`, `:913`, `:914` (C12, C17, C19) | Verdicts "Holds" and "22% below the 8-shell 20.8". | They were computed on SQP multipliers that C20 superseded. Against 20.82, 15.266431 is 26.7% lower and 12.650528 is 39.2% lower (computed here). |
| 39 | `research/3d/README.md:918` | C18 confidence "0.75 → 0.55 → 0.3, superseded by C18a", while its verdict reads "confirmed by C18b". | The ≥ 6.98 claim is confirmed with the scaled design at 7.000, confidence 0.8 (C18b). |
| 40 | `research/3d/README.md:46` against `:30` | Lc 4, χ 12 gap 112%. | The ratio 6.77411 / 3.15484 gives 115%. |
| 41 | `docs/overnight-2026-11-07.md:76` against `research/3d/README.md:740` | A complete continuum chain below 20.8 at 0.35, and obligation 2 closing at 0.30. | A chain cannot be likelier than one of its links. Use at most 0.30. |

Count: 41 places.

Note on a statement outside the docs: the brief for this register said only the 4-band E34 ladder and the cut-repaired 10-band point pass both known conditions. `research/3d/README.md:664` and `:679-681` say the SQP multipliers (15.834058 at 16 cells, 16.121196 at 32) also pass both. They are looser and SUPERSEDED, so the headline rows stand.

## 4. Chart data

CSVs in `docs/register-data/`. Every row cites its source in the last column.

| File | Rows | Columns |
|---|---:|---|
| `2d-size-frontier.csv` | 55 | series, instance, size_lambda, unknowns, im_chi, value, kind, method, status, note, source. Ours against Princeton's Fig. 2a readings and the Stanford mode converter. |
| `3d-ladders.csv` | 35 | ladder, layout, optimizer, l_max, source_l_max, cells, value, status, passes_E34, passes_interface, note, source. |
| `cost-per-run.csv` | 30 | run_id, problem, size, unknowns_or_model, method, hardware, iterations, seconds, usd, usd_basis, outcome, source. `usd_basis` says whether the dollar figure is stated, taken from the ledger or computed from seconds and an hourly price. |
| `3d-bound-vs-design.csv` | 14 | pair_id, instance, bound and design labels, values and statuses, the E34 and interface flags of the bound, and `bound_over_design_computed`. The ratio is arithmetic on the two cited values. |

Cautions for plotting:

- Plot Princeton at Im χ 1e-4 only against our low-loss series. Our long ladder is at Im χ 1e-2.
- Do not join `offset` and `axis` points with one line.
- Plot only CERTIFIED-FINITE rows with `passes_E34` and `passes_interface` both `yes` as the
  strongest finite-model ladder. Draw the others as open markers.
- The 3D ladder values bound truncated models. Label the axis "certified on the finite model".

## 5. Open items that change this page

- The tight 10λ axis bound (55.549856, blended) has one checker. A tight `--mirror` solve on an exactly mirror-symmetric spec (the last y half-point stretch set to 0) would need no blend.
- The 4λ low-loss and 1λ ε 1e-13 numbers need a merged-master rerun and a bundle.
- The 7λ axis ε 1e-10 bound (43.083377) has one checker. verify2 refuses its corrected dual
  (σ 3.4e-12 against a residual bound of 5.6e-11). A dual with a larger smallest eigenvalue on
  null(L), or a sharper verify2 residual, would make it a CLAIM and a headline.
- The 10λ sparse bundles have no `verify2-dd` bundle check (13 minutes at 64 GiB each, on a pod).
- The low-loss fast-GCD rows (3λ to 7λ) have one checker. verify2's double-double residual bound sits
  600× (3λ) to 1.4e6× (7λ) above σ, with factor growth 7e7 to 3e8. A sharper verify2 residual would
  make the 7λ bundle a CLAIM.
- Low loss at Im χ 1e-4 certifies on a ln R −30 spec at 3λ to 7λ and 10λ (one checker; verify2 refuses 3λ and 4λ). The 3λ to 7λ values on the R = 1e-8 spec differ from the ln R −30 ones by −0.18% to +0.06%.
- The capped and 24-band layouts need their 32 to 128-cell and l_max 48 rungs rerun with interface
  cuts.
- Branch `certifier-exact-check` (c2534f2e) needs a review and a merge decision.
- Obligation 2 of the continuum chain decides whether any 3D row can become a bound on the ball.
