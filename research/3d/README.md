# 3D experiments

Plan and end goal: `docs/3d-plan.md`. Code: `builder/ldos3d.py` (Yee FDFD),
`builder/mie_ldos.py` (exact sphere reference), `research/3d/x*.py` (experiments).

## Loop

All runs go to the `x3d` AWS CPU pod (c8a.8xlarge, 32 vCPU, 61 GB), never the
desktop. `research/3d/loop.sh run LABEL CMD...` pushes the code, runs, and pulls
`runs/<stamp>-x3d-LABEL/`. Every case appends one record to the run's `trace.jsonl`
as it finishes. `loop-log.jsonl` times every push, run and pull, for the loop audits.

## Results so far

Certified brackets on the 3×3×3 voxel cube (0.25λ, h = λ/12, z-dipole 2 cells above the top
face). Ceilings are certified; floors are binary designs from X6 re-scored by an independent
FDFD solve (agreement 1e-15). Margin 0.5λ unless noted.

| χ | Traced | Per component | Full 3×3 | Best design (X6) | Gap, full to design |
|---|---:|---:|---:|---:|---:|
| 5 + 0.1i | 2.19183 | 2.08415 | 1.96086 | 1.96030 | 0.03% |
| 12 + 0.1i | 4.6722* | 3.7266* | 2.7985* | 2.45798 | 13.9% |
| 5 + 0.01i | 2.1936* | 2.0864* | 1.9627* | | |

\* margin 0.25λ (`runs/20261105T1840Z-x3d-x2-sweep`); the margin moves the χ = 5 values by 1.5e-5.
Sources: `runs/20261105T185040Z-x3d-x2-L3-t1`, `runs/20261105T185436Z-x3d-x6-L3`.

## Loop audits

An Opus subagent audits the loop after each experiment round.

**Audit 1 (18:47 UTC).** Findings and what changed:

- **Thread oversubscription.** `THREADS` was expanded on the pod, so every job ran 32 threads
  on 32 cores. The ladder, the X2 sweep and CSDP all overlapped. Fixed: threads expand on the
  desktop, `CORES` pins each job with taskset, and every record carries its thread count.
- **Redundant factorizations.** The ladder factored the same vacuum operator once per (χ,
  orientation). Fixed: one vacuum factorization per resolution.
- **Dead reference cases.** The χ = 12 Mie reference was on a resonance, and 6 of the 10
  queued cases used it. Those runs were killed. New rule: every sphere record carries
  `mie_jitter_rel_excess`, which is how far Mie moves for a radius error of h/2 relative to
  the excess. A case where that exceeds the target error cannot test the solver.
- **Wrong comparison.** Γ/Γ0 hides errors when the excess is small. Records now compare the
  excess (Γ/Γ0 − 1). The test uses a gap of 0.25λ and resolutions where a/h and gap/h are
  integers, so the sphere's offset from the grid is the same at every resolution.
- **Traceability.** The code hash covered only part of the code and was computed at log
  time. Fixed: each run directory holds `code.tar.gz` (the exact pushed sources), its sha256,
  the command, threads, cores, `predicted_s` and `exit_code`. `loop.sh status` reports live
  runs against their predictions.
- **Saved state.** X2 saves G0, E_i and g_src as `.npz`, so new constraint sets and the X6
  inverse design run offline. X2 build records add the solve residual and PARDISO's
  perturbed-pivot count.
- **Open from the audit.**
  - The same instance hashes differently on reruns, because PARDISO results depend on the
    thread count. Cache by the saved `.npz`.
  - X2's tightening mixes two effects. The full set excludes anisotropic designs, so part of
    the gain comes from a smaller design space. X6 gives a design floor for each design space.

## Open decisions

- **Yee grid or a collocated volume-integral (DDA) grid for the dense route.** On the Yee
  grid the three components of a voxel sit at different points, so any grouping into
  voxels breaks the cube's mirror symmetry. That blocks the order-8 symmetry reduction
  for the full 3×3 set, which at 1λ (m ≈ 144k real) likely needs it to fit one GPU. A
  collocated discretization with the free-space dyadic G puts all three components at the
  voxel center. It needs no PML and no 3D LU, and the 3×3 constraint is then exact and
  symmetric. Cost: a self-term model whose accuracy has to be measured, and a separate
  field form for any later sparse certificate. Decide after X2 and the 3D literature review.

## Claim ledger

Predictions are written before the run that tests them.

| # | Claim | Confidence | Falsifier | Verdict |
|---|---|---:|---|---|
| C1 | The Mie decay-rate formulas in `mie_ldos.py` have the right signs | 0.6 | The Mie excess Γ/Γ0 − 1 fails to approach the coupled-dipole excess (within 5% at r0/a = 10, a = 0.005λ) for either orientation | Confirmed for the electric terms: excess within 0.05% lossless, 0.7% lossy (`runs/20261105T1818Z-x3d-mie-check`). The magnetic b_n terms are too small at that size to be tested; the χ = 2 FDFD run tests them |
| C2 | The Yee vacuum LDOS converges to ω²/12π with O(h²) error, under 3% at λ/16 | 0.7 | Error above 3% at λ/16, or not shrinking about 4× from λ/16 to λ/32 | Confirmed: 5.2%, 3.56%, 1.97%, 1.25%, 0.86% at λ/10, 12, 16, 20, 24; successive ratios match (h₁/h₂)² within 2% (`runs/20261105T1831Z-x3d-ladder`) |
| C3 | The G0 block on the design is reciprocal and its anti-Hermitian part is PSD | 0.85 | ‖G − Gᵀ‖/‖G‖ above 1e-10, or a negative eigenvalue of (G − Gᴴ)/2i below −1e-10 × the largest | Reciprocity confirmed (1e-15). The PSD half is falsified as written. It tripped twice: −2.4e-10 (3³-cell block, λ/10) and −1.1e-9 (X2 3³ voxel cube, λ/12); ladder blocks at λ/12–24 sit within −8e-14. Likely roundoff on a near-singular PSD matrix (a small region has few radiating channels), confidence 0.7. Certificates use the stored G, so this cannot make a bound invalid |
| C4 | The native complex MKL PARDISO backend matches the pardiso real embedding | 0.9 | ρ differs by more than 1e-9 relative | Confirmed: identical to 1e-15, factor 2.4 s vs 5.6 s, peak 3.3 GB vs 8 GB at λ/10 (`runs/20261105T1830Z-x3d-r10-mkl`). scipy splu did not finish one factorization in 10 minutes |
| C5 | The staircased sphere's Purcell factor converges toward Mie, first order in h | 0.65 | Error not shrinking with h, or above 15% at λ/24 for χ = 5 + 0.1i | Open. At a = 0.25λ the reference sits on a Mie resonance: χ = 12 tangential reads 0.89, 2.93, 0.87 for a = 0.24, 0.25, 0.26λ, and staircasing moves the effective radius by about h/2. χ = 5 tangential error +24%, +11%, −5%, +2% from λ/12 to λ/24; radial oscillates (−4%, +20%, −10%, +7%). The test moves to χ = 2 + 0.1i, where Mie is flat in a |
| C6 | χ = 12 needs about twice the resolution of χ = 5 for the same error | 0.5 | The error ratio between them at equal h is under 1.3 or over 4 | Not testable at a = 0.25λ (resonance) |
| C7 | The X2 SDP objective and constraints are exact for binary voxel designs | 0.9 | SDP objective off the FDFD forward Purcell by more than 1e-12, or any constraint residual above 1e-12 | Confirmed: 5.5e-16 and 1e-16 at Lc = 3. An anisotropic design satisfies the per-component and traced sets and violates full 3×3 by 8.7%, as designed |
| C8 | Full 3×3 voxel constraints tighten the bound by more than 1% of the excess (η − 1) over per-component | 0.5 | Tightening under 1% of the excess | Confirmed at Lc = 3, λ/12 (`runs/20261105T1840Z-x3d-x2-sweep`). χ = 5 + 0.1i: certified 2.1918 / 2.0841 / 1.9608 (traced / per component / full), 11.4% of the excess. χ = 12 + 0.1i: 4.6722 / 3.7266 / 2.7985, 34% of the excess. χ = 5 + 0.01i: 2.1936 / 2.0864 / 1.9627. Part of the gain is the smaller design space (see Audit 1) |
