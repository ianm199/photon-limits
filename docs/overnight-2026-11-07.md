# Overnight plan, 2026-11-07

Ian wants tonight and overnight to finish the research half of A2 before the writeup. The bar is
the strongest claim the evidence can carry, with every loose end closed or written down as open.
The ledger stood at $297.33 at the start. The night ceiling is $400 total in the ledger, AWS and
Runpod together. Stop and report before passing it.

## What "done" means by morning

1. **A headline finite-model certificate at the finest model one GPU can hold.** The target is
   64 cells × l_max 128 (blocks of 24,640) or 512 cells × l_max 24 (36,864). It comes with a
   convergence table in both directions, and every entry is certified or labelled float.
2. **A continuum verdict.** Either the weighted complement closes with margin on the finite tests,
   with each of the four obligations in the 11-07 derivation stated as proved, computed, or open.
   Or a written reason it cannot close at this multiplier.
3. **A tighter number, or evidence there is none to get.** Re-optimized multipliers on finer and
   richer models (more radial zones, 8 bands, 3×3 weights), so the headline does not rest on a
   32-cell multiplier carried to finer models.
4. **The comparison is fair.** The published 20.8 is itself a finite spherical-wave computation.
   State on which model each number holds.
5. **The loose ends for the writeup.** Novelty (the unread Chao thesis, ref [21] of 2610.42003,
   anything posted since October). What design values others report for this ball, to judge the
   4.0 floor. An adversarial review of the full claim chain.

## Tracks

| Track | Owner | Touches | Deliverable | Falsifier or gate |
|---|---|---|---|---|
| A1 Structured certifier | Codex 1 | `zone_certify.py` | U block-diagonal in l, L diagonal in cells, tiled residual; 24,640 and 36,864 blocks under 70 GB | CPU results bit-identical at fixed threads on the l24/n128 and l24/n32 instances; GPU probe of 15 minutes or less |
| A2 Tensor weight | Claude | `schur_probe.py` | The weighted Schur test with w = F_τ per band and component, against the scalar τ | Looseness above 3× of the exact term at 64 cells and backoff 2e-6 means the tensor weight does not close the budget |
| A3 Continuum enclosures | Codex 2 | new files only | Computable enclosures for obligations 2–4, a small checker, a budget table | Any obligation with no finite computable bound |
| B Tighter multiplier | Codex 3, then Claude | new `zone_opt.py` | A barrier optimizer for the zone dual; then re-optimized multipliers at 64 and 128 cells and richer zones | Must reproduce 15.834058 (16 cells); the old SQP stalled at the PSD wall (113 iterations, 80 s each, 16.29 at 32 zones) |
| C1 Literature | Sonnet subagent | `docs/lit-review/` | Novelty and published designs for the ball | Every claim cites a source that was opened |
| C2 Design floor | Opus agent, pod slot floor | design docs and runs | A non-axisymmetric design above 4.0 | BOR, Meep and grid series as in C18a |
| C3 Review | Opus subagent, last | read only | Adversarial review of the A2 claim chain | Any underbound or unstated assumption |

## Order

1. Start A1, A3 and C1 at once. Bring up one AWS CPU pod for A2 and B.
2. A2 on the pod: 128 fine cells, bases 32 and 64, backoffs 0 and 2e-6, m = 0, 1, 2.
3. B: time one SQP iteration at 64 cells, then decide the ladder.
4. When A1 lands, review its diff, then re-run the CPU regression before any GPU time. Then the
   GPU probe, then the large certificates.
5. When A3 lands, run its checker on the pod and fold the budget into the README.
6. C3 last, on the committed state.

## Limits

- No local heavy compute. Pods go down when their work ends.
- The GPU gate in `docs/3d-plan.md` holds for every GPU run.
- Commits are path-limited, authored as Ian, with no trailers. Nothing is pushed.

## Closing claim (Ian, 2026-11-08)

The writeup should show, where true, that scale is now a money problem: further sizes cost hundreds
to thousands of dollars of compute with existing code. `docs/cost-to-frontier.md` tests this per
method and classifies every wall as money or engineering. The 2D tight 10λ run and a 3D voxel
point (the 1λ cube) are the measurements that decide it.

## Morning summary (2026-11-08 06:40Z)

Ledger $372.86, every pod down. Claude weekly usage 83%.

**3D, the 2008.08168 ball (published 8-shell 20.8; validated single-frequency design 7.0).**
- A centered barrier Newton optimizer (`zone_opt.py`) beats the SQP on every model, but its
  unconstrained optima violate the continuum principal symbol (E34). With E34 imposed it still
  wins: 4 bands, l_max 24, certified 14.945395 / 15.181342 / 15.248861 / 15.266431 on 16–128 cells,
  against SQP 15.834058 and 16.121196 on the same 16- and 32-cell instances. These points also pass
  the radial-interface test. This is the strongest ladder that passes every known necessary
  condition (C21).
- More polar bands help a lot. The 10-band capped layout, after two rounds of interface cuts,
  certifies 12.650528 at 16 cells and passes both necessary tests. Its 32–128-cell and l_max 48
  rungs need re-running with the cuts (about $5 of H100). 24 bands is not yet feasible after 3
  rounds.
- Every value is a certificate of a truncated model. A bound on the ball needs obligation 2 of the
  continuum argument; Codex puts a complete chain at 0.35 below 20.8.
- Design floor: the 6.98 point design is confirmed and a rescaled one reads 7.0 (C18b); the ±1%
  band floor stays 4.007.

**2D.**
- certifier-underflow merged (1a7fb5d9); merged master re-verifies all 22 bundles.
- 10λ: 56.403403 claimed (bundle; one checker, verify2 refuses the corrected dual). The fast
  method also certifies 56.296379 on the 401-cell axis instance.
- The first tight 10λ run (out-of-core, H200, 65 iterations, 16,500 s, on prediction) does not
  certify at ε 1e-10; a rerun at ε about 1e-8 is about $24.
- 14λ needs about 515 GB of host RAM; Runpod B200 pods cap at 283 GB. It needs a big-RAM node.

**Scale.** `docs/cost-to-frontier.md`: the "scale is money" claim holds for 2D at moderate loss to
about 10–14λ (confidence 0.55); past that, multi-GPU, low-loss precision, a second checker, 3D
voxels and the 3D continuum argument are engineering or research. `docs/gpu-engineering-notes.md`
holds the fact base for a GPU-engineering writeup.

**Decisions for Ian.**
1. The ε 1e-8 tight 10λ rerun (about $24, H200).
2. Re-running the capped layout's ladder with interface cuts (about $5, H100).
3. A big-RAM node for the 14λ probe (AWS p5/p6), if the scale claim should be tested at 14λ.

Lost: two capped E34 rungs' run directories (l_max 48 × 64 cells, l_max 64 × 32 cells) went with
the first H100 at its TTL; their values are in the README without artifacts.
