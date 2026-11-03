# G5b: our certified LDOS bounds against Princeton's (2504.10469)

> Archived 2026-11-03, unfinished: its placeholders were never filled. The comparison with Princeton is in docs/l1-ldos-route.md ("Against Princeton"), docs/correctness-audit.md ("Follow-up 2") and docs/gcd-certified-ldos.md.

Reference values come from `docs/g5b-princeton-reference.md`. They are read
from the raster Fig. 2a, and the paper reports one run time, at L = 4 λ, with
no hardware.

## Matched sizes

| L / λ | Pixels | Their bound η (Fig. 2a) | Their time | Our certified η | Our solver, hardware | Our wall time | Our cost |
|---:|---:|---:|---|---:|---|---:|---:|
| 0.5 | 400 | 1.66 ± 0.03 | not reported | **1.653806** | CSDP 6.1.1, c8a.4xlarge (3 threads) | 466 s | $0.11 |
| 0.5 | 400 | | | 1.654020 | cuLoRADS 1.1.0 `--phase2Tol 1e-10`, L4 | 1,352 s | $0.31 |
| 1 | 1,600 | 4.4 ± 0.1 | not reported | L1_IMCHI4_RESULT | cuLoRADS 1.1.0, L4 | L1_IMCHI4_TIME | L1_IMCHI4_COST |
| 2 | 6,400 | 235 ± 10 | not reported | not attempted (dense SDPA file 15 GB; see below) | | | |
| 3 | 14,400 | 782 ± 15 | not reported | not attempted (75 GB) | | | |
| 4 | 25,600 | 1,300 ± 40 (the Fig. 5 timing study shows 864) | GCD: 3,751 s; per-pixel route (1,024 constraints): 42,411 s; hardware unknown | none | | | |

Control at Im χ = 1e-2 (no published value): L1_IMCHI2_ROW

Cost is wall time × the on-demand price of the whole instance (c8a.4xlarge
$0.8622/h; g6.xlarge $0.8048/h). The CSDP pod ran five solves at once, so the
true per-solve cost is about a fifth of the figure shown.

## What limits us

- **Certification cost R grows with L at low loss.** Rotating the
  normalization helps only at 0.5 λ. Above that, the best direction is θ = 0,
  pinned at λ_min = Im χ/|χ|². At Im χ = 1e-4, R is 1.25e6 at 0.5 λ, 6.6e9 at
  1 λ, 3.7e10 at 2 λ and 8.2e10 at 3 λ (`docs/g6a-frontier-plan.md`). The
  certifier pays R × |negative eigenvalue|. At 3 λ, a margin of 1e-3 needs
  the dual's negative eigenvalue below 1e-14.
- **The dense file grows as N².** About 8N² nonzeros: 58 MB at 0.5 λ, 1 GB at
  1 λ, 15 GB at 2 λ. The field form is sparse but failed twice: no positive
  definite normalization direction, and solver "Numerical Error". It is now
  research only. Larger L needs the matrix-free path of G6a.
- **CSDP stops at 0.5 λ.** At 1 λ (n = m = 3,201) the Schur complement step
  makes each interior-point iteration about 64 times the 0.5 λ cost, roughly
  8 minutes, so a full solve would take hours.

## Scaling of our time against n

We have certified times at only two sizes, both cuLoRADS on the same L4:
TIME_FIT. Two points do not make a fit worth quoting. CSDP has a single size.

## Verdict

VERDICT
