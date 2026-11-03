# runs/conformance/phase-50/f64-a/

instance `phase-50`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 18 / 665 |
| primal objective ⟨F₀,X⟩ | 413.7090779229 |
| dual objective cᵀy (not a bound) | 413.7088116413 |
| final certificate | 413.7088215115 (certified) |
| expected | — |
| pinf / dinf / gap | 3.1e-7 / 1.5e-9 / 3.2e-7 |
| final rank | [11,1] |
| solver wall time | 0.0732 s |
| peak RSS | 5.8 MiB |
| bytes: factors / lbfgs / operator | 8808 / 176160 / 53413 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1364 | 33357386 | 13.894 | 19.0% |
| spmv_a | 1364 | 2316072 | 6.377 | 8.7% |
| spmv_at | 687 | 1166526 | 1.090 | 1.5% |
| spmm_s | 687 | 21033510 | 9.659 | 13.2% |
| lbfgs | 1330 | 53218953 | 24.149 | 33.0% |
| vector | 2682 | 7347694 | 2.655 | 3.6% |
| line_search | 669 | 520482 | 0.415 | 0.6% |
| eig | 44 | 198000022 | 14.260 | 19.5% |
| untimed | 0 | 0 | 0.701 | 1.0% |

Per inner iteration: 110.1 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0172 | certified | 887.3798366793 | 7.6e-3 |
| 10 | 0.0292 | certified | 433.4040341370 | 1.0e-1 |
| 15 | 0.0640 | certified | 413.7091944369 | 1.6e-6 |
| 18 | 0.0732 | certified | 413.7088215115 | 4.9e-8 |

chart: runs/conformance/phase-50/f64-a/chart.svg
