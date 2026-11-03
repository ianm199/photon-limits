# runs/conformance/phase-50/f64-b/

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
| solver wall time | 0.0666 s |
| peak RSS | 6.0 MiB |
| bytes: factors / lbfgs / operator | 8808 / 176160 / 53413 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1364 | 33357386 | 16.849 | 25.3% |
| spmv_a | 1364 | 2316072 | 1.362 | 2.0% |
| spmv_at | 687 | 1166526 | 1.186 | 1.8% |
| spmm_s | 687 | 21033510 | 6.786 | 10.2% |
| lbfgs | 1330 | 53218953 | 17.755 | 26.7% |
| vector | 2682 | 7347694 | 2.631 | 3.9% |
| line_search | 669 | 520482 | 0.384 | 0.6% |
| eig | 44 | 198000022 | 14.749 | 22.1% |
| untimed | 0 | 0 | 4.904 | 7.4% |

Per inner iteration: 100.2 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0071 | certified | 887.3798366793 | 7.6e-3 |
| 10 | 0.0181 | certified | 433.4040341370 | 1.0e-1 |
| 15 | 0.0570 | certified | 413.7091944369 | 1.6e-6 |
| 18 | 0.0666 | certified | 413.7088215115 | 4.9e-8 |

chart: runs/conformance/phase-50/f64-b/chart.svg
