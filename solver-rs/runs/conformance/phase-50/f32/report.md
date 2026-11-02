# runs/conformance/phase-50/f32/

instance `phase-50`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 18 / 927 |
| primal objective ⟨F₀,X⟩ | 413.7090124001 |
| dual objective cᵀy (not a bound) | 413.7086800282 |
| final certificate | 413.7088374708 (certified) |
| expected | — |
| pinf / dinf / gap | 3.1e-7 / 2.9e-8 / 4.0e-7 |
| final rank | [11,1] |
| solver wall time | 0.0738 s |
| peak RSS | 5.9 MiB |
| bytes: factors / lbfgs / operator | 4404 / 88080 / 46621 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1897 | 46457954 | 18.677 | 25.3% |
| spmv_a | 1897 | 3221106 | 4.755 | 6.4% |
| spmv_at | 942 | 1599516 | 1.327 | 1.8% |
| spmm_s | 942 | 28865580 | 8.096 | 11.0% |
| lbfgs | 1846 | 74981319 | 24.128 | 32.7% |
| vector | 3714 | 10179466 | 2.716 | 3.7% |
| line_search | 932 | 725096 | 0.463 | 0.6% |
| eig | 46 | 207000023 | 12.901 | 17.5% |
| untimed | 0 | 0 | 0.754 | 1.0% |

Per inner iteration: 79.6 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0067 | certified | 887.3804745378 | 7.7e-3 |
| 10 | 0.0182 | certified | 433.2050569481 | 1.0e-1 |
| 15 | 0.0493 | certified | 413.7093607568 | 2.4e-6 |
| 18 | 0.0738 | certified | 413.7088374708 | 7.9e-7 |

chart: runs/conformance/phase-50/f32/chart.svg
