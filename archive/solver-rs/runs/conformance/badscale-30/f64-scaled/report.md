# runs/conformance/badscale-30/f64-scaled/

instance `badscale-30`, precision f64, complex-native false, row scaling true, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 10 / 176 |
| primal objective ⟨F₀,X⟩ | 75948.6364008744 |
| dual objective cᵀy (not a bound) | 75948.5782139840 |
| final certificate | 75948.5822563088 (certified) |
| expected | — |
| pinf / dinf / gap | 3.8e-8 / 6.4e-9 / 3.8e-7 |
| final rank | [8,1] |
| solver wall time | 0.0020 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 1928 / 38560 / 11029 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 374 | 1131922 | 0.226 | 11.5% |
| spmv_a | 374 | 142120 | 0.056 | 2.9% |
| spmv_at | 190 | 72200 | 0.042 | 2.2% |
| spmm_s | 190 | 685748 | 0.132 | 6.7% |
| lbfgs | 352 | 2758360 | 0.422 | 21.5% |
| vector | 718 | 426048 | 0.116 | 5.9% |
| line_search | 180 | 89640 | 0.049 | 2.5% |
| eig | 28 | 3402014 | 0.787 | 40.1% |
| untimed | 0 | 0 | 0.130 | 6.6% |

Per inner iteration: 11.1 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 76453.9292049338 | 2.2e-2 |
| 10 | 0.0020 | certified | 75948.5822563088 | 1.7e-7 |

chart: runs/conformance/badscale-30/f64-scaled/chart.svg
