# runs/conformance/maxcut-200/f64-b/

instance `maxcut-200`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 15 / 1431 |
| primal objective ⟨F₀,X⟩ | 494.2780172727 |
| dual objective cᵀy (not a bound) | 494.2781164303 |
| final certificate | 494.2782348719 (certified) |
| expected | — |
| pinf / dinf / gap | 8.0e-7 / 1.2e-8 / 1.0e-7 |
| final rank | [21,1] |
| solver wall time | 0.3335 s |
| peak RSS | 7.6 MiB |
| bytes: factors / lbfgs / operator | 33608 / 672160 / 67987 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2933 | 137533030 | 53.839 | 16.1% |
| spmv_a | 2933 | 6974674 | 4.474 | 1.3% |
| spmv_at | 1458 | 3467124 | 2.645 | 0.8% |
| spmm_s | 1458 | 79965500 | 22.216 | 6.7% |
| lbfgs | 2862 | 460118267 | 154.419 | 46.3% |
| vector | 5751 | 57301564 | 18.762 | 5.6% |
| line_search | 1443 | 4152954 | 1.897 | 0.6% |
| eig | 54 | 1944000027 | 70.172 | 21.0% |
| untimed | 0 | 0 | 5.070 | 1.5% |

Per inner iteration: 233.0 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0365 | certified | 1237.3785932799 | 1.2e-2 |
| 10 | 0.1348 | certified | 768.3523101720 | 8.9e-2 |
| 15 | 0.3335 | certified | 494.2782348719 | 3.0e-7 |

chart: runs/conformance/maxcut-200/f64-b/chart.svg
