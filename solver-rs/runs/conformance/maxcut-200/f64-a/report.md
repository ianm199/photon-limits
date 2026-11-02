# runs/conformance/maxcut-200/f64-a/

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
| solver wall time | 0.3268 s |
| peak RSS | 7.7 MiB |
| bytes: factors / lbfgs / operator | 33608 / 672160 / 67987 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2933 | 137533030 | 52.238 | 16.0% |
| spmv_a | 2933 | 6974674 | 4.290 | 1.3% |
| spmv_at | 1458 | 3467124 | 2.493 | 0.8% |
| spmm_s | 1458 | 79965500 | 21.326 | 6.5% |
| lbfgs | 2862 | 460118267 | 149.386 | 45.7% |
| vector | 5751 | 57301564 | 18.732 | 5.7% |
| line_search | 1443 | 4152954 | 1.882 | 0.6% |
| eig | 54 | 1944000027 | 74.541 | 22.8% |
| untimed | 0 | 0 | 1.867 | 0.6% |

Per inner iteration: 228.3 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0452 | certified | 1237.3785932799 | 1.2e-2 |
| 10 | 0.1366 | certified | 768.3523101720 | 8.9e-2 |
| 15 | 0.3268 | certified | 494.2782348719 | 3.0e-7 |

chart: runs/conformance/maxcut-200/f64-a/chart.svg
