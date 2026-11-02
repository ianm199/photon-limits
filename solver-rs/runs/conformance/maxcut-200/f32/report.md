# runs/conformance/maxcut-200/f32/

instance `maxcut-200`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 18 / 1518 |
| primal objective ⟨F₀,X⟩ | 494.2785732563 |
| dual objective cᵀy (not a bound) | 494.2781585494 |
| final certificate | 494.2781691712 (certified) |
| expected | — |
| pinf / dinf / gap | 9.9e-8 / 9.7e-10 / 4.2e-7 |
| final rank | [21,1] |
| solver wall time | 0.3416 s |
| peak RSS | 7.7 MiB |
| bytes: factors / lbfgs / operator | 16804 / 336080 / 58475 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 3113 | 147831594 | 57.845 | 16.9% |
| spmv_a | 3113 | 7402714 | 4.897 | 1.4% |
| spmv_at | 1534 | 3647852 | 2.746 | 0.8% |
| spmm_s | 1534 | 85191028 | 22.885 | 6.7% |
| lbfgs | 3021 | 475798872 | 140.639 | 41.2% |
| vector | 6070 | 61181946 | 15.749 | 4.6% |
| line_search | 1531 | 4406218 | 2.142 | 0.6% |
| eig | 62 | 2232000031 | 92.706 | 27.1% |
| untimed | 0 | 0 | 1.991 | 0.6% |

Per inner iteration: 225.0 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0439 | certified | 1237.3158401266 | 1.2e-2 |
| 10 | 0.1405 | certified | 768.3526125622 | 8.9e-2 |
| 15 | 0.2916 | certified | 494.2781860918 | 2.8e-7 |
| 18 | 0.3416 | certified | 494.2781691712 | 2.7e-8 |

chart: runs/conformance/maxcut-200/f32/chart.svg
