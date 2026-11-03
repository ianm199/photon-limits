# runs/conformance/lowloss-3/f32/

instance `lowloss-3`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | stalled |
| outer / inner iterations | 31 / 1218 |
| primal objective ⟨F₀,X⟩ | 0.0000000000 |
| dual objective cᵀy (not a bound) | -17166231.3565109335 |
| final certificate | 171542167578.4240417480 (certified) |
| expected | 1302.9643895346 |
| pinf / dinf / gap | 1.0e-4 / 2.6e6 / 1.0e0 |
| final rank | [3,1] |
| solver wall time | 0.0130 s |
| peak RSS | 5.8 MiB |
| bytes: factors / lbfgs / operator | 364 / 728 / 38973 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2483 | 10333192 | 3.617 | 27.8% |
| spmv_a | 2483 | 4772326 | 1.261 | 9.7% |
| spmv_at | 1168 | 2244896 | 1.330 | 10.2% |
| spmm_s | 1168 | 6309536 | 2.704 | 20.8% |
| lbfgs | 2355 | 5498584 | 0.779 | 6.0% |
| vector | 4726 | 1067066 | 0.359 | 2.8% |
| line_search | 1218 | 112056 | 0.260 | 2.0% |
| eig | 62 | 7533031 | 2.034 | 15.6% |
| untimed | 0 | 0 | 0.679 | 5.2% |

Per inner iteration: 10.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0008 | certified | 13217.5879424593 | 0.0e0 |
| 10 | 0.0021 | certified | 11374.3825584114 | 0.0e0 |
| 15 | 0.0051 | certified | 4797.4024433774 | 3.5e0 |
| 20 | 0.0070 | certified | 152149.0635243573 | 1.5e2 |
| 25 | 0.0126 | certified | 1183339551.3475749493 | 1.2e5 |
| 30 | 0.0129 | certified | 85010699374.1946105957 | 8.5e6 |
| 31 | 0.0130 | certified | 171542167578.4240417480 | 1.7e7 |

chart: runs/conformance/lowloss-3/f32/chart.svg
