# runs/conformance/lowloss-3/f64-b/

instance `lowloss-3`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 15 / 622 |
| primal objective ⟨F₀,X⟩ | 1302.9643753911 |
| dual objective cᵀy (not a bound) | 1302.9643210565 |
| final certificate | 1302.9766343151 (certified) |
| expected | 1302.9643895346 |
| pinf / dinf / gap | 1.5e-12 / 1.0e-9 / 2.1e-8 |
| final rank | [3,1] |
| solver wall time | 0.0095 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 728 / 14560 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1271 | 5288048 | 3.074 | 32.5% |
| spmv_a | 1271 | 2442862 | 0.873 | 9.2% |
| spmv_at | 637 | 1224314 | 0.787 | 8.3% |
| spmm_s | 637 | 3441074 | 1.846 | 19.5% |
| lbfgs | 1243 | 4230772 | 0.910 | 9.6% |
| vector | 2502 | 568386 | 0.238 | 2.5% |
| line_search | 623 | 57316 | 0.148 | 1.6% |
| eig | 32 | 3888016 | 1.216 | 12.9% |
| untimed | 0 | 0 | 0.360 | 3.8% |

Per inner iteration: 15.2 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0015 | certified | 13217.5977871780 | 0.0e0 |
| 10 | 0.0022 | certified | 11374.3391606463 | 0.0e0 |
| 15 | 0.0095 | certified | 1302.9766343151 | 1.2e-6 |

chart: runs/conformance/lowloss-3/f64-b/chart.svg
