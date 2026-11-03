# runs/conformance/lowloss-3/f64-a/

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
| solver wall time | 0.0079 s |
| peak RSS | 5.9 MiB |
| bytes: factors / lbfgs / operator | 728 / 14560 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1271 | 5288048 | 1.719 | 21.7% |
| spmv_a | 1271 | 2442862 | 0.622 | 7.9% |
| spmv_at | 637 | 1224314 | 0.693 | 8.8% |
| spmm_s | 637 | 3441074 | 1.513 | 19.1% |
| lbfgs | 1243 | 4230772 | 1.684 | 21.3% |
| vector | 2502 | 568386 | 0.203 | 2.6% |
| line_search | 623 | 57316 | 0.140 | 1.8% |
| eig | 32 | 3888016 | 1.004 | 12.7% |
| untimed | 0 | 0 | 0.335 | 4.2% |

Per inner iteration: 12.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0009 | certified | 13217.5977871780 | 0.0e0 |
| 10 | 0.0016 | certified | 11374.3391606463 | 0.0e0 |
| 15 | 0.0079 | certified | 1302.9766343151 | 1.2e-6 |

chart: runs/conformance/lowloss-3/f64-a/chart.svg
