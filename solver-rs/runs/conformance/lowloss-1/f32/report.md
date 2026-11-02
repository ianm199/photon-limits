# runs/conformance/lowloss-1/f32/

instance `lowloss-1`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 12 / 140 |
| primal objective ⟨F₀,X⟩ | 13.8371121259 |
| dual objective cᵀy (not a bound) | 13.8370881530 |
| final certificate | 13.8370881530 (certified) |
| expected | 13.8370852216 |
| pinf / dinf / gap | 2.6e-8 / 0.0e0 / 8.4e-7 |
| final rank | [3,1] |
| solver wall time | 0.0025 s |
| peak RSS | 5.8 MiB |
| bytes: factors / lbfgs / operator | 364 / 728 / 38973 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 299 | 1231272 | 0.516 | 20.7% |
| spmv_a | 299 | 574678 | 0.163 | 6.6% |
| spmv_at | 142 | 272924 | 0.183 | 7.4% |
| spmm_s | 142 | 767084 | 0.353 | 14.2% |
| lbfgs | 268 | 421876 | 0.073 | 2.9% |
| vector | 548 | 123032 | 0.059 | 2.4% |
| line_search | 142 | 13064 | 0.048 | 1.9% |
| eig | 28 | 3402014 | 0.955 | 38.4% |
| untimed | 0 | 0 | 0.135 | 5.4% |

Per inner iteration: 17.8 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0006 | certified | 103.7629563397 | 0.0e0 |
| 10 | 0.0016 | certified | 13.8371063551 | 3.2e-6 |
| 12 | 0.0025 | certified | 13.8370881530 | 0.0e0 |

chart: runs/conformance/lowloss-1/f32/chart.svg
