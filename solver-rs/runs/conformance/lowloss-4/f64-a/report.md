# runs/conformance/lowloss-4/f64-a/

instance `lowloss-4`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 27 / 5165 |
| primal objective ⟨F₀,X⟩ | 13021.8679013462 |
| dual objective cᵀy (not a bound) | 13021.8517133051 |
| final certificate | 13023.0921688351 (certified) |
| expected | 13021.8679013820 |
| pinf / dinf / gap | 1.6e-15 / 2.4e-8 / 6.2e-7 |
| final rank | [3,1] |
| solver wall time | 0.0595 s |
| peak RSS | 5.5 MiB |
| bytes: factors / lbfgs / operator | 728 / 1456 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 10460 | 43627792 | 18.986 | 31.9% |
| spmv_a | 10460 | 20104120 | 5.423 | 9.1% |
| spmv_at | 5192 | 9979024 | 5.749 | 9.7% |
| spmm_s | 5192 | 28047184 | 13.105 | 22.0% |
| lbfgs | 10329 | 35638421 | 6.063 | 10.2% |
| vector | 20676 | 4702880 | 1.604 | 2.7% |
| line_search | 5166 | 475272 | 0.961 | 1.6% |
| eig | 56 | 6804028 | 5.153 | 8.7% |
| untimed | 0 | 0 | 2.500 | 4.2% |

Per inner iteration: 11.5 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0012 | certified | 132413.3906161158 | 4.4e-8 |
| 10 | 0.0018 | certified | 129237.3641266179 | 0.0e0 |
| 15 | 0.0028 | certified | 107585.7582562852 | 2.4e-6 |
| 20 | 0.0173 | certified | 60417268.0108902976 | 0.0e0 |
| 25 | 0.0506 | certified | 13023.0921655455 | 1.3e-5 |
| 27 | 0.0595 | certified | 13023.0921688351 | 1.2e-5 |

chart: runs/conformance/lowloss-4/f64-a/chart.svg
