# runs/conformance/lowloss-4/f64-b/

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
| solver wall time | 0.0671 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 728 / 1456 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 10460 | 43627792 | 18.342 | 27.3% |
| spmv_a | 10460 | 20104120 | 9.058 | 13.5% |
| spmv_at | 5192 | 9979024 | 7.706 | 11.5% |
| spmm_s | 5192 | 28047184 | 18.497 | 27.6% |
| lbfgs | 10329 | 35638421 | 6.117 | 9.1% |
| vector | 20676 | 4702880 | 1.784 | 2.7% |
| line_search | 5166 | 475272 | 0.998 | 1.5% |
| eig | 56 | 6804028 | 1.934 | 2.9% |
| untimed | 0 | 0 | 2.668 | 4.0% |

Per inner iteration: 13.0 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0010 | certified | 132413.3906161158 | 4.4e-8 |
| 10 | 0.0016 | certified | 129237.3641266179 | 0.0e0 |
| 15 | 0.0023 | certified | 107585.7582562852 | 2.4e-6 |
| 20 | 0.0182 | certified | 60417268.0108902976 | 0.0e0 |
| 25 | 0.0529 | certified | 13023.0921655455 | 1.3e-5 |
| 27 | 0.0671 | certified | 13023.0921688351 | 1.2e-5 |

chart: runs/conformance/lowloss-4/f64-b/chart.svg
