# runs/conformance/lowloss-2/f64-a/

instance `lowloss-2`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 13 / 201 |
| primal objective ⟨F₀,X⟩ | 131.0689484250 |
| dual objective cᵀy (not a bound) | 131.0689119401 |
| final certificate | 131.0689119401 (certified) |
| expected | 131.0689117096 |
| pinf / dinf / gap | 3.1e-10 / 0.0e0 / 1.4e-7 |
| final rank | [3,1] |
| solver wall time | 0.0029 s |
| peak RSS | 5.9 MiB |
| bytes: factors / lbfgs / operator | 728 / 8736 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 423 | 1747792 | 0.573 | 19.7% |
| spmv_a | 423 | 813006 | 0.209 | 7.2% |
| spmv_at | 215 | 413230 | 0.236 | 8.1% |
| spmm_s | 215 | 1161430 | 0.515 | 17.7% |
| lbfgs | 401 | 1094457 | 0.183 | 6.3% |
| vector | 817 | 185094 | 0.076 | 2.6% |
| line_search | 203 | 18676 | 0.054 | 1.9% |
| eig | 30 | 3645015 | 0.914 | 31.4% |
| untimed | 0 | 0 | 0.150 | 5.2% |

Per inner iteration: 14.5 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 1317.0489128172 | 2.3e-5 |
| 10 | 0.0013 | certified | 534.8703945976 | 0.0e0 |
| 13 | 0.0029 | certified | 131.0689119401 | 0.0e0 |

chart: runs/conformance/lowloss-2/f64-a/chart.svg
