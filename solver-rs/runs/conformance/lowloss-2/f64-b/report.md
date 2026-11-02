# runs/conformance/lowloss-2/f64-b/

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
| solver wall time | 0.0028 s |
| peak RSS | 5.8 MiB |
| bytes: factors / lbfgs / operator | 728 / 8736 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 423 | 1747792 | 0.531 | 19.2% |
| spmv_a | 423 | 813006 | 0.192 | 7.0% |
| spmv_at | 215 | 413230 | 0.219 | 7.9% |
| spmm_s | 215 | 1161430 | 0.478 | 17.3% |
| lbfgs | 401 | 1094457 | 0.170 | 6.1% |
| vector | 817 | 185094 | 0.072 | 2.6% |
| line_search | 203 | 18676 | 0.050 | 1.8% |
| eig | 30 | 3645015 | 0.913 | 33.0% |
| untimed | 0 | 0 | 0.137 | 4.9% |

Per inner iteration: 13.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 1317.0489128172 | 2.3e-5 |
| 10 | 0.0013 | certified | 534.8703945976 | 0.0e0 |
| 13 | 0.0028 | certified | 131.0689119401 | 0.0e0 |

chart: runs/conformance/lowloss-2/f64-b/chart.svg
