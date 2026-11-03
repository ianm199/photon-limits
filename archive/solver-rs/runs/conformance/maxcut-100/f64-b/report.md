# runs/conformance/maxcut-100/f64-b/

instance `maxcut-100`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 16 / 1081 |
| primal objective ⟨F₀,X⟩ | 251.9508071828 |
| dual objective cᵀy (not a bound) | 251.9509354238 |
| final certificate | 251.9509987302 (certified) |
| expected | — |
| pinf / dinf / gap | 5.0e-7 / 1.7e-8 / 2.5e-7 |
| final rank | [15,1] |
| solver wall time | 0.1064 s |
| peak RSS | 5.6 MiB |
| bytes: factors / lbfgs / operator | 12008 / 240160 / 34875 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2223 | 40052986 | 15.165 | 14.3% |
| spmv_a | 2223 | 2698722 | 2.057 | 1.9% |
| spmv_at | 1107 | 1343898 | 1.111 | 1.0% |
| spmm_s | 1107 | 23461398 | 5.964 | 5.6% |
| lbfgs | 2162 | 126595093 | 55.223 | 51.9% |
| vector | 4349 | 16143060 | 8.439 | 7.9% |
| line_search | 1091 | 1612498 | 0.810 | 0.8% |
| eig | 52 | 234000026 | 16.342 | 15.4% |
| untimed | 0 | 0 | 1.261 | 1.2% |

Per inner iteration: 98.4 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0087 | certified | 575.8992429359 | 4.2e-7 |
| 10 | 0.0244 | certified | 763.1028293035 | 2.6e0 |
| 15 | 0.1017 | certified | 251.9512278528 | 2.2e-6 |
| 16 | 0.1064 | certified | 251.9509987302 | 3.2e-7 |

chart: runs/conformance/maxcut-100/f64-b/chart.svg
