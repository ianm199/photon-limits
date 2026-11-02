# runs/conformance/phase-100/cplx/

instance `phase-100`, precision f64, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 20 / 906 |
| primal objective ⟨F₀,X⟩ | 790.2269800078 |
| dual objective cᵀy (not a bound) | 790.2261684462 |
| final certificate | 790.2261756931 (certified) |
| expected | — |
| pinf / dinf / gap | 3.0e-7 / 3.0e-10 / 5.1e-7 |
| final rank | [11,1] |
| solver wall time | 0.1296 s |
| peak RSS | 6.2 MiB |
| bytes: factors / lbfgs / operator | 17608 / 352160 / 41895 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1848 | 93120074 | 33.470 | 25.8% |
| spmv_a | 1848 | 3588816 | 1.728 | 1.3% |
| spmv_at | 929 | 1804118 | 0.984 | 0.8% |
| spmm_s | 929 | 54598818 | 14.446 | 11.2% |
| lbfgs | 1812 | 149387058 | 49.903 | 38.5% |
| vector | 3647 | 19979506 | 7.243 | 5.6% |
| line_search | 909 | 1343502 | 0.696 | 0.5% |
| eig | 46 | 828000023 | 20.153 | 15.6% |
| untimed | 0 | 0 | 0.930 | 0.7% |

Per inner iteration: 143.0 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0106 | certified | 1792.6389278147 | 2.1e-2 |
| 10 | 0.0471 | certified | 1105.1210415043 | 9.5e-2 |
| 15 | 0.1021 | certified | 790.2268114909 | 1.8e-6 |
| 20 | 0.1296 | certified | 790.2261756931 | 1.8e-8 |

chart: runs/conformance/phase-100/cplx/chart.svg
