# runs/conformance/g0-maxeig-herm/f64-a/

instance `g0-maxeig-herm`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 10 / 21 |
| primal objective ⟨F₀,X⟩ | 4.3110306010 |
| dual objective cᵀy (not a bound) | 4.3110330568 |
| final certificate | 4.3110330836 (certified) |
| expected | 4.3110330786 |
| pinf / dinf / gap | 2.9e-7 / 2.2e-9 / 2.6e-7 |
| final rank | [2] |
| solver wall time | 0.0002 s |
| peak RSS | 4.9 MiB |
| bytes: factors / lbfgs / operator | 192 / 384 / 5196 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 52 | 21024 | 0.011 | 4.8% |
| spmv_a | 52 | 8736 | 0.003 | 1.4% |
| spmv_at | 31 | 5208 | 0.004 | 1.7% |
| spmm_s | 31 | 16368 | 0.012 | 5.5% |
| lbfgs | 42 | 7320 | 0.005 | 2.1% |
| vector | 94 | 5520 | 0.009 | 3.9% |
| line_search | 21 | 1638 | 0.013 | 5.7% |
| eig | 10 | 155520 | 0.137 | 61.1% |
| untimed | 0 | 0 | 0.031 | 13.9% |

Per inner iteration: 10.6 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 4.3121814479 | 0.0e0 |
| 10 | 0.0002 | certified | 4.3110330836 | 2.7e-8 |

chart: runs/conformance/g0-maxeig-herm/f64-a/chart.svg
