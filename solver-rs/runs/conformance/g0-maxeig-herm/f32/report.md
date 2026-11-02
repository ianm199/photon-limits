# runs/conformance/g0-maxeig-herm/f32/

instance `g0-maxeig-herm`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 10 / 21 |
| primal objective ⟨F₀,X⟩ | 4.3110313440 |
| dual objective cᵀy (not a bound) | 4.3110329020 |
| final certificate | 4.3110330836 (certified) |
| expected | 4.3110330786 |
| pinf / dinf / gap | 1.9e-7 / 1.8e-8 / 1.6e-7 |
| final rank | [2] |
| solver wall time | 0.0003 s |
| peak RSS | 4.9 MiB |
| bytes: factors / lbfgs / operator | 96 / 192 / 4524 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 52 | 21024 | 0.014 | 5.2% |
| spmv_a | 52 | 8736 | 0.004 | 1.6% |
| spmv_at | 31 | 5208 | 0.006 | 2.1% |
| spmm_s | 31 | 16368 | 0.013 | 5.1% |
| lbfgs | 42 | 7320 | 0.005 | 1.8% |
| vector | 94 | 5520 | 0.010 | 3.7% |
| line_search | 21 | 1638 | 0.013 | 5.0% |
| eig | 10 | 155520 | 0.162 | 62.4% |
| untimed | 0 | 0 | 0.034 | 13.0% |

Per inner iteration: 12.4 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0002 | certified | 4.3121814322 | 0.0e0 |
| 10 | 0.0003 | certified | 4.3110330836 | 1.8e-7 |

chart: runs/conformance/g0-maxeig-herm/f32/chart.svg
