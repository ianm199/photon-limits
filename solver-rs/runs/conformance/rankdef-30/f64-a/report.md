# runs/conformance/rankdef-30/f64-a/

instance `rankdef-30`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 14 / 256 |
| primal objective ⟨F₀,X⟩ | 66.5932228613 |
| dual objective cᵀy (not a bound) | 66.5932065002 |
| final certificate | 66.5932074851 (certified) |
| expected | — |
| pinf / dinf / gap | 2.4e-7 / 1.5e-9 / 1.2e-7 |
| final rank | [9,1] |
| solver wall time | 0.0030 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 2168 / 43360 / 10299 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 538 | 1646940 | 0.366 | 12.1% |
| spmv_a | 538 | 193680 | 0.087 | 2.9% |
| spmv_at | 274 | 98640 | 0.061 | 2.0% |
| spmm_s | 274 | 984288 | 0.218 | 7.2% |
| lbfgs | 512 | 4215344 | 0.698 | 23.2% |
| vector | 1042 | 694936 | 0.192 | 6.4% |
| line_search | 260 | 136760 | 0.091 | 3.0% |
| eig | 36 | 4374018 | 1.109 | 36.8% |
| untimed | 0 | 0 | 0.190 | 6.3% |

Per inner iteration: 11.8 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 128.1056058560 | 1.2e-2 |
| 10 | 0.0021 | certified | 66.5965438611 | 1.7e-5 |
| 14 | 0.0030 | certified | 66.5932074851 | 1.6e-8 |

chart: runs/conformance/rankdef-30/f64-a/chart.svg
