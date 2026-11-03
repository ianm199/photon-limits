# runs/conformance/rankdef-30/f32/

instance `rankdef-30`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 13 / 253 |
| primal objective ⟨F₀,X⟩ | 66.5933190190 |
| dual objective cᵀy (not a bound) | 66.5932023426 |
| final certificate | 66.5932080202 (certified) |
| expected | — |
| pinf / dinf / gap | 9.8e-7 / 9.4e-9 / 8.7e-7 |
| final rank | [9,1] |
| solver wall time | 0.0034 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 1084 / 21680 / 8859 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 531 | 1626040 | 0.320 | 9.4% |
| spmv_a | 531 | 191160 | 0.083 | 2.4% |
| spmv_at | 270 | 97200 | 0.059 | 1.7% |
| spmm_s | 270 | 969736 | 0.182 | 5.4% |
| lbfgs | 506 | 4265479 | 1.243 | 36.6% |
| vector | 1029 | 686264 | 0.157 | 4.6% |
| line_search | 257 | 135182 | 0.081 | 2.4% |
| eig | 34 | 4131017 | 1.073 | 31.6% |
| untimed | 0 | 0 | 0.195 | 5.8% |

Per inner iteration: 13.4 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0016 | certified | 128.1056121206 | 1.2e-2 |
| 10 | 0.0026 | certified | 66.5978342259 | 8.6e-5 |
| 13 | 0.0034 | certified | 66.5932080202 | 9.5e-8 |

chart: runs/conformance/rankdef-30/f32/chart.svg
