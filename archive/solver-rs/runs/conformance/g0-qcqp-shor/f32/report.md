# runs/conformance/g0-qcqp-shor/f32/

instance `g0-qcqp-shor`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 16 / 269 |
| primal objective ⟨F₀,X⟩ | 29.8360581963 |
| dual objective cᵀy (not a bound) | 29.8360532030 |
| final certificate | 29.8360534365 (certified) |
| expected | — |
| pinf / dinf / gap | 8.4e-8 / 2.4e-9 / 8.2e-8 |
| final rank | [5,1] |
| solver wall time | 0.0011 s |
| peak RSS | 5.0 MiB |
| bytes: factors / lbfgs / operator | 216 / 4320 / 3938 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 569 | 394524 | 0.134 | 11.7% |
| spmv_a | 569 | 89902 | 0.058 | 5.1% |
| spmv_at | 276 | 43608 | 0.037 | 3.3% |
| spmm_s | 276 | 228528 | 0.102 | 8.9% |
| lbfgs | 524 | 694062 | 0.155 | 13.5% |
| vector | 1068 | 142884 | 0.097 | 8.5% |
| line_search | 274 | 55896 | 0.088 | 7.7% |
| eig | 42 | 137970 | 0.267 | 23.3% |
| untimed | 0 | 0 | 0.207 | 18.1% |

Per inner iteration: 4.3 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0002 | certified | 35.9470949393 | 2.6e-3 |
| 10 | 0.0004 | certified | 31.9429864020 | 2.3e-3 |
| 15 | 0.0007 | certified | 29.8360640027 | 1.3e-6 |
| 16 | 0.0011 | certified | 29.8360534365 | 2.3e-8 |

chart: runs/conformance/g0-qcqp-shor/f32/chart.svg
