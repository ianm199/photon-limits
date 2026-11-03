# runs/conformance/maxcut-50/f32/

instance `maxcut-50`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 15 / 487 |
| primal objective ⟨F₀,X⟩ | 131.7937020284 |
| dual objective cᵀy (not a bound) | 131.7937233380 |
| final certificate | 131.7937284755 (certified) |
| expected | — |
| pinf / dinf / gap | 8.7e-7 / 3.5e-9 / 8.1e-8 |
| final rank | [11,1] |
| solver wall time | 0.0175 s |
| peak RSS | 5.8 MiB |
| bytes: factors / lbfgs / operator | 2204 / 44080 / 15757 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1007 | 6998238 | 2.757 | 15.7% |
| spmv_a | 1007 | 636424 | 0.415 | 2.4% |
| spmv_at | 507 | 320424 | 0.257 | 1.5% |
| spmm_s | 507 | 4180254 | 1.240 | 7.1% |
| lbfgs | 974 | 19119903 | 5.221 | 29.8% |
| vector | 1968 | 2670810 | 0.771 | 4.4% |
| line_search | 492 | 382776 | 0.257 | 1.5% |
| eig | 40 | 22500020 | 6.219 | 35.5% |
| untimed | 0 | 0 | 0.404 | 2.3% |

Per inner iteration: 36.0 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0052 | certified | 273.1939537378 | 3.2e-2 |
| 10 | 0.0090 | certified | 137.2006945949 | 5.2e-2 |
| 15 | 0.0175 | certified | 131.7937284755 | 5.1e-8 |

chart: runs/conformance/maxcut-50/f32/chart.svg
