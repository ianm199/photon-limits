# runs/conformance/maxcut-50/f64-b/

instance `maxcut-50`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 15 / 425 |
| primal objective ⟨F₀,X⟩ | 131.7936294096 |
| dual objective cᵀy (not a bound) | 131.7937201589 |
| final certificate | 131.7937295025 (certified) |
| expected | — |
| pinf / dinf / gap | 9.7e-7 / 6.5e-9 / 3.4e-7 |
| final rank | [11,1] |
| solver wall time | 0.0142 s |
| peak RSS | 5.9 MiB |
| bytes: factors / lbfgs / operator | 4408 / 88160 / 18285 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 883 | 6118086 | 2.346 | 16.5% |
| spmv_a | 883 | 558056 | 0.362 | 2.5% |
| spmv_at | 445 | 281240 | 0.230 | 1.6% |
| spmm_s | 445 | 3661810 | 1.083 | 7.6% |
| lbfgs | 850 | 16216133 | 5.208 | 36.7% |
| vector | 1720 | 2329190 | 0.846 | 6.0% |
| line_search | 430 | 334540 | 0.270 | 1.9% |
| eig | 40 | 22500020 | 3.456 | 24.3% |
| untimed | 0 | 0 | 0.394 | 2.8% |

Per inner iteration: 33.4 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0024 | certified | 273.1939939382 | 3.2e-2 |
| 10 | 0.0065 | certified | 137.2217348209 | 5.3e-2 |
| 15 | 0.0142 | certified | 131.7937295025 | 9.3e-8 |

chart: runs/conformance/maxcut-50/f64-b/chart.svg
