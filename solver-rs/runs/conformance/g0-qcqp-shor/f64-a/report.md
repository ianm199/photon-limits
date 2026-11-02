# runs/conformance/g0-qcqp-shor/f64-a/

instance `g0-qcqp-shor`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 16 / 135 |
| primal objective ⟨F₀,X⟩ | 29.8360544430 |
| dual objective cᵀy (not a bound) | 29.8360536416 |
| final certificate | 29.8360536416 (certified) |
| expected | — |
| pinf / dinf / gap | 7.5e-8 / 0.0e0 / 1.3e-8 |
| final rank | [5,1] |
| solver wall time | 0.0008 s |
| peak RSS | 4.9 MiB |
| bytes: factors / lbfgs / operator | 432 / 8640 / 4570 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 304 | 208260 | 0.065 | 8.6% |
| spmv_a | 304 | 48032 | 0.024 | 3.2% |
| spmv_at | 157 | 24806 | 0.019 | 2.5% |
| spmm_s | 157 | 129996 | 0.053 | 7.0% |
| lbfgs | 270 | 306450 | 0.058 | 7.7% |
| vector | 562 | 75276 | 0.060 | 7.9% |
| line_search | 141 | 28764 | 0.048 | 6.4% |
| eig | 44 | 144540 | 0.298 | 39.4% |
| untimed | 0 | 0 | 0.130 | 17.2% |

Per inner iteration: 5.6 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0002 | certified | 35.9470938387 | 2.6e-3 |
| 10 | 0.0004 | certified | 31.9429856232 | 2.3e-3 |
| 15 | 0.0007 | certified | 29.8360694187 | 2.1e-6 |
| 16 | 0.0008 | certified | 29.8360536416 | 0.0e0 |

chart: runs/conformance/g0-qcqp-shor/f64-a/chart.svg
