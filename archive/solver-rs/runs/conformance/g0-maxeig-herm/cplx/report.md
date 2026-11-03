# runs/conformance/g0-maxeig-herm/cplx/

instance `g0-maxeig-herm`, precision f64, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 10 / 28 |
| primal objective ⟨F₀,X⟩ | 4.3110365405 |
| dual objective cᵀy (not a bound) | 4.3110329508 |
| final certificate | 4.3110330836 (certified) |
| expected | 4.3110330786 |
| pinf / dinf / gap | 4.0e-7 / 1.3e-8 / 3.7e-7 |
| final rank | [2] |
| solver wall time | 0.0002 s |
| peak RSS | 5.0 MiB |
| bytes: factors / lbfgs / operator | 192 / 1152 / 2292 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 66 | 31584 | 0.009 | 4.0% |
| spmv_a | 66 | 7128 | 0.004 | 1.6% |
| spmv_at | 38 | 4104 | 0.004 | 1.8% |
| spmm_s | 38 | 21888 | 0.008 | 3.5% |
| lbfgs | 56 | 11424 | 0.006 | 2.7% |
| vector | 122 | 7200 | 0.013 | 6.0% |
| line_search | 28 | 2184 | 0.015 | 6.7% |
| eig | 10 | 77760 | 0.126 | 56.6% |
| untimed | 0 | 0 | 0.038 | 17.0% |

Per inner iteration: 7.9 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 4.3110330836 | 7.7e-3 |
| 10 | 0.0002 | certified | 4.3110330836 | 1.3e-7 |

chart: runs/conformance/g0-maxeig-herm/cplx/chart.svg
