# runs/conformance/g0-maxeig-herm/cplx-f32/

instance `g0-maxeig-herm`, precision f32, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 10 / 29 |
| primal objective ⟨F₀,X⟩ | 4.3110414784 |
| dual objective cᵀy (not a bound) | 4.3110330687 |
| final certificate | 4.3110330836 (certified) |
| expected | 4.3110330786 |
| pinf / dinf / gap | 9.8e-7 / 1.0e-9 / 8.7e-7 |
| final rank | [2] |
| solver wall time | 0.0002 s |
| peak RSS | 5.0 MiB |
| bytes: factors / lbfgs / operator | 96 / 768 / 1860 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 68 | 32592 | 0.008 | 3.8% |
| spmv_a | 68 | 7344 | 0.003 | 1.4% |
| spmv_at | 39 | 4212 | 0.003 | 1.5% |
| spmm_s | 39 | 22464 | 0.007 | 3.5% |
| lbfgs | 58 | 12120 | 0.006 | 2.8% |
| vector | 126 | 7440 | 0.011 | 5.3% |
| line_search | 29 | 2262 | 0.014 | 7.2% |
| eig | 10 | 77760 | 0.109 | 55.1% |
| untimed | 0 | 0 | 0.038 | 19.3% |

Per inner iteration: 6.8 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 4.3110330836 | 7.7e-3 |
| 10 | 0.0002 | certified | 4.3110330836 | 1.5e-8 |

chart: runs/conformance/g0-maxeig-herm/cplx-f32/chart.svg
