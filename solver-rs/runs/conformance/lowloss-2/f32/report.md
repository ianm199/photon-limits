# runs/conformance/lowloss-2/f32/

instance `lowloss-2`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 15 / 527 |
| primal objective ⟨F₀,X⟩ | 131.0682337535 |
| dual objective cᵀy (not a bound) | 131.0684426325 |
| final certificate | 131.0690105193 (certified) |
| expected | 131.0689117096 |
| pinf / dinf / gap | 4.1e-9 / 8.6e-8 / 7.9e-7 |
| final rank | [3,1] |
| solver wall time | 0.0052 s |
| peak RSS | 5.8 MiB |
| bytes: factors / lbfgs / operator | 364 / 7280 / 38973 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1079 | 4486744 | 1.449 | 27.9% |
| spmv_a | 1079 | 2073838 | 0.487 | 9.4% |
| spmv_at | 492 | 945624 | 0.500 | 9.6% |
| spmm_s | 492 | 2657784 | 1.086 | 20.9% |
| lbfgs | 1003 | 2188823 | 0.299 | 5.7% |
| vector | 2019 | 454090 | 0.149 | 2.9% |
| line_search | 528 | 48576 | 0.104 | 2.0% |
| eig | 32 | 3888016 | 0.863 | 16.6% |
| untimed | 0 | 0 | 0.266 | 5.1% |

Per inner iteration: 9.9 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 1317.0486522814 | 2.4e-5 |
| 10 | 0.0012 | certified | 534.8705305813 | 0.0e0 |
| 15 | 0.0052 | certified | 131.0690105193 | 5.7e-7 |

chart: runs/conformance/lowloss-2/f32/chart.svg
