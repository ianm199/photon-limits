# runs/conformance/lowloss-1/f32-scaled/

instance `lowloss-1`, precision f32, complex-native false, row scaling true, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 15 / 354 |
| primal objective ⟨F₀,X⟩ | 13.8370714680 |
| dual objective cᵀy (not a bound) | 13.8370735645 |
| final certificate | 13.8371138878 (certified) |
| expected | 13.8370852216 |
| pinf / dinf / gap | 1.0e-8 / 6.2e-8 / 7.3e-8 |
| final rank | [3,1] |
| solver wall time | 0.0045 s |
| peak RSS | 5.4 MiB |
| bytes: factors / lbfgs / operator | 364 / 7280 / 38973 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 731 | 3032112 | 1.116 | 24.7% |
| spmv_a | 731 | 1404982 | 0.367 | 8.1% |
| spmv_at | 340 | 653480 | 0.408 | 9.0% |
| spmm_s | 340 | 1836680 | 0.838 | 18.5% |
| lbfgs | 678 | 1470378 | 0.223 | 4.9% |
| vector | 1370 | 308308 | 0.126 | 2.8% |
| line_search | 355 | 32660 | 0.088 | 2.0% |
| eig | 32 | 3888016 | 1.117 | 24.7% |
| untimed | 0 | 0 | 0.237 | 5.2% |

Per inner iteration: 12.8 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 144.1970688809 | 2.9e-3 |
| 10 | 0.0015 | certified | 14.0875048796 | 0.0e0 |
| 15 | 0.0045 | certified | 13.8371138878 | 4.2e-7 |

chart: runs/conformance/lowloss-1/f32-scaled/chart.svg
