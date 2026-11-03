# runs/conformance/phase-100/f64-a/

instance `phase-100`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 20 / 787 |
| primal objective ⟨F₀,X⟩ | 790.2269055496 |
| dual objective cᵀy (not a bound) | 790.2261684513 |
| final certificate | 790.2261783203 (certified) |
| expected | — |
| pinf / dinf / gap | 2.6e-7 / 4.9e-10 / 4.7e-7 |
| final rank | [15,1] |
| solver wall time | 0.2072 s |
| peak RSS | 7.5 MiB |
| bytes: factors / lbfgs / operator | 24008 / 480160 / 96385 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1614 | 95278812 | 39.072 | 18.9% |
| spmv_a | 1614 | 4974348 | 4.716 | 2.3% |
| spmv_at | 812 | 2502584 | 2.112 | 1.0% |
| spmm_s | 812 | 59491864 | 13.967 | 6.7% |
| lbfgs | 1574 | 171798911 | 58.927 | 28.4% |
| vector | 3173 | 23424720 | 7.676 | 3.7% |
| line_search | 792 | 1170576 | 0.663 | 0.3% |
| eig | 50 | 1800000025 | 79.137 | 38.2% |
| untimed | 0 | 0 | 0.978 | 0.5% |

Per inner iteration: 263.3 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0404 | certified | 1792.1213832427 | 2.3e-2 |
| 10 | 0.0908 | certified | 1105.1529153240 | 9.6e-2 |
| 15 | 0.1709 | certified | 790.2269509168 | 2.4e-6 |
| 20 | 0.2072 | certified | 790.2261783203 | 2.5e-8 |

chart: runs/conformance/phase-100/f64-a/chart.svg
