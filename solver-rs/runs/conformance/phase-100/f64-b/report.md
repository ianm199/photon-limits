# runs/conformance/phase-100/f64-b/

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
| solver wall time | 0.2044 s |
| peak RSS | 7.8 MiB |
| bytes: factors / lbfgs / operator | 24008 / 480160 / 96385 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1614 | 95278812 | 37.246 | 18.2% |
| spmv_a | 1614 | 4974348 | 2.824 | 1.4% |
| spmv_at | 812 | 2502584 | 3.040 | 1.5% |
| spmm_s | 812 | 59491864 | 16.153 | 7.9% |
| lbfgs | 1574 | 171798911 | 57.852 | 28.3% |
| vector | 3173 | 23424720 | 8.369 | 4.1% |
| line_search | 792 | 1170576 | 0.724 | 0.4% |
| eig | 50 | 1800000025 | 76.332 | 37.3% |
| untimed | 0 | 0 | 1.860 | 0.9% |

Per inner iteration: 259.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0345 | certified | 1792.1213832427 | 2.3e-2 |
| 10 | 0.0820 | certified | 1105.1529153240 | 9.6e-2 |
| 15 | 0.1649 | certified | 790.2269509168 | 2.4e-6 |
| 20 | 0.2044 | certified | 790.2261783203 | 2.5e-8 |

chart: runs/conformance/phase-100/f64-b/chart.svg
