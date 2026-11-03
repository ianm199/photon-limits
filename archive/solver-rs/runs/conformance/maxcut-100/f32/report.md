# runs/conformance/maxcut-100/f32/

instance `maxcut-100`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 17 / 1501 |
| primal objective ⟨F₀,X⟩ | 251.9508844865 |
| dual objective cᵀy (not a bound) | 251.9509022518 |
| final certificate | 251.9509447635 (certified) |
| expected | — |
| pinf / dinf / gap | 1.2e-7 / 1.1e-8 / 3.5e-8 |
| final rank | [15,1] |
| solver wall time | 0.1227 s |
| peak RSS | 5.9 MiB |
| bytes: factors / lbfgs / operator | 6004 / 120080 / 30019 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 3075 | 55598862 | 22.705 | 18.5% |
| spmv_a | 3075 | 3733050 | 2.713 | 2.2% |
| spmv_at | 1518 | 1842852 | 1.491 | 1.2% |
| spmm_s | 1518 | 32265840 | 13.785 | 11.2% |
| lbfgs | 2991 | 174371923 | 51.815 | 42.2% |
| vector | 6008 | 22351196 | 5.874 | 4.8% |
| line_search | 1512 | 2234736 | 1.157 | 0.9% |
| eig | 56 | 252000028 | 21.632 | 17.6% |
| untimed | 0 | 0 | 1.498 | 1.2% |

Per inner iteration: 81.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0110 | certified | 575.8992532374 | 2.9e-6 |
| 10 | 0.0249 | certified | 763.0999831410 | 2.6e0 |
| 15 | 0.0934 | certified | 251.9522299294 | 1.3e-5 |
| 17 | 0.1227 | certified | 251.9509447635 | 2.1e-7 |

chart: runs/conformance/maxcut-100/f32/chart.svg
