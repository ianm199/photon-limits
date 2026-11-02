# runs/conformance/phase-100/cplx-f32/

instance `phase-100`, precision f32, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 20 / 1192 |
| primal objective ⟨F₀,X⟩ | 790.2272670501 |
| dual objective cᵀy (not a bound) | 790.2260575688 |
| final certificate | 790.2262714740 (certified) |
| expected | — |
| pinf / dinf / gap | 4.3e-7 / 1.5e-8 / 7.6e-7 |
| final rank | [11,1] |
| solver wall time | 0.1800 s |
| peak RSS | 5.6 MiB |
| bytes: factors / lbfgs / operator | 8804 / 176080 / 34127 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2434 | 122732942 | 52.421 | 29.1% |
| spmv_a | 2434 | 4726828 | 2.307 | 1.3% |
| spmv_at | 1209 | 2347878 | 1.563 | 0.9% |
| spmm_s | 1209 | 71108178 | 18.556 | 10.3% |
| lbfgs | 2376 | 199794360 | 57.605 | 32.0% |
| vector | 4775 | 26168718 | 9.836 | 5.5% |
| line_search | 1197 | 1769166 | 0.932 | 0.5% |
| eig | 50 | 900000025 | 35.336 | 19.6% |
| untimed | 0 | 0 | 1.466 | 0.8% |

Per inner iteration: 151.0 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0131 | certified | 1792.6388975938 | 2.1e-2 |
| 10 | 0.0447 | certified | 1105.3765345813 | 9.7e-2 |
| 15 | 0.1209 | certified | 790.2269756771 | 3.9e-6 |
| 20 | 0.1800 | certified | 790.2262714740 | 5.3e-7 |

chart: runs/conformance/phase-100/cplx-f32/chart.svg
