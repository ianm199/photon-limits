# runs/conformance/phase-100/f32/

instance `phase-100`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 19 / 1078 |
| primal objective ⟨F₀,X⟩ | 790.2277847611 |
| dual objective cᵀy (not a bound) | 790.2262652841 |
| final certificate | 790.2262652841 (certified) |
| expected | — |
| pinf / dinf / gap | 7.6e-7 / 0.0e0 / 9.6e-7 |
| final rank | [15,1] |
| solver wall time | 0.2525 s |
| peak RSS | 7.5 MiB |
| bytes: factors / lbfgs / operator | 12004 / 240080 / 84057 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2216 | 131340006 | 53.510 | 21.2% |
| spmv_a | 2216 | 6829712 | 6.659 | 2.6% |
| spmv_at | 1102 | 3396364 | 2.791 | 1.1% |
| spmm_s | 1102 | 81068444 | 34.932 | 13.8% |
| lbfgs | 2152 | 244444118 | 69.703 | 27.6% |
| vector | 4331 | 32097610 | 8.478 | 3.4% |
| line_search | 1087 | 1606586 | 0.845 | 0.3% |
| eig | 56 | 2016000028 | 74.358 | 29.4% |
| untimed | 0 | 0 | 1.228 | 0.5% |

Per inner iteration: 234.2 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0301 | certified | 1792.1214412123 | 2.3e-2 |
| 10 | 0.0734 | certified | 1105.6008324053 | 9.7e-2 |
| 15 | 0.1727 | certified | 790.2272540917 | 0.0e0 |
| 19 | 0.2525 | certified | 790.2262652841 | 0.0e0 |

chart: runs/conformance/phase-100/f32/chart.svg
