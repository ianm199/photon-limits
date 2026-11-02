# runs/conformance/lowloss-1/f64-b/

instance `lowloss-1`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 12 / 81 |
| primal objective ⟨F₀,X⟩ | 13.8370851996 |
| dual objective cᵀy (not a bound) | 13.8370852232 |
| final certificate | 13.8370864906 (certified) |
| expected | 13.8370852216 |
| pinf / dinf / gap | 1.7e-11 / 2.1e-11 / 8.3e-10 |
| final rank | [3,1] |
| solver wall time | 0.0017 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 728 / 5824 / 46661 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 180 | 734296 | 0.211 | 12.5% |
| spmv_a | 180 | 345960 | 0.081 | 4.8% |
| spmv_at | 95 | 182590 | 0.094 | 5.6% |
| spmm_s | 95 | 513190 | 0.220 | 13.0% |
| lbfgs | 162 | 253071 | 0.044 | 2.6% |
| vector | 338 | 76258 | 0.039 | 2.3% |
| line_search | 83 | 7636 | 0.032 | 1.9% |
| eig | 28 | 3402014 | 0.878 | 51.8% |
| untimed | 0 | 0 | 0.096 | 5.7% |

Per inner iteration: 20.9 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0006 | certified | 103.7630345578 | 0.0e0 |
| 10 | 0.0014 | certified | 13.8371482906 | 0.0e0 |
| 12 | 0.0017 | certified | 13.8370864906 | 1.3e-8 |

chart: runs/conformance/lowloss-1/f64-b/chart.svg
