# runs/conformance/g0-lp-minimax/f64-b/

instance `g0-lp-minimax`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 8 / 24 |
| primal objective ⟨F₀,X⟩ | 2.3749998970 |
| dual objective cᵀy (not a bound) | 2.3749999744 |
| final certificate | 2.3750000300 (certified) |
| expected | 2.3750000000 |
| pinf / dinf / gap | 2.8e-8 / 7.1e-9 / 1.3e-8 |
| final rank | [1] |
| solver wall time | 0.0001 s |
| peak RSS | 4.7 MiB |
| bytes: factors / lbfgs / operator | 112 / 448 / 1894 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 74 | 2912 | 0.005 | 5.4% |
| spmv_a | 74 | 6216 | 0.004 | 4.0% |
| spmv_at | 38 | 3192 | 0.002 | 2.7% |
| spmm_s | 38 | 1064 | 0.005 | 5.6% |
| lbfgs | 48 | 7056 | 0.005 | 5.5% |
| vector | 110 | 3752 | 0.011 | 11.9% |
| line_search | 30 | 2760 | 0.016 | 17.6% |
| eig | 14 | 196 | 0.002 | 1.9% |
| untimed | 0 | 0 | 0.041 | 45.4% |

Per inner iteration: 3.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 2.3792935424 | 4.4e-9 |
| 8 | 0.0001 | certified | 2.3750000300 | 5.6e-8 |

chart: runs/conformance/g0-lp-minimax/f64-b/chart.svg
