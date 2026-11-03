# runs/conformance/g0-lp-minimax/f32/

instance `g0-lp-minimax`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 8 / 24 |
| primal objective ⟨F₀,X⟩ | 2.3750000000 |
| dual objective cᵀy (not a bound) | 2.3749999766 |
| final certificate | 2.3750000079 (certified) |
| expected | 2.3750000000 |
| pinf / dinf / gap | 3.1e-8 / 3.7e-9 / 4.1e-9 |
| final rank | [1] |
| solver wall time | 0.0001 s |
| peak RSS | 4.6 MiB |
| bytes: factors / lbfgs / operator | 56 / 224 / 1558 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 74 | 2912 | 0.006 | 5.1% |
| spmv_a | 74 | 6216 | 0.004 | 3.7% |
| spmv_at | 38 | 3192 | 0.003 | 2.7% |
| spmm_s | 38 | 1064 | 0.006 | 5.6% |
| lbfgs | 48 | 7056 | 0.007 | 5.6% |
| vector | 110 | 3752 | 0.012 | 10.6% |
| line_search | 30 | 2760 | 0.018 | 15.9% |
| eig | 14 | 196 | 0.002 | 1.6% |
| untimed | 0 | 0 | 0.057 | 49.4% |

Per inner iteration: 4.8 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 2.3792931663 | 5.4e-8 |
| 8 | 0.0001 | certified | 2.3750000079 | 3.1e-8 |

chart: runs/conformance/g0-lp-minimax/f32/chart.svg
