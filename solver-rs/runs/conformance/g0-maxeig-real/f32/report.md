# runs/conformance/g0-maxeig-real/f32/

instance `g0-maxeig-real`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 12 / 41 |
| primal objective ⟨F₀,X⟩ | 3.2068095102 |
| dual objective cᵀy (not a bound) | 3.2068059771 |
| final certificate | 3.2068061386 (certified) |
| expected | 3.2068061339 |
| pinf / dinf / gap | 5.7e-7 / 2.0e-8 / 4.8e-7 |
| final rank | [2] |
| solver wall time | 0.0005 s |
| peak RSS | 4.9 MiB |
| bytes: factors / lbfgs / operator | 64 / 384 / 2344 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 94 | 19440 | 0.014 | 2.8% |
| spmv_a | 94 | 8272 | 0.005 | 1.0% |
| spmv_at | 53 | 4664 | 0.005 | 1.0% |
| spmm_s | 53 | 13568 | 0.013 | 2.6% |
| lbfgs | 82 | 16464 | 0.010 | 2.1% |
| vector | 176 | 6944 | 0.018 | 3.8% |
| line_search | 41 | 3198 | 0.214 | 44.0% |
| eig | 12 | 55296 | 0.146 | 29.9% |
| untimed | 0 | 0 | 0.062 | 12.8% |

Per inner iteration: 11.9 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0003 | certified | 3.2139515688 | 0.0e0 |
| 10 | 0.0004 | certified | 3.2068076961 | 0.0e0 |
| 12 | 0.0005 | certified | 3.2068061386 | 1.6e-7 |

chart: runs/conformance/g0-maxeig-real/f32/chart.svg
