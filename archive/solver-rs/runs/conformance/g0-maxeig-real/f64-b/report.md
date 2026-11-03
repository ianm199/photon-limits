# runs/conformance/g0-maxeig-real/f64-b/

instance `g0-maxeig-real`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 12 / 41 |
| primal objective ⟨F₀,X⟩ | 3.2068100422 |
| dual objective cᵀy (not a bound) | 3.2068059682 |
| final certificate | 3.2068061386 (certified) |
| expected | 3.2068061339 |
| pinf / dinf / gap | 6.1e-7 / 2.1e-8 / 5.5e-7 |
| final rank | [2] |
| solver wall time | 0.0002 s |
| peak RSS | 5.0 MiB |
| bytes: factors / lbfgs / operator | 128 / 768 / 2696 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 94 | 19440 | 0.009 | 4.6% |
| spmv_a | 94 | 8272 | 0.004 | 1.9% |
| spmv_at | 53 | 4664 | 0.003 | 1.8% |
| spmm_s | 53 | 13568 | 0.010 | 5.5% |
| lbfgs | 82 | 16464 | 0.007 | 3.6% |
| vector | 176 | 6944 | 0.012 | 6.6% |
| line_search | 41 | 3198 | 0.011 | 5.9% |
| eig | 12 | 55296 | 0.096 | 51.1% |
| untimed | 0 | 0 | 0.036 | 18.9% |

Per inner iteration: 4.6 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 3.2139514874 | 0.0e0 |
| 10 | 0.0002 | certified | 3.2068078572 | 0.0e0 |
| 12 | 0.0002 | certified | 3.2068061386 | 1.7e-7 |

chart: runs/conformance/g0-maxeig-real/f64-b/chart.svg
