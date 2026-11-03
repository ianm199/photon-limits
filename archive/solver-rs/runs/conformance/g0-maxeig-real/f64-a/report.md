# runs/conformance/g0-maxeig-real/f64-a/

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
| peak RSS | 4.9 MiB |
| bytes: factors / lbfgs / operator | 128 / 768 / 2696 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 94 | 19440 | 0.010 | 4.3% |
| spmv_a | 94 | 8272 | 0.004 | 1.6% |
| spmv_at | 53 | 4664 | 0.004 | 1.6% |
| spmm_s | 53 | 13568 | 0.012 | 4.8% |
| lbfgs | 82 | 16464 | 0.009 | 3.5% |
| vector | 176 | 6944 | 0.014 | 5.9% |
| line_search | 41 | 3198 | 0.016 | 6.5% |
| eig | 12 | 55296 | 0.127 | 52.6% |
| untimed | 0 | 0 | 0.047 | 19.3% |

Per inner iteration: 5.9 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0001 | certified | 3.2139514874 | 0.0e0 |
| 10 | 0.0002 | certified | 3.2068078572 | 0.0e0 |
| 12 | 0.0002 | certified | 3.2068061386 | 1.7e-7 |

chart: runs/conformance/g0-maxeig-real/f64-a/chart.svg
