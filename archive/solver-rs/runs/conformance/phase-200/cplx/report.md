# runs/conformance/phase-200/cplx/

instance `phase-200`, precision f64, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 23 / 1807 |
| primal objective ⟨F₀,X⟩ | 1606.9431829580 |
| dual objective cᵀy (not a bound) | 1606.9440811969 |
| final certificate | 1606.9441206104 (certified) |
| expected | — |
| pinf / dinf / gap | 7.7e-7 / 8.5e-10 / 2.8e-7 |
| final rank | [15,1] |
| solver wall time | 0.7539 s |
| peak RSS | 8.9 MiB |
| bytes: factors / lbfgs / operator | 48008 / 960160 / 83555 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 3681 | 502426372 | 196.038 | 26.0% |
| spmv_a | 3681 | 14274918 | 8.452 | 1.1% |
| spmv_at | 1836 | 7120008 | 3.841 | 0.5% |
| spmm_s | 1836 | 292019496 | 89.045 | 11.8% |
| lbfgs | 3614 | 854395987 | 292.299 | 38.8% |
| vector | 7257 | 107833328 | 35.554 | 4.7% |
| line_search | 1813 | 5217814 | 2.514 | 0.3% |
| eig | 58 | 8352000029 | 123.560 | 16.4% |
| untimed | 0 | 0 | 2.604 | 0.3% |

Per inner iteration: 417.2 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0497 | certified | 3748.9905562583 | 6.0e-9 |
| 10 | 0.1927 | certified | 2735.8888142450 | 5.9e-3 |
| 15 | 0.3461 | certified | 1628.0529435391 | 2.7e-2 |
| 20 | 0.5723 | certified | 1606.9502429492 | 1.6e-8 |
| 23 | 0.7539 | certified | 1606.9441206104 | 4.9e-8 |

chart: runs/conformance/phase-200/cplx/chart.svg
