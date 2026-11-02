# runs/conformance/lowloss-3/f32-scaled/

instance `lowloss-3`, precision f32, complex-native false, row scaling true, deterministic true

| quantity | value |
|---|---|
| status | stalled |
| outer / inner iterations | 34 / 2818 |
| primal objective ⟨F₀,X⟩ | 0.0000000000 |
| dual objective cᵀy (not a bound) | -5875743.8753601341 |
| final certificate | 58716325213.3767623901 (certified) |
| expected | 1302.9643895346 |
| pinf / dinf / gap | 1.0e-4 / 8.9e5 / 1.0e0 |
| final rank | [3,1] |
| solver wall time | 0.0365 s |
| peak RSS | 5.4 MiB |
| bytes: factors / lbfgs / operator | 364 / 2184 / 38973 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 5712 | 23815760 | 17.287 | 47.4% |
| spmv_a | 5712 | 10978464 | 2.954 | 8.1% |
| spmv_at | 2611 | 5018342 | 3.328 | 9.1% |
| spmm_s | 2611 | 14104622 | 6.283 | 17.2% |
| lbfgs | 5395 | 11666200 | 1.682 | 4.6% |
| vector | 10805 | 2435524 | 0.889 | 2.4% |
| line_search | 2818 | 259256 | 0.559 | 1.5% |
| eig | 68 | 8262034 | 2.047 | 5.6% |
| untimed | 0 | 0 | 1.454 | 4.0% |

Per inner iteration: 12.9 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0007 | certified | 13886.5429628377 | 1.5e-6 |
| 10 | 0.0013 | certified | 12883.8758525653 | 0.0e0 |
| 15 | 0.0055 | certified | 8509.1423408623 | 2.5e-6 |
| 20 | 0.0125 | certified | 14775.1716107317 | 1.3e1 |
| 25 | 0.0159 | certified | 471487.4781722839 | 4.7e2 |
| 30 | 0.0360 | certified | 14564217.3895850405 | 0.0e0 |
| 34 | 0.0365 | certified | 58716325213.3767623901 | 5.9e6 |

chart: runs/conformance/lowloss-3/f32-scaled/chart.svg
