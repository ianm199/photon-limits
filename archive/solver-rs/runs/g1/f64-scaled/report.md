# runs/g1/f64-scaled

instance `g1-modeconv-60x96`, precision f64, complex-native false, row scaling true, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 176 / 14986 |
| primal objective ⟨F₀,X⟩ | 0.9786171147 |
| dual objective cᵀy (not a bound) | 0.9786160516 |
| final certificate | 0.9800169245 (certified) |
| expected | — |
| pinf / dinf / gap | 2.6e-8 / 1.6e-8 / 3.6e-7 |
| final rank | [41,1] |
| solver wall time | 148.5210 s |
| peak RSS | 242.2 MiB |
| bytes: factors / lbfgs / operator | 269136 / 5382720 / 52098690 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 30525 | 1603303500942 | 31187.369 | 21.0% |
| spmv_a | 30525 | 78486124200 | 46731.333 | 31.5% |
| spmv_at | 15190 | 39056649520 | 21511.475 | 14.5% |
| spmm_s | 15190 | 793665523350 | 19124.677 | 12.9% |
| lbfgs | 29972 | 40135881618 | 15052.136 | 10.1% |
| vector | 60139 | 5023452276 | 1935.524 | 1.3% |
| line_search | 15038 | 169809096 | 123.310 | 0.1% |
| eig | 408 | 943561691640 | 12068.005 | 8.1% |
| untimed | 0 | 0 | 787.195 | 0.5% |

Per inner iteration: 9910.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 10 | 12.1868 | certified | 1.0086615131 | 7.1e-6 |
| 20 | 20.0976 | certified | 1.6402554449 | 2.9e-4 |
| 30 | 61.2566 | certified | 0.9800575403 | 5.9e-7 |
| 40 | 75.9937 | certified | 0.9807187098 | 8.6e-7 |
| 50 | 87.0616 | certified | 0.9799410873 | 5.3e-7 |
| 60 | 94.8429 | certified | 0.9810039359 | 1.0e-6 |
| 70 | 101.5205 | certified | 0.9809728919 | 9.8e-7 |
| 80 | 108.4672 | certified | 0.9816823921 | 1.3e-6 |
| 90 | 113.6205 | certified | 0.9814200869 | 1.2e-6 |
| 100 | 119.2852 | certified | 0.9805305229 | 8.1e-7 |
| 110 | 123.9704 | certified | 0.9803424222 | 7.6e-7 |
| 120 | 130.1545 | certified | 0.9805684271 | 8.1e-7 |
| 130 | 133.3204 | certified | 0.9814517794 | 1.2e-6 |
| 140 | 138.0723 | certified | 0.9800319180 | 6.0e-7 |
| 150 | 140.8261 | certified | 0.9808077456 | 9.7e-7 |
| 160 | 144.9278 | certified | 0.9796996444 | 4.5e-7 |
| 170 | 147.0512 | certified | 0.9817097346 | 1.3e-6 |
| 176 | 148.5210 | certified | 0.9800169245 | 6.1e-7 |

chart: runs/g1/f64-scaled/chart.svg
