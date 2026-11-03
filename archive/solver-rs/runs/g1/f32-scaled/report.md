# runs/g1/f32-scaled

instance `g1-modeconv-60x96`, precision f32, complex-native false, row scaling true, deterministic true

| quantity | value |
|---|---|
| status | max_outer |
| outer / inner iterations | 400 / 10142 |
| primal objective ⟨F₀,X⟩ | 0.9781559715 |
| dual objective cᵀy (not a bound) | 0.9788444771 |
| final certificate | 0.9825605376 (certified) |
| expected | — |
| pinf / dinf / gap | 2.1e-7 / 4.2e-8 / 2.3e-4 |
| final rank | [41,1] |
| solver wall time | 101.4024 s |
| peak RSS | 227.8 MiB |
| bytes: factors / lbfgs / operator | 134568 / 0 / 41813858 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 20979 | 1097564732712 | 14482.987 | 14.3% |
| spmv_a | 20979 | 53941372632 | 30277.165 | 29.9% |
| spmv_at | 9940 | 25557807520 | 13322.582 | 13.1% |
| spmm_s | 9940 | 517246419636 | 8233.384 | 8.1% |
| lbfgs | 19655 | 21798809694 | 6601.191 | 6.5% |
| vector | 39619 | 3273264072 | 954.295 | 0.9% |
| line_search | 10193 | 115099356 | 95.353 | 0.1% |
| eig | 854 | 1975004129070 | 25949.445 | 25.6% |
| untimed | 0 | 0 | 1486.028 | 1.5% |

Per inner iteration: 9998.3 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 10 | 12.5236 | certified | 1.0083560778 | 2.1e-6 |
| 20 | 23.2526 | certified | 1.0177985535 | 4.9e-5 |
| 30 | 53.4770 | certified | 0.9915595164 | 5.5e-6 |
| 40 | 55.5265 | certified | 0.9938813516 | 6.4e-6 |
| 50 | 61.9295 | certified | 0.9839736344 | 2.1e-6 |
| 60 | 63.6889 | certified | 0.9840485196 | 2.3e-6 |
| 70 | 65.3174 | certified | 0.9834171792 | 2.0e-6 |
| 80 | 66.1173 | certified | 0.9828130271 | 1.7e-6 |
| 90 | 67.7118 | certified | 0.9817950139 | 1.3e-6 |
| 100 | 68.7362 | certified | 0.9811167064 | 1.0e-6 |
| 110 | 69.9628 | certified | 0.9806588163 | 8.2e-7 |
| 120 | 71.2062 | certified | 0.9806097254 | 8.1e-7 |
| 130 | 72.4021 | certified | 0.9805797276 | 8.2e-7 |
| 140 | 73.9301 | certified | 0.9807504690 | 8.7e-7 |
| 150 | 74.7988 | certified | 0.9812370529 | 9.1e-7 |
| 160 | 76.5698 | certified | 0.9814002860 | 1.2e-6 |
| 170 | 78.0067 | certified | 0.9813779086 | 1.1e-6 |
| 180 | 78.8939 | certified | 0.9813586189 | 1.1e-6 |
| 190 | 80.6347 | certified | 0.9813418246 | 1.1e-6 |
| 200 | 81.4248 | certified | 0.9813196582 | 1.1e-6 |
| 210 | 82.2335 | certified | 0.9813019295 | 1.1e-6 |
| 220 | 83.4322 | certified | 0.9812889890 | 1.1e-6 |
| 230 | 84.6314 | certified | 0.9812806225 | 1.2e-6 |
| 240 | 87.0177 | certified | 0.9810456599 | 9.6e-7 |
| 250 | 87.7653 | certified | 0.9808229318 | 8.6e-7 |
| 260 | 88.8329 | certified | 0.9808676976 | 8.4e-7 |
| 270 | 89.7947 | certified | 0.9810094805 | 9.6e-7 |
| 280 | 90.9081 | certified | 0.9811650137 | 9.9e-7 |
| 290 | 91.8453 | certified | 0.9813292717 | 1.1e-6 |
| 300 | 92.8234 | certified | 0.9815407393 | 1.3e-6 |
| 310 | 93.4924 | certified | 0.9816112444 | 1.3e-6 |
| 320 | 94.3603 | certified | 0.9816961817 | 1.3e-6 |
| 330 | 95.0162 | certified | 0.9818383703 | 1.3e-6 |
| 340 | 95.6684 | certified | 0.9819841770 | 1.4e-6 |
| 350 | 96.3391 | certified | 0.9821333988 | 1.5e-6 |
| 360 | 97.1025 | certified | 0.9822754417 | 1.4e-6 |
| 370 | 98.2852 | certified | 0.9825926529 | 1.7e-6 |
| 380 | 99.5233 | certified | 0.9826340285 | 1.7e-6 |
| 390 | 100.5893 | certified | 0.9826187386 | 1.7e-6 |
| 400 | 101.4024 | certified | 0.9825605376 | 1.6e-6 |

chart: runs/g1/f32-scaled/chart.svg
