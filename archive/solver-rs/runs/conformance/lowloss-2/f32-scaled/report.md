# runs/conformance/lowloss-2/f32-scaled/

instance `lowloss-2`, precision f32, complex-native false, row scaling true, deterministic true

| quantity | value |
|---|---|
| status | max_outer |
| outer / inner iterations | 300 / 11524 |
| primal objective ⟨F₀,X⟩ | 131.0255069882 |
| dual objective cᵀy (not a bound) | 131.0686766777 |
| final certificate | 131.0702828019 (certified) |
| expected | 131.0689117096 |
| pinf / dinf / gap | 3.4e-7 / 2.3e-7 / 1.6e-4 |
| final rank | [3,1] |
| solver wall time | 0.1160 s |
| peak RSS | 5.7 MiB |
| bytes: factors / lbfgs / operator | 364 / 7280 / 38973 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 23501 | 97792592 | 34.563 | 29.8% |
| spmv_a | 23501 | 45168922 | 11.541 | 9.9% |
| spmv_at | 10249 | 19698578 | 11.586 | 10.0% |
| spmm_s | 10249 | 55365098 | 23.996 | 20.7% |
| lbfgs | 21472 | 39351676 | 5.685 | 4.9% |
| vector | 42960 | 9629256 | 3.426 | 3.0% |
| line_search | 11525 | 1060300 | 2.046 | 1.8% |
| eig | 602 | 73143301 | 17.135 | 14.8% |
| untimed | 0 | 0 | 6.053 | 5.2% |

Per inner iteration: 10.1 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0006 | certified | 1454.2488143404 | 0.0e0 |
| 10 | 0.0011 | certified | 1116.5487143838 | 0.0e0 |
| 15 | 0.0027 | certified | 131.0730168390 | 4.4e-6 |
| 20 | 0.0086 | certified | 131.0692803299 | 2.5e-7 |
| 25 | 0.0106 | certified | 131.0704388275 | 0.0e0 |
| 30 | 0.0125 | certified | 131.0692462036 | 2.6e-8 |
| 35 | 0.0128 | certified | 131.0707099813 | 0.0e0 |
| 40 | 0.0146 | certified | 131.0692405771 | 1.1e-7 |
| 45 | 0.0162 | certified | 131.0692373161 | 2.0e-8 |
| 50 | 0.0220 | certified | 131.0695385394 | 0.0e0 |
| 55 | 0.0236 | certified | 131.0692306895 | 1.4e-6 |
| 60 | 0.0270 | certified | 131.0692260205 | 2.9e-8 |
| 65 | 0.0310 | certified | 131.0692208043 | 1.4e-8 |
| 70 | 0.0317 | certified | 131.0692157016 | 2.7e-8 |
| 75 | 0.0354 | certified | 131.0692103622 | 1.3e-8 |
| 80 | 0.0360 | certified | 131.0702919885 | 0.0e0 |
| 85 | 0.0381 | certified | 131.0695461401 | 0.0e0 |
| 90 | 0.0386 | certified | 131.0691940537 | 9.7e-8 |
| 95 | 0.0412 | certified | 131.0691885164 | 3.0e-7 |
| 100 | 0.0426 | certified | 131.0691832085 | 1.9e-7 |
| 105 | 0.0433 | certified | 131.0703986801 | 0.0e0 |
| 110 | 0.0457 | certified | 131.0692231513 | 0.0e0 |
| 115 | 0.0479 | certified | 131.0691651029 | 1.6e-7 |
| 120 | 0.0485 | certified | 131.0691548029 | 6.3e-7 |
| 125 | 0.0504 | certified | 131.0691443945 | 8.6e-8 |
| 130 | 0.0524 | certified | 131.0695189864 | 0.0e0 |
| 135 | 0.0538 | certified | 131.0691230013 | 2.7e-7 |
| 140 | 0.0549 | certified | 131.0691486538 | 0.0e0 |
| 145 | 0.0556 | certified | 131.0691014309 | 2.0e-7 |
| 150 | 0.0563 | certified | 131.0690907742 | 7.3e-7 |
| 155 | 0.0576 | certified | 131.0691981213 | 0.0e0 |
| 160 | 0.0587 | certified | 131.0694716419 | 0.0e0 |
| 165 | 0.0605 | certified | 131.0690591839 | 1.9e-8 |
| 170 | 0.0619 | certified | 131.0690488035 | 0.0e0 |
| 175 | 0.0645 | certified | 131.0694162149 | 0.0e0 |
| 180 | 0.0670 | certified | 131.0690279170 | 5.8e-8 |
| 185 | 0.0679 | certified | 131.0690172298 | 6.8e-7 |
| 190 | 0.0685 | certified | 131.0690261812 | 0.0e0 |
| 195 | 0.0692 | certified | 131.0689958746 | 3.4e-7 |
| 200 | 0.0711 | certified | 131.0690109040 | 0.0e0 |
| 205 | 0.0728 | certified | 131.0689748190 | 7.3e-7 |
| 210 | 0.0767 | certified | 131.0699690459 | 0.0e0 |
| 215 | 0.0791 | certified | 131.0689972730 | 0.0e0 |
| 220 | 0.0803 | certified | 131.0689435058 | 5.9e-7 |
| 225 | 0.0814 | certified | 131.0689356505 | 0.0e0 |
| 230 | 0.0819 | certified | 131.0689374406 | 7.4e-8 |
| 235 | 0.0836 | certified | 131.0697894204 | 0.0e0 |
| 240 | 0.0858 | certified | 131.0691296513 | 4.5e-7 |
| 245 | 0.0881 | certified | 131.0692248297 | 3.4e-7 |
| 250 | 0.0920 | certified | 131.0693222520 | 6.8e-7 |
| 255 | 0.0941 | certified | 131.0694207653 | 1.5e-7 |
| 260 | 0.0951 | certified | 131.0695185077 | 1.9e-7 |
| 265 | 0.0970 | certified | 131.0697757514 | 0.0e0 |
| 270 | 0.0979 | certified | 131.0697113926 | 8.1e-7 |
| 275 | 0.1020 | certified | 131.0698061162 | 9.9e-7 |
| 280 | 0.1042 | certified | 131.0699005111 | 7.2e-7 |
| 285 | 0.1047 | certified | 131.0699968908 | 1.8e-6 |
| 290 | 0.1064 | certified | 131.0700919460 | 1.3e-6 |
| 295 | 0.1111 | certified | 131.0701874899 | 1.1e-6 |
| 300 | 0.1160 | certified | 131.0702828019 | 1.6e-6 |

chart: runs/conformance/lowloss-2/f32-scaled/chart.svg
