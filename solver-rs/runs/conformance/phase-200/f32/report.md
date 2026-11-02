# runs/conformance/phase-200/f32/

instance `phase-200`, precision f32, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 19 / 1952 |
| primal objective ⟨F₀,X⟩ | 1606.9432356029 |
| dual objective cᵀy (not a bound) | 1606.9440042933 |
| final certificate | 1606.9442821763 (certified) |
| expected | — |
| pinf / dinf / gap | 8.0e-7 / 7.0e-9 / 2.4e-7 |
| final rank | [21,1] |
| solver wall time | 1.1134 s |
| peak RSS | 13.1 MiB |
| bytes: factors / lbfgs / operator | 33604 / 672080 / 167745 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 3994 | 655048550 | 238.719 | 21.4% |
| spmv_a | 3994 | 24579076 | 13.801 | 1.2% |
| spmv_at | 1974 | 12147996 | 10.137 | 0.9% |
| spmm_s | 1974 | 401254604 | 89.823 | 8.1% |
| lbfgs | 3894 | 1271709772 | 352.724 | 31.7% |
| vector | 7819 | 160532322 | 42.592 | 3.8% |
| line_search | 1965 | 5655270 | 2.689 | 0.2% |
| eig | 64 | 18432000032 | 359.792 | 32.3% |
| untimed | 0 | 0 | 3.168 | 0.3% |

Per inner iteration: 570.4 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.1019 | certified | 3749.6788747492 | 0.0e0 |
| 10 | 0.3283 | certified | 2735.7544798476 | 3.6e-3 |
| 15 | 0.5513 | certified | 1628.0488316758 | 2.7e-2 |
| 19 | 1.1134 | certified | 1606.9442821763 | 3.5e-7 |

chart: runs/conformance/phase-200/f32/chart.svg
