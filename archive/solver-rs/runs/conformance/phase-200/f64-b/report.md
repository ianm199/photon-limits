# runs/conformance/phase-200/f64-b/

instance `phase-200`, precision f64, complex-native false, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 19 / 1616 |
| primal objective ⟨F₀,X⟩ | 1606.9451894995 |
| dual objective cᵀy (not a bound) | 1606.9440830460 |
| final certificate | 1606.9441296628 (certified) |
| expected | — |
| pinf / dinf / gap | 8.0e-7 / 1.0e-9 / 3.4e-7 |
| final rank | [21,1] |
| solver wall time | 1.0709 s |
| peak RSS | 13.1 MiB |
| bytes: factors / lbfgs / operator | 67208 / 1344160 / 192361 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 3308 | 540005262 | 202.609 | 18.9% |
| spmv_a | 3308 | 20357432 | 11.418 | 1.1% |
| spmv_at | 1646 | 10129484 | 8.501 | 0.8% |
| spmm_s | 1646 | 333064908 | 92.357 | 8.6% |
| lbfgs | 3232 | 1059468096 | 365.760 | 34.2% |
| vector | 6494 | 132804220 | 43.687 | 4.1% |
| line_search | 1627 | 4682506 | 2.305 | 0.2% |
| eig | 60 | 17280000030 | 341.552 | 31.9% |
| untimed | 0 | 0 | 2.708 | 0.3% |

Per inner iteration: 662.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.1136 | certified | 3749.6786722026 | 0.0e0 |
| 10 | 0.3442 | certified | 2735.4186384684 | 3.5e-3 |
| 15 | 0.5878 | certified | 1628.0472580228 | 2.7e-2 |
| 19 | 1.0709 | certified | 1606.9441296628 | 5.8e-8 |

chart: runs/conformance/phase-200/f64-b/chart.svg
