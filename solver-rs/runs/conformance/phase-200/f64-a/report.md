# runs/conformance/phase-200/f64-a/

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
| solver wall time | 1.0201 s |
| peak RSS | 13.1 MiB |
| bytes: factors / lbfgs / operator | 67208 / 1344160 / 192361 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 3308 | 540005262 | 204.662 | 20.1% |
| spmv_a | 3308 | 20357432 | 13.871 | 1.4% |
| spmv_at | 1646 | 10129484 | 8.118 | 0.8% |
| spmm_s | 1646 | 333064908 | 90.975 | 8.9% |
| lbfgs | 3232 | 1059468096 | 337.608 | 33.1% |
| vector | 6494 | 132804220 | 42.247 | 4.1% |
| line_search | 1627 | 4682506 | 2.205 | 0.2% |
| eig | 60 | 17280000030 | 317.763 | 31.2% |
| untimed | 0 | 0 | 2.606 | 0.3% |

Per inner iteration: 631.2 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0947 | certified | 3749.6786722026 | 0.0e0 |
| 10 | 0.3330 | certified | 2735.4186384684 | 3.5e-3 |
| 15 | 0.5681 | certified | 1628.0472580228 | 2.7e-2 |
| 19 | 1.0201 | certified | 1606.9441296628 | 5.8e-8 |

chart: runs/conformance/phase-200/f64-a/chart.svg
