# runs/conformance/phase-200/cplx-f32/

instance `phase-200`, precision f32, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 20 / 2311 |
| primal objective ⟨F₀,X⟩ | 1606.9439798136 |
| dual objective cᵀy (not a bound) | 1606.9435387999 |
| final certificate | 1606.9442477470 (certified) |
| expected | — |
| pinf / dinf / gap | 7.8e-7 / 1.8e-8 / 1.4e-7 |
| final rank | [15,1] |
| solver wall time | 0.8570 s |
| peak RSS | 9.1 MiB |
| bytes: factors / lbfgs / operator | 24004 / 480080 / 68043 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 4701 | 643156422 | 288.484 | 33.7% |
| spmv_a | 4701 | 18230478 | 9.694 | 1.1% |
| spmv_at | 2324 | 9012472 | 6.509 | 0.8% |
| spmm_s | 2324 | 370373752 | 74.692 | 8.7% |
| lbfgs | 4608 | 1090139271 | 308.171 | 36.0% |
| vector | 9241 | 137526276 | 35.744 | 4.2% |
| line_search | 2318 | 6671204 | 3.203 | 0.4% |
| eig | 54 | 7776000027 | 127.173 | 14.8% |
| untimed | 0 | 0 | 3.315 | 0.4% |

Per inner iteration: 370.8 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0368 | certified | 3748.9919585821 | 0.0e0 |
| 10 | 0.2008 | certified | 2735.8644218463 | 5.8e-3 |
| 15 | 0.3331 | certified | 1628.0500767708 | 2.7e-2 |
| 20 | 0.8570 | certified | 1606.9442477470 | 8.9e-7 |

chart: runs/conformance/phase-200/cplx-f32/chart.svg
