# runs/conformance/phase-50/cplx-f32/

instance `phase-50`, precision f32, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 18 / 1100 |
| primal objective ⟨F₀,X⟩ | 413.7094482465 |
| dual objective cᵀy (not a bound) | 413.7089580247 |
| final certificate | 413.7089580247 (certified) |
| expected | — |
| pinf / dinf / gap | 7.8e-7 / 0.0e0 / 5.9e-7 |
| final rank | [8,1] |
| solver wall time | 0.0783 s |
| peak RSS | 6.0 MiB |
| bytes: factors / lbfgs / operator | 3204 / 64080 / 18575 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 2240 | 45364510 | 22.394 | 28.6% |
| spmv_a | 2240 | 2352000 | 4.172 | 5.3% |
| spmv_at | 1114 | 1169700 | 0.763 | 1.0% |
| spmm_s | 1114 | 26666932 | 7.407 | 9.5% |
| lbfgs | 2193 | 66590334 | 31.997 | 40.9% |
| vector | 4406 | 8809398 | 4.442 | 5.7% |
| line_search | 1103 | 858134 | 0.580 | 0.7% |
| eig | 42 | 94500021 | 5.680 | 7.3% |
| untimed | 0 | 0 | 0.859 | 1.1% |

Per inner iteration: 71.2 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0053 | certified | 886.9428576351 | 5.6e-3 |
| 10 | 0.0132 | certified | 433.4716572952 | 1.0e-1 |
| 15 | 0.0338 | certified | 413.7099682176 | 0.0e0 |
| 18 | 0.0783 | certified | 413.7089580247 | 0.0e0 |

chart: runs/conformance/phase-50/cplx-f32/chart.svg
