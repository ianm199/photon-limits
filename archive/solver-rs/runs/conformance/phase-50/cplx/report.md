# runs/conformance/phase-50/cplx/

instance `phase-50`, precision f64, complex-native true, row scaling false, deterministic true

| quantity | value |
|---|---|
| status | converged |
| outer / inner iterations | 18 / 714 |
| primal objective ⟨F₀,X⟩ | 413.7093394317 |
| dual objective cᵀy (not a bound) | 413.7088113729 |
| final certificate | 413.7088334735 (certified) |
| expected | — |
| pinf / dinf / gap | 7.7e-7 / 3.9e-9 / 6.4e-7 |
| final rank | [8,1] |
| solver wall time | 0.0469 s |
| peak RSS | 5.9 MiB |
| bytes: factors / lbfgs / operator | 6408 / 128160 / 22775 |

## Kernel profile

| kernel | calls | flops | time (ms) | time share |
|---|---:|---:|---:|---:|
| outer_product | 1461 | 29555460 | 11.174 | 23.8% |
| spmv_a | 1461 | 1534050 | 0.748 | 1.6% |
| spmv_at | 735 | 771750 | 0.419 | 0.9% |
| spmm_s | 735 | 17594430 | 7.119 | 15.2% |
| lbfgs | 1428 | 42147018 | 18.795 | 40.1% |
| vector | 2877 | 5752782 | 2.022 | 4.3% |
| line_search | 717 | 557826 | 0.372 | 0.8% |
| eig | 42 | 94500021 | 5.565 | 11.9% |
| untimed | 0 | 0 | 0.704 | 1.5% |

Per inner iteration: 65.7 µs.

## Anytime certified bound

| iter | solver s | status | certified bound | shift t |
|---:|---:|---|---:|---:|
| 5 | 0.0051 | certified | 886.9397829588 | 5.6e-3 |
| 10 | 0.0126 | certified | 433.4346593826 | 1.0e-1 |
| 15 | 0.0399 | certified | 413.7096445803 | 3.8e-6 |
| 18 | 0.0469 | certified | 413.7088334735 | 1.1e-7 |

chart: runs/conformance/phase-50/cplx/chart.svg
