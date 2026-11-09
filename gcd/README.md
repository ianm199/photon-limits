# gcd: fast generalized constraint descent

Princeton's few-constraint method (dolphindes GCD, arXiv 2504.10469) rebuilt for
speed on CPU and GPU. It is the default route for large 2D bounds. At 4λ, one hour
with the default cap of 1,500 constraints certified 0.022% above the tight ceiling (up to 1.17% above the relaxation value, since the tight ceiling itself sits up to 1.15% above it);
a cap of 600 gave 0.28% (docs/constraint-selection-survey.md, "Cap test at 4λ"). Method and results:
docs/gcd-fast.md; calibration against the tight IPM: docs/gcd-calibration.md.

## Public API

    DOLPHINDES_SRC=DIR gcd/py.sh gcd/fast.py L IMCHI RUN --ls fast --inner newton \
        [--max-c 1500] [--time-limit S] [--eps E] [--batch 15 --batch-mode modes] [--gpu]
    MARGIN=1e-4 gcd/cert_local.sh RUN IMCHI final|best

fast.py writes RUN/d.npy (the multiplier field), RUN/result.json and RUN/trace.jsonl.
cert_local.sh turns d.npy into a sparse-ldos y with make_spec_and_y.py and certifies
it; the result is RUN/certs/<final|best>/cert.json. DOLPHINDES_SRC is a dolphindes
checkout at 759ef85 (check.sh fetches one into .cache/ when it is unset).
The defaults (`--ls stock --inner alt`, no `--batch`) follow stock dolphindes arithmetic.

## Files

| File | Role |
|---|---|
| fast.py | The engine and its CPU path |
| fast_gpu.py | CuPy and cuDSS backend (`--gpu`) |
| fast_setup.py | The problem as a dolphindes sparse QCQP |
| make_spec_and_y.py | Multiplier field to sparse-ldos y and spec; builder/check_agree.py ties its spec to builder/ |
| cert_local.sh, calib_cert.sh | Certify on the desktop or on a pod |
| py.sh | Desktop Python with CHOLMOD (env/.pylib) and dolphindes |
| gpu_setup.sh, gpu_seq.sh, fast_job.sh, pod_setup.sh | Pod setup and job runners |
| lowloss_seq.sh, lowloss_job.sh, lowloss_cert.sh | GPU job queue that certifies every checkpoint, the final and the best field beside the solve (docs/gcd-calibration.md, low loss) |
| gcd_run.py, calib_*.py, calib_*.sh, variants.py, chain_job.sh, batch-f.sh, jobs-*.txt, launch.sh, restart_eps.sh, kill_run.sh, recert.sh, cert_loop.sh | Stock-GCD calibration runs (reference for docs/gcd-calibration.md) |
| cudss_*.py, factor_bench.py, test_gaainv.py | Probes behind docs/gcd-fast.md "Pitfalls" |

## License

Several files adapt dolphindes code (MIT License, Copyright (c) 2025 DolphinDes
contributors). DOLPHINDES_LICENSE lists them and carries the full notice.
