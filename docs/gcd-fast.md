# Fast GCD: LDOS ceilings at 3λ to 7λ in minutes on one H100 (2026-11-03)

gcd/fast.py reruns Princeton's few-constraint method (dolphindes GCD) with
the pixel multiplier field as its working variable, 15 constraints per
iteration instead of 2, and every pixel-sized operation on an H100 through
cuDSS. At 3λ it proves **20.689422** in 5 minutes, 0.027% below the tight
interior-point certificate (20.694913) and 0.50% above that method's primal
(20.586207). At 4λ it proves **27.703616** (+0.37%) in 5 minutes. Stock GCD
took 30 minutes on CPU for +1.16% at 3λ and +1.88% at 4λ.

At 7λ (78,400 pixels) it proves **46.332069** in 24 minutes of GCD on one
H100, 8.9% below the previous certified 7λ ceiling (50.855664, from a
178-minute CPU chain). The certifier's proof margin is 1.57×, with no
correction. That run carries the objective shift ε = 1e-4 that 7λ needs to
certify. At ε = 1e-5 the same method reaches a GCD value of 43.682653, but
that dual certifies only through the certifier's correction, which
overshoots to 4,913,212 (see "Tightness check").

At 10λ (100 λ², 160,000 pixels) the solve runs as projected, 76 s per
iteration, but the dual does not certify: the certifier's best proof margin
is 0.61 at ε = 3e-4. No 10λ value is claimed (see "10λ").

Every number marked certified comes from `certify sparse-ldos` (certifier
6478382b…) on our own instance, with the dual converted by
gcd/make_spec_and_y.py (κ = 1e11). None lies below the tight method's primal
value, which is where the true relaxation value sits from below.

## What changed

1. **Faster arithmetic, same algorithm.** A(λ) depends on the multipliers
   only through d = Pλ. fast.py assembles A(d) from one fixed sparse map plus
   a GEMM on the dense perimeter block of G⁻¹, so assembly no longer grows
   with the constraint count k. The gradient, the Hessian columns and all
   A_k v products come from two sparse-times-(n × k) products. With
   `--ls stock --inner alt --batch 0` it reproduces dolphindes to 12 digits
   at iteration 1 and within 0.3% at iteration 8 on 1λ, the same drift stock
   shows against itself (eigensolver start vectors, Gram-Schmidt order).
2. **Report the true dual.** dolphindes reports the penalized inner value,
   which sits above the dual at the same multipliers. fast.py reports and
   certifies D(λ) itself. On the same trajectory this alone moves 3λ from
   +1.16% to +0.89% at 70 iterations (CPU, 25 minutes).
3. **A cheaper line search (`--ls fast`).** Stock's feasibility backtracking
   stays. The descent phase, which shrank 0.7× per factorization while the
   value still fell, becomes one cubic fit to the value and slope at both
   ends of the feasible segment. Factorizations per GCD iteration drop from
   about 178 to 70–80.
4. **Newton every inner step (`--inner newton`).** Stock alternates Newton
   and gradient steps. Newton-only cuts inner steps from about 38 to 25–30
   per GCD iteration with no loss per iteration.
5. **Batched constraints (`--batch 15 --batch-mode modes`).** Each iteration
   adds the stock pair (max-violation field and min-eigenvector field) plus
   15 copies of the violation field multiplied by cos(πa x) cos(πb y) for
   (a, b) ∈ {0..3}² \ (0, 0). These let the multiplier field vary smoothly
   across the design, which the stock pair cannot do in one step.
6. **GPU backend (`--gpu`, gcd/fast_gpu.py).** CuPy for every pixel-sized
   array. cuDSS factorizes A(d) through nvmath-python's low-level bindings,
   which accept a right-hand side of any width per solve. Two factorization
   slots mirror dolphindes' two-entry cache.

## Before and after

"Stock" is dolphindes 759ef85 as calibrated in docs/gcd-calibration.md (CPU,
2 threads, quiet c8a pods). "Fast" is gcd/fast.py with
`--ls fast --inner newton --batch 15 --batch-mode modes` on one H100 SXM.
Gaps are certified, against the tight interior-point certificate.

| L | Method | Time per iteration | Factorizations per iteration | Time to stock's best gap | Best certified in the run | Gap | Run time |
|---|---|---:|---:|---:|---:|---:|---:|
| 3λ | stock, k = 300 | 26 s mean, 45 s at the end | 178 | 1822 s (70 it) | 20.935834 | +1.16% | 30 min |
| 3λ | fast stock replica, CPU, k = 300 | 21 s | 177 | 1373 s (67 it) | 20.880127 | +0.89% | 25 min |
| 3λ | fast stock replica, H100, k = 300 | 4.5 s | 176 | 291 s (65 it) | 20.930328 | +1.14% | 5 min |
| 3λ | fast, H100, k = 600 | 3.6 s | 77 | 84 s (30 it) | 20.721726 | +0.13% | 5 min |
| 3λ | fast, H100, k = 1000 | 4.7 s | 82 | 77 s (28 it) | **20.689422** | −0.027% (+0.50% over the primal) | 5 min |
| 4λ, ε 1e-5 | stock, k = 100 | 32 s | 180 | 1508 s (47 it) | 28.121719 | +1.88% | 25 min |
| 4λ, ε 1e-5 | stock, k = 300 | 41 s | 178 | (did not reach +1.88%) | 28.376464 | +2.81% | 31 min |
| 4λ, ε 1e-5 | fast stock replica, H100, k = 300 | 6.6 s | 176 | (28.153 at 45 it) | not certified | | 5 min |
| 4λ, ε 1e-5 | fast, H100, k = 600 | 5.8 s | 81 | 81 s (20 it) | **27.703616** | +0.37% | 5 min |
| 7λ | stock, k = 200 (projection, docs/gcd-calibration.md) | 230–330 s mean (c·I², c ≈ 3.3 s) | 140–300 | 4.5–9.2 h for 70–100 it | 50.855664 (earlier chain, ε 1e-4) | | 178 min |
| 7λ, ε 1e-4 | fast, H100, k = 600 | 37 s (14 s at iteration 1, 55 s at k = 600) | 95 | 34 s (2 it) to pass 50.855664 | **46.332069** | (no tight value) | 24 min |
| 7λ, ε 1e-5 | fast, H100, k = 600 | 44 s | 101 | 27 s (2 it) to pass 50.855664 | GCD 43.682653, not certified | | 40 min |

- **Batching alone does not pay on CPU.** On the c8a pod, 15 constraints per
  iteration halved the iterations to a given gap at 3λ but doubled the cost
  per iteration, because each Hessian needs k·(1 + penalty vectors) solve
  columns. After 25 minutes the CPU stock replica certified 20.880127 and the
  best batched setting 21.004274. At 2λ the stock replica led throughout
  (12.719540 against 12.791676).
- **On the GPU, extra solve columns cost little.** At 7λ one cuDSS solve takes
  3.7 ms with 1 column, 6.8 ms with 16, 31 ms with 200 and 182 ms with 1,200.
  A factorization takes 20 ms at 3λ, 31 ms at 4λ and 230–260 ms at 7λ. So
  the GPU run is bound by factorizations, and batching plus the cheaper line
  search cut those per unit of progress.
- **A larger constraint cap now pays.** At 4λ, one hour on an A10G with k = 1,500
  certified 27.607937 (+0.022%) (up to +1.17% against the relaxation value 27.288633) against 27.677904 (+0.28%) with k = 600; the runs match
  until the 600 cap binds at iteration 36 (docs/constraint-selection-survey.md, "Cap test
  at 4λ"). fast.py's default is now 1,500. At 3λ, k = 300 reached +0.75%, k = 600
  +0.13% and k = 1000 −0.027% in the same 5 minutes. Once k reaches its cap,
  merging the oldest constraints slows progress per iteration.

## Tightness check

| L | Tight IPM certificate | IPM primal | Fast GCD certified | Above the IPM certificate | Above the IPM primal | Proof margin | Correction |
|---|---:|---:|---:|---:|---:|---:|---|
| 3λ | 20.694913 | 20.586207 | 20.689422 | −0.027% | +0.50% | 2.9× | none |
| 3λ | 20.694913 | 20.586207 | 20.721726 | +0.13% | +0.66% | 1.04× | yes |
| 4λ | 27.601784 | 27.288633 | 27.703616 | +0.37% | +1.52% | 2.3× | none |
| 7λ, ε 1e-4 | none | none | 46.332069 | −8.9% against the previous certified 50.855664 | | 1.57× | none |
| 7λ, ε 1e-5 | none | none | not certified: GCD 43.682653 | | | 1.41× after correction | the correction raised the bound to 4,913,212 |

- **A GCD certificate below the IPM certificate is consistent.** The IPM's
  numbers are its certified dual bound and its primal value. The relaxation
  value lies between them, so a valid bound may fall anywhere above the
  primal. The 3λ k = 1000 dual is the first certificate tighter than the
  IPM's at 3λ.
- **y_m margin.** fast.py reports the unpenalized dual, so its certificates
  sit closer to the PSD wall than stock's. With the default margin 1e-6 the
  certifier needs its correction at 2λ and 3λ, and one 3λ correction
  overshot to 89.99. A margin of 1e-4 (a 0.01% cost) certified the same
  duals with no correction or a short one (`MARGIN=1e-4` in
  gcd/calib_cert.sh).

## 10λ: solved, not certified

- **The solve scales as projected.** Setup takes 95–98 s. One factorization
  takes 0.64 s, and an iteration takes 76 s on average over 26 iterations
  (k up to 427), with 92 factorizations per iteration and 5 GB of host
  memory (runs/20261103T0745Z-h100-gcdfast-L10-g-m15k600-eps1e-4).
- **At ε = 1e-4 the GCD value reaches 59.626477 in 26 iterations (33
  minutes).** Its iteration-12 checkpoint (60.399479) ran 30 minutes in the
  certifier's correction search without a result.
- **At ε = 3e-4 the margin is still 0.61.** A warm continuation from the
  iteration-26 field (`--init-d`) ran 21 iterations at 67.23 to 67.39, so the
  larger shift costs about 13%. Its iteration-11 checkpoint gives, at the
  certifier's best weight (β = 1/16), a shift of 1.891e-8 against a proof
  error of 3.085e-8. The other four weights give errors of 5.2e-8 to 2.9e-7.
  At 7λ with ε = 1e-4 the same pair was 2.45e-8 against 1.56e-8.
- **More solver time will not fix this.** Tripling ε left the shift no larger
  than 7λ's, while the proof error grows with the saddle size (628,481 rows
  at 10λ). 10λ needs a certifier proof error at least 1.7× smaller, or an ε near
  1e-3 at a tightness cost that extrapolates past 30%. I stopped here, per the margin
  rule.

## Projected cost to 100 λ²

Fast GCD on one H100 SXM ($3.99/hr), 15 constraints per iteration, k = 600,
60 iterations. 60 iterations gave GCD values +0.36% over the tight
certificate at 3λ and +0.37% (certified, 51 iterations) at 4λ. At 7λ the
value still fell 0.07% over the last 4 of 39 iterations. Stock is the
calibration's c·I² on 2 CPU threads for 70 iterations, with c scaled by the
CPU factorization time.

| L | Pixels (λ²·1600) | Factorization (H100) | Seconds per iteration | 60 iterations | $ | Stock, 70 iterations on 2 CPU threads |
|---|---:|---:|---:|---:|---:|---:|
| 3λ | 14,400 | 0.020 s, measured | 3.6, measured | 3.6 min | 0.24 | 30 min, measured |
| 4λ | 25,600 | 0.031 s, measured | 5.8, measured | 5.8 min | 0.39 | 75 min |
| 5λ | 40,000 | 0.070 s | 11 | 11 min | 0.71 | 2.1 h |
| 6λ | 57,600 | 0.14 s | 21 | 21 min | 1.40 | 3.1 h |
| 7λ | 78,400 | 0.25 s, measured | 37, measured | 37 min | 2.49 | 4.5 h |
| 8λ | 102,400 | 0.35 s | 54 | 54 min | 3.56 | 6 h |
| 9λ | 129,600 | 0.48 s | 73 | 73 min | 4.86 | 8 h |
| 10λ (100 λ²) | 160,000 | 0.64 s, measured | 76 measured over 26 it (k ≤ 427); 97 projected at k = 600 | 80–97 min | 5.3–6.4 | 10 h |

- Factorization time grows as L^3.7 from 4λ to 7λ and L^2.7 from 7λ to 10λ.
  The dense perimeter block of G⁻¹ (m = 4L/h pixels) is a growing share of
  it. Rows without "measured" interpolate between the measured sizes on
  that power law and scale the 7λ iteration time by the factorization time.
- Add setup: 6 s at 3λ, 11 s at 4λ, 38 s at 7λ, 98 s at 10λ (dolphindes'
  problem build, the assembly map and the HS kernels, all on the CPU).
- Certification is minutes on the desktop when no correction is needed (25 s
  at 7λ) and can exceed 45 minutes when the certifier enters its correction
  search, so the ε choice matters more than the solve time past 4λ.
- Every row past 7λ assumes the certifier can prove the dual. Today it
  cannot at 10λ (see "10λ"), so those rows price the solve only.

## Pitfalls found on the way

- **cuDSS HPD Cholesky hangs on some indefinite matrices at 7λ.** A line
  search trial point with 6 negative eigenvalues put the factorization into a
  GPU-side loop that never returned (gcd/cudss_hang.py reproduces it from a
  saved matrix). The Hermitian LDLᴴ factorization flags the same matrix in
  0.26 s through its inertia, so fast_gpu.py uses LDLᴴ and calls A positive
  definite when all n eigenvalues are positive. After any failed cuDSS
  factorization the INFO field must be reset to 0, or the next factorization
  is skipped and its solves return NaN.
- **ARPACK crawls on the GPU.** The min-eigenvector search needs a
  single-column solve per Arnoldi step, and at the GCD optimum the smallest
  eigenvalues cluster. fast_gpu.py caps ARPACK at about 400 solves and falls
  back to 16-column subspace iteration.
- **scikit-sparse 0.4 does not refuse indefinite matrices by default.** Its
  default analysis can pick a simplicial LDLᵀ. fast.py analyzes in supernodal
  mode, which raises on a matrix that is not positive definite. dolphindes
  calls `factor.L()` for the same reason.
- **Variants that failed.** A rank-1 penalty Hessian (2 g gᵀ / φ) and a pure
  damped Newton without penalty vectors both stalled at 1λ (4.99 and 5.97
  against 3.85): the subspace dual's optimum sits on the PSD wall, and the
  penalty passes do real work there. Capping the inner solve at 4–6 steps
  stalled at 4.8. Batching by inner-iterate history and by tiles was worse
  than by smooth modes.

## Files and runs

- gcd/fast.py (engine; CPU path), gcd/fast_gpu.py (GPU backend),
  gcd/fast_setup.py (problem setup, as gcd/calib_run.py),
  gcd/gpu_setup.sh, gcd/gpu_seq.sh, gcd/fast_job.sh, gcd/cert_local.sh,
  gcd/cudss_probe.py, gcd/cudss_l7.py, gcd/cudss_hang.py, gcd/py.sh.
- CPU runs: runs/20261103T0535Z-c8a.8xlarge-gcdfast-*. GPU runs:
  runs/20261103T0[678]*-h100-gcdfast-*. Certificates in each run's certs/ and
  certs.jsonl.
- Spend: $20.08 of the $25 budget. AWS c8a.8xlarge slot gcdfast, 1.79 h,
  $3.11; Runpod H100 SXM slots gcdgpu, 2.29 h, $9.17, and gcdgpu2, 1.95 h,
  $7.80. All three are down.
