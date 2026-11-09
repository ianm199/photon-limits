# Cost to the frontier: is scale a money problem?

2026-11-08. Ian's closing claim for the writeup: "scale in photonic bounds is now a money problem:
going further costs hundreds to thousands of dollars of compute, not new research." This doc tests
it per method from the runs on disk. It launched no pods and ran only small fits on the desktop.

Rules used here:

- A method passes at a size only if that size needs no new code.
- Every wall is either **money** (a bigger GPU, a longer run, more GPUs running existing code) or
  **engineering** (code that does not exist, or a precision or conditioning limit with no known
  fix).
- "Certified" means `certify` accepted the dual: a verified upper bound on that discrete
  instance. Nothing here is a continuum bound.
- Dollars for a run are its wall time at the pod's hourly price. Pod totals in the ledger are
  larger, because they include setup, gates and certificates.

## Verdict

**The claim holds for 2D emitter bounds at moderate loss, up to about 14λ tight and 20λ with fast
GCD. It fails past that, at low loss past about 7λ, and in 3D.** Confidence 0.15 that the claim
holds as written. Confidence 0.55 for the restricted claim: "in 2D at Im χ 1e-2, the next doubling
of area past 10λ costs $100–200 per certified tight bound with existing code, and fast GCD reaches
20λ for under $100 per bound."

- The money regime is cheap. The largest run existing code can do costs hundreds of dollars.
  Thousands of dollars buy more instances and sweeps at the sizes a few hundred dollars already
  reaches.
- Every frontier is set by one GPU's memory. No solver in the repo uses more than one GPU.
- Falsifier for the restricted claim: a 14λ completion-IPM probe on one B200 that runs out of
  device memory at every usable `--block`, or that takes over 1,500 s per iteration. A 10λ
  completion dual that the certifier refuses would also refute it.
  **That second falsifier fired on 2026-11-08.** The tight 10λ completion duals at ε 1e-10 and
  1e-8 both fail `certify sparse-ldos`, with one negative eigenvalue on null(L) that no y_ν raise
  moves (docs/2d-10lambda-2026-11-07.md). Until that is fixed, the tight route stops at 7λ, and the
  10λ claim rests on fast GCD.
- Cheapest experiment that most reduces uncertainty: that 14λ probe. Build field-sym-L561 and its
  symbolic analysis on a CPU pod (under $1), then two iterations on a B200 with `--schur-ooc`
  (about 1.5 h, about $12). It decides the one cell of the 2D table that carries the claim.

## Prices

| Hardware | $/h | Source |
|---|---:|---|
| Runpod H100 SXM 80 GB | 3.99 | pod costPerHr at launch (ledger.jsonl) |
| Runpod H200 141 GB | 5.29 | pod costPerHr at launch (ledger.jsonl, slot twod) |
| Runpod B200 180 GB | 7.99 | Runpod listing quoted in docs/2d-10lambda-2026-11-07.md |
| AWS p5.4xlarge, 1 × H100 | 6.88 (us-east-1), 8.94 (eu-west-2) | pod/prices.json |
| AWS p5.48xlarge, 8 × H100 | about 55 | 8 × the p5.4xlarge price; not fetched into prices.json |
| AWS c8a.8xlarge / c8a.16xlarge | 1.72 / 3.45 | pod/prices.json |
| AWS r7a.16xlarge (512 GiB) | 4.87 | pod/prices.json |

The H200 has the H100's fp64 rate and more memory. The B200's fp64 peak is below the H100's
(docs/2d-10lambda-2026-11-07.md). Bigger cards buy memory at the same fp64 speed.

Spend to date: 128 pods, 124.6 h, $300.78 in ledger.jsonl. Two pods were live at 02:30Z and are
not in it yet: twod (H200, since 23:45Z) and gpu (H100, since 23:35Z).

## 1. Measured runs

### (a) 2D tight completion IPM (completion/)

Mirror family (`--source-row axis`, Im χ 1e-2 unless noted), fp64, `--relax leaf --mirror
--batch-solves`. N is the pixel count, (40L + 1)².

| Size | N | Hardware | Iterations | Wall | Peak memory | $ (solve) | Certified | Run |
|---|---:|---|---:|---:|---|---:|---|---|
| 1λ / 2λ / 3λ | 1,681 / 6,561 / 14,641 | c8a.16xlarge, 16 threads | | 3.4 / 40 / 198 s per iteration | | | | docs/overnight-2026-11-03.md |
| 4λ, offset family | 25,600 | H100 | 68 | 2,908 s | | 3.22 | 27.601783903 | runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf |
| 4λ gate | 25,921 | H100 | 54 | 699 s | 23.4 GB (the same gate on the p5 pod, `--block 4096`) | 0.77 | 27.747845524 | runs/20261104T2132Z-H100-completion-L161m-gate |
| 4λ, Im χ 1e-4, ε 3e-11 | 25,921 | H100 | 74 | 905 s | | 1.00 | 1172.688187319 | runs/20261105T0148Z-H100-completion-ll161m-eps3e-11 |
| 7λ, ε 2e-8 | 78,961 | H100 | 58 | 4,032 s | 72.3 GB device | 4.47 (pod 5.84) | 43.623002736 | runs/20261104T2132Z-H100-completion-L281m-full |
| 7λ, ε 1e-10 | 78,961 | H100 | 58 | 4,267 s | | 4.73 | 43.083377449 | runs/20261105T0148Z-H100-completion-L281m-eps1e-10 |
| 7λ out-of-core check | 78,961 | H200 | 3 | 64.6–68.2 s per iteration | | | iterate-match to 8e-11 | runs/20261108T0000Z-H200-completion-L281m-ooc-check (on the pod) |
| **10λ, ε 1e-10 (pending)** | 160,801 | H200, `--schur-ooc` | 33 so far | 7,163 s at iteration 32; 236 s per iteration | 138 GB device, 160 GB host RSS | about 10.5 so far | pending | runs/20261108T0013Z-H200-completion-L401m-eps1e-10 (on the twod pod) |

The 10λ row comes from a read-only look at the pod's trace at 02:29Z. The run tracks the 7λ trace
about four iterations behind. At 7λ, μ rose over iterations 26–29, then full steps reached primal
feasibility at iteration 32. At 10λ, μ rose over iterations 25–32, and iteration 32 took steps of
0.22 and 0.65. That projects 62–68 iterations, 4.1–4.5 h and $22–24 of solve time. Neither its
results doc (docs/2d-10lambda-2026-11-07.md, "RESULTS-FULL") nor docs/week-results.md has the
final number yet.

### (b) 2D tight dense IPM (ipm/)

Offset family, n = (40L)² pixels, `ipm/ldos_ipm_gpu.py`.

| Size | n | Hardware | Iterations | Wall | Peak memory | $ (solve) | Certified | Run |
|---|---:|---|---:|---:|---|---:|---|---|
| 1λ | 1,600 | H100 | 87 | 9.1 s | | 0.01 | 3.8100939959 | runs/20261102T202500Z-H100SXM-l1route-v6-L1-imchi2-ipm-gpu |
| 2λ | 6,400 | H100 | 71 | 74 s | | 0.08 | 12.693390766 | runs/20261102T202500Z-H100SXM-l1route-v6-L2-imchi2-ipm-gpu |
| 2λ, Im χ 1e-4, ε 1e-12 | 6,400 | H100 | 110 | 135 s | | 0.15 | 205.116294566 | runs/20261102T230016Z-H100SXM-l1route-L2-imchi4-eps1e-12-x1e5-ipm-gpu |
| 2λ, Im χ 1e-4 | 6,400 | c8a.16xlarge | 78 | 3,435 s | | 3.3 | 205.1162945 | runs/20261104T033000Z-c8a.16xlarge-steprule-L2-imchi4-gpucpu-sdpt3-dstall |
| 3λ | 14,400 | H100 | 99 | 1,175 s | 64 GB | 1.30 | 20.694912954 | runs/20261102T190104Z-H100SXM-l1route-L3-imchi2-eps1e-8-ipm-gpu |
| 3λ, Im χ 1e-4, ε 3e-12 | 14,400 | H100 | 121 | 1,165 s | | 1.29 | 687.163155992 | runs/20261102T230423Z-H100SXM-l1route-L3-imchi4-eps3e-12-x1e5-ipm-gpu |
| 4λ | 25,600 | H200, `--lowmem` | 95 | 7,768 s | 140 GB | 11.4 (pod 15.37) | 27.601783939 | runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu |
| 3λ / 4λ, round-4 code | | H100 / H200 | timing only | 2.35 / 18.5 s per iteration | 51 / 134.5 GB | | | runs/20261103T201400Z-H100SXM-l1route-r4-bench, runs/20261103T200700Z-H200-l1route-r4-L4-bench |

### (c) 2D fast GCD (gcd/)

`--gpu --ls fast --inner newton --batch 15 --batch-mode modes`, one H100.

| Size | N | Hardware | Iterations | Wall | Peak memory | $ (solve) | Certified | Run |
|---|---:|---|---:|---:|---|---:|---|---|
| 3λ | 14,400 | H100 | 60 | 3.6 s per iteration | | 0.24 | | docs/gcd-fast.md |
| 4λ, ε 1e-7 | 25,600 | p5.4xlarge | | 240 s | 58.9 GB | 0.60 | 27.614351 | runs/20261104T0345Z-H100-gcdfast-L4-e7-k600 |
| 7λ, ε 1e-7, `--max-c 1500` | 78,961 | H100 | 61, then out of memory | 37 s per iteration | 70.7 GB held; a 15.8 GB request failed at 1,022 constraints | about 2.5 | 43.425381804 (checkpoint 58) | runs/20261105T0008Z-H100-gcdfast-L281-e7-c1500 |
| 3λ / 4λ / 5λ / 6λ / 7λ, Im χ 1e-4, ε 0 (`--max-c` 1,500; 1,000 at 7λ) | 14,400 / 25,600 / 40,000 / 57,600 / 78,400 | H100 | 81 / 106 / 88 / 68 / 63, each stopped at its time limit | 610 / 1,525 / 2,128 / 2,496 / 3,704 s | 51 GB on the GPU at 7λ | 0.68 / 1.69 / 2.36 / 2.77 / 4.11 | 696.744 / 1170.016 / 1609.452 / 2023.514 / 2395.670 (one checker) | runs/20261108T1857Z-h100-gcdlow-L*, docs/gcd-calibration.md |
| 10λ, Im χ 1e-4, ε 0 (`--max-c 600`) | 160,000 | H100 | 53 | 6,112 s | | 6.77 | refused: six negative eigenvalues on null(L) | runs/20261108T1857Z-h100-gcdlow-L10-k600 |
| 10λ, ε 1e-7 | 160,000 | p5.4xlarge | 25 (410 constraints) | 2,076 s | 80.8 GB | 5.16 (2.30 at Runpod's price) | 56.403402889 (through the correction) | runs/20261104T0345Z-H100-gcdfast-L10-e7-k1000 |

### (d) The certifier (certifier/)

| Mode and size | Problem size | Hardware | Wall | Memory | Result | Source |
|---|---|---|---:|---:|---|---|
| sparse-ldos, 4λ | saddle 145,940, factor nnz 10.7M | | | | certified | runs/20261104T2132Z-H100-completion-L161m-gate/cert.json |
| sparse-ldos, 7λ | saddle 345,380, nnz 29.3M | desktop | 27 s | | certified, no correction | docs/week-results.md |
| sparse-ldos, 10λ direct proof | saddle 628,481, nnz 62.7M | H200 pod CPU, 16 threads | 155 s | 9.9 GB | certified 56.403402889 | runs/20261108T0000Z-H200-gcd10-recert/e7-it25/cert-ycorr.err |
| sparse-ldos, 10λ with correction | same | same | about 660 s, 13 attempts | 10.2 GB | certified 56.403402889 | same directory, cert.err |
| verify2, 10λ | same | 16 threads | 995 s | | refused: error bound 5.8e-9 against shift 1.9e-9 | same directory, v2.json |
| dense-ldos, n_px 16,000 | one F(y) proof | desktop, 16 threads | 36.7 s | | | docs/g6a-dense-certifier.md |
| zone_certify GPU, 128 cells × l_max 24 | blocks up to 9,344 | H100 | 24–27 s per point, 205 s for 5 points | 13.2 GB planned | certified 15.263497 | runs/20261108-H100-zo128-gpu/cert.log |
| zone_certify GPU, 32 cells × l_max 128 | blocks up to 12,320 | H100 | 193 s GPU per point, 1,244 s in all | | certified 16.366016 | research/3d/README.md; runs/20261107T1925Z-H100-cert-n32-l128 |
| zone_certify GPU, 64 cells × l_max 128 | blocks up to 24,640 | H100 | 13–21 s GPU and about 60 s wall per block; stopped after 20 of 129 blocks | 38.7 GB planned | 20 blocks certified | research/3d/README.md |
| zone_certify GPU probe | n = 24,640 and 37,376 | H100 | | 38.7 and 77.0 GB planned | arithmetic probes pass | research/3d/README.md |

### (e) 3D zone bounds on the ball (research/3d/zone_opt.py, zone_certify.py)

Tangential dipole, d = 0.1λ, χ = 10 + 0.01i, R = 0.3λ, l_max 24 unless noted, one Runpod H100. Each
row is an optimization followed by a certificate on its own finite model.

| Model | Iterations | zone_opt wall | Certificate wall | $ (opt + cert) | Certified | Run |
|---|---:|---:|---:|---:|---|---|
| 32 cells, 4 bands | 106 | 69 s | 36 s | 0.12 | 15.177498 | runs/20261108-H100-zo32-gpu |
| 64 cells | 134 | 220 s | 74 s | 0.33 | 15.245759 | runs/20261108-H100-zo64-gpu |
| 128 cells | 176 | 930 s | 205 s | 1.26 | 15.263497 | runs/20261108-H100-zo128-gpu |
| 32 cells, l_max 48 | 134 | 360 s | 124 s | 0.54 | 15.215666 | runs/20261108-H100-zo32-l48-gpu |
| 64 cells, l_max 48 | 178 | 1,239 s | not run | 1.37 | not certified | runs/20261108-H100-zo64-l48-gpu |
| 128 cells, E34, 4 bands | 178 | 765 s | 170 s | 1.04 | 15.266431 | runs/20261108-H100-e34-sharp-n128 |
| 128 cells, E34, 10° caps | 53 | 303 s | 202 s | 0.56 | 12.954397 | runs/20261108-H100-e34-caps-n128 |
| 512 cells, one m = 1 block (float, lean mode) | | 21–22 s per block, 233 s run | | 0.26 | float value only | runs/20261107T2015Z-H100-lean-n512 |

A block of the zone dual at m has n ≈ cells × (3(l_max − m) + 1) rows: 9,344 at m = 0 for 128
cells and l_max 24.

### (f) 3D voxel bounds (research/3d, phase A0)

Cube with a z-dipole above it, χ = 5 + 0.1i, h = λ/12–λ/24, one c8a.8xlarge, CPU only.

| Voxels | Set (rows m) | Threads | Iterations | Wall | Certified | Run |
|---:|---|---:|---:|---:|---|---|
| 27 | per component / full 3×3 | 8 | 25 / 44 | 4.9 / 7.4 s | | runs/20261105T195409Z-x3d-vcheck-L3 |
| 125 | per component / full (1,125 constraints) | 8 | 37 / 37 | 11.6 / 13.3 s | full 1.1617558 | runs/20261105T195432Z-x3d-vcheck-L56 |
| 216 | per component / full (1,944) | 8 | 37 / 52 | 20.0 / 38.1 s | full 1.1433963 | same |
| 512 | per component (m 3,073) / full (m 9,217) | 16 | 61 / 56 | 133 / 255 s | 8.13673 / **6.08525** | runs/20261105T195712Z-x3d-scale-L8 |
| 512, χ 12 + 0.1i | per component / full | 16 | 57 / 60 | 133 / 300 s | 92.498 / 54.486 | same |

At 512 voxels the G build took 144 s and 5.9 GB (273k FDFD unknowns), and the constraint-set build
took 2,031 s, eight times the solve. The whole run cost about $1.20 of pod time.

## 2. Cost laws and projections

Exponents are log-log least-squares slopes with their standard error. With two or three points
the error understates the real uncertainty, so each projection also gives a range. Fits:
`pod/py.sh` on the numbers in section 1.

| Method | Quantity | Exponent | Points | Comment |
|---|---|---|---|---|
| Completion IPM, GPU | s per iteration vs N | 1.60 ± 0.02 (pairs 1.57, 1.64) | 4λ, 7λ, 10λ | Mixes H100 in core and H200 out of core. The Schur Cholesky grows as m³ and takes 15% of a 10λ iteration, so the exponent rises with size |
| Completion IPM, CPU | s per iteration vs N | 1.87 ± 0.05 | 1λ, 2λ, 3λ | |
| Dense IPM, GPU | s per iteration vs n | 1.20 ± 0.04 to 3λ; 3.6 from 3λ to 4λ | 1λ–4λ | 4λ needs `--lowmem` on an H200 |
| Dense IPM | memory vs n | 2.17 | 3λ, 4λ | 13 n × n complex matrices at 4λ |
| Fast GCD, GPU | s per iteration vs N | 1.34 ± 0.11 | 3λ–10λ | Factorization time 1.52 ± 0.13 |
| Fast GCD | memory | about 1.1–1.2 kB per pixel and constraint | 7λ, 10λ | Two points: 86.5 GB at N 78,961 and 1,022 constraints; 80.8 GB at N 160,000 and 410 |
| Sparse certifier | factor nnz vs saddle size | 1.21 ± 0.03 | 4λ, 7λ, 10λ | Time from 7λ (desktop) to 10λ (pod) grows with exponent 2.9; nested dissection predicts 1.5 |
| zone_opt, GPU | s per iteration vs cells, l_max 24 | 1.51 ± 0.10 (pairs 1.34, 1.69) | 32, 64, 128 | Iterations grow as cells^0.37. Dense block algebra predicts 3 once the blocks are large |
| zone_opt, GPU | s per iteration vs l_max | 2.05–2.09 | l_max 24, 48 | Dense block algebra predicts 4 |
| zone_certify | planned GPU peak | 9.3 GB + 48.5 bytes × n² | n = 9,280, 24,640, 37,376 | Max block n: 37,900 on an H100, 51,900 on an H200, 59,200 on a B200 |
| Voxel IPM, full 3×3, CPU | s vs voxels | 2.2 (216 → 512; 8 → 16 threads) | 27–512 | Small sizes are overhead. Cholesky of m = 18V + 1 predicts 3 |

### Projections

**(a) Completion IPM.** One iteration is the out-of-core Schur Cholesky, scaled from 10λ's 36 s as
m³, plus everything else, scaled from 10λ's 201 s as N^1.43 to N^2.0 (the GPU and CPU ladder
exponents). Iterations: 53 at 4λ, 58 at 7λ, 62–68 projected at 10λ; 62–75 used below.

| Size | N | Schur m | s per iteration | Wall, 62–75 iterations | Schur in pinned host memory | Device state outside the Schur matrix | Fits | $ |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| 10λ | 160,801 | 161,203 | 237 measured | 4.1–4.9 h | 105 GB | 48–54 GB estimated; 138 GB pool peak measured with a 40 GB factor budget | H200, measured | 22–26 (H200) |
| 14λ | 314,721 | 315,283 | 795–1,040 | 14–22 h | 398 GB | 100–124 GB if the estimate holds; up to about 235 GB if the whole 10λ pool peak is live | B200 if the estimate holds | 109–173 (B200) |
| 20λ | 641,601 | 642,403 | 3,700–5,500 | 64–114 h | 1.65 TB | 220–300 GB | No single GPU | 340–910 if it fit (H200 to B200) |

**Probe, 2026-11-08: not run. Host RAM blocked it before the GPU question was reached.**

- field-sym-L561-imchi2 was built on an AWS c8a.4xlarge in 19 s, and its sparse spec in 20 s.
  The symbolic analysis took 64 s and 10.7 GB. Each mirror block has about 10,400 supernodes,
  25.6M lower entries of E′ (2.03× 10λ) and a largest clique of 2,413 (1,793 at 10λ). The Schur
  lower triangle is 397.6 GB. Run: runs/20261108T0245Z-c8a.4xlarge-build-L561.
- The run needs about 515 GB of host memory: the 398 GB of pinned tiles, plus about 115 GB for the
  rest of the process. That figure doubles 10λ's 57 GB outside the tiles; 10λ's peak RSS was 162 GB.
- Runpod's single-B200 pod had a container limit of 283 GB (US-CA-2; host 2.27 TB, 224 cores). It
  was taken down before any copy, after 4.5 minutes and $0.60. No host offered a B200 with 480 GB
  per GPU (`MIN_RAM_GB`, new in pod/runpod_pod.sh). No 2× B200 pod was in stock in six tries
  between 03:05 and 06:10Z. A 2× B200 pod would have 566 GB at the same ratio.
- A B300 host did offer 480 GB per GPU. That pod was taken down after 2 minutes and $0.28
  without a run. The B300's published fp64 rate is a small fraction of the B200's, so its
  timings would not answer the B200 question.
- Projection from the measured 10λ run, which took 255 s per iteration on the H200 (36 s of it
  the out-of-core factorization). The other 219 s scale as N^1.43 to N^2.0 to 570–840 s. The
  factorization scales as m³ to 270 s at H200 fp64 speed, or about 450 s at the B200's lower fp64
  peak. That gives 840–1,290 s per iteration, 14.5–27 h for 62–75 iterations, and $116–215 on one
  B200 if one held it, or twice that on a 2× B200 pod. The upper end is close to this section's
  1,500 s falsifier.
- What decides the cell is still the device state outside the Schur matrix. The next attempt
  needs a 2× B200 pod (about $16 for two iterations) or any B200 host with at least 520 GB.
  Probe spend: $0.97 of $25.

**10λ certificate, 2026-11-08: the tight dual does not certify.** The ε 1e-10 run took 65
iterations at 255 s on one H200 and cost $34 with its probes. The ε 1e-8 rerun followed the same
path, then was stopped at iteration 47 ($23.74). Every late dual from both runs has one eigenvalue
of F(y) between −3e-8 and −3e-9 on null(L). The time and memory columns of the 10λ row hold. The
certificate column does not: the tight route's cost per certified bound at 10λ is unknown until
the cause is found. The leading candidate is the mirror reduction's averaging of U.

**(b) Dense IPM.** The repo's own projection (docs/l1-ldos-route.md) needs 2 × H200 at 5λ (51 GB
Schur, 25.6 GB per matrix, about $53) and 8 × H200 at 6.5–7λ ($165–410). All of those need
distributed dense algebra (cuSOLVERMp, SLATE), which does not exist here. One 7λ matrix is 98 GB,
and the solver holds 10–13 of them.

**(c) Fast GCD.** Time per iteration scaled from 10λ's 76 s as N^1.2 to N^1.5; 60 iterations.
The constraint cap k is the largest that fits at about 1.2 kB per pixel and constraint.

| Size | N | s per iteration | 60 iterations | $ on H100 / H200 | Max k on H100 / H200 / B200 |
|---|---:|---:|---:|---:|---|
| 10λ | 160,000 | 76 measured | 1.3 h | 5 / 7 | about 410 measured at 80.8 GB |
| 14λ | 313,600 | 169–208 | 2.8–3.5 h | 11–14 / 15–18 | 210 / 370 / 480 |
| 20λ | 640,000 | 400–605 | 6.7–10 h | 27–40 / 35–53 | 100 / 185 / 235 |

Fewer constraints give a looser bound. How loose a 20λ bound is at 185 constraints is unmeasured.
At 10λ, 410 constraints gave 56.403. docs/g7-open-release.md's default is about 200.

**(d) Certifier.** Sparse mode, scaled from the 10λ direct proof (155 s, 9.9 GB, 16 threads).

| Size | Saddle | Factor nnz | Memory | One proof | With correction (×4.3 at 10λ) | $ on c8a.8xlarge |
|---|---:|---:|---:|---:|---:|---:|
| 14λ | 1.23M | 141M | 22 GB | 424–1,087 s | 0.5–1.3 h | 1–2 |
| 20λ | 2.51M | 335M | 53 GB | 1,235–8,574 s | 1.5–10 h | 3–17 |

Dense mode projects to 45–55 min and 197 GB at 7λ, and 6–8 h and 820 GB at 10λ, which no 768 GB
instance holds (docs/g6a-dense-certifier.md). Sparse mode covers every size the field-form solvers
reach, so dense mode only matters for the dense IPM.

**(e) 3D ball.** Block size n₀ = cells × (3 l_max + 1). The certifier's memory comes from the
fitted plan above. zone_opt's memory at these sizes was never measured.

| Model | n₀ | Certifier peak | GPU | zone_opt wall (exponent 1.7 to 3 in cells, 2 to 4 in l_max) | Certificate wall | $ |
|---|---:|---:|---|---:|---:|---:|
| 128 cells × l_max 24 | 9,344 | 13 GB | H100 | 930 s measured | 205 s measured | 1.3 |
| 64 cells × l_max 128 | 24,640 | 39 GB | H100 | 3–23 h | about 2.2 h (129 blocks at about 60 s) | 21–100 |
| 512 cells × l_max 24 | 37,376 | 77 GB | H100 (probe passed); zone_opt may need an H200 | 4.5–27 h | about 1 h | 22–115 |
| 64 cells × l_max 256 | 49,216 | 127 GB | H200 | 14–360 h | 6–9 h | 105–1,950 (H200) |
| 512 cells × l_max 48 | 74,240 | 277 GB | none | | | |
| 512 cells × l_max 128 | 197,120 | 1.9 TB | none | | | |

**(f) 3D voxels.** The 1λ cube is 8,000 voxels at λ/20, n = 24,000 complex unknowns. That is close
to the 2D 4λ dense instance (n = 25,600).

| Piece | Projection | Hardware | $ | Status |
|---|---|---|---:|---|
| G build | about 824k FDFD unknowns, 25 GB fill, 1–1.5 h (fill as N^4/3 from 512 voxels) | c8a.8xlarge | 2–3 | Existing code |
| Constraint-set build | 2,031 s at 512 voxels; scaling unmeasured | CPU | unknown | Existing code; the main unmeasured risk |
| Per-component solve (m 48,001) | 60–95 iterations at 18.5–83 s, 0.3–2.2 h; about 117 GB by the n^2.17 memory law | H200 | 2–12 | Existing code (`--gop dense` takes 3D per-component instances unchanged, docs/3d-plan.md X3); never run at this size |
| Per-component certificate | dense-ldos, about 10 min, about 40 GB | CPU | under 1 | Existing code |
| Full 3×3 solve (m 144,001, Schur 166 GB) | 30–270 h by exponents 2.2–3 from 512 voxels | r7a.16xlarge (512 GiB) | 146–1,316 | Existing CPU code; voxel_ipm.py has no GPU path |
| Full 3×3 certificate | SDPA text about 660 GB, or a structured reader | | | The reader does not exist |
| 2λ cube (64,000 voxels) | one complex matrix is 590 GB; the dense IPM holds 10–13 | none | | No 3D field-form solver exists |

## 3. Walls

| Wall | Where it hits | Class | Evidence |
|---|---|---|---|
| One GPU's memory, completion IPM | Past 14λ. Possibly at 14λ | Engineering past 14λ. Money (B200) at 14λ if the device state fits | Section 2(a). The device state outside the Schur matrix grows with N (E′ at 10λ is 2.36× its 7λ size). At 20λ it is 220–300 GB. Only the Schur matrix is out of core |
| One GPU's memory, dense IPM | 5λ | Engineering | 4λ needs 134.6–140 GB on an H200. 5λ needs about 330 GB. Distributed dense algebra is not written |
| One GPU's memory, fast GCD | Never as a hard wall | Money | Memory scales with N × constraints, so a bigger card or fewer constraints always fits. Fewer constraints cost tightness |
| One GPU's memory, zone certifier | n₀ above 37,900 (H100), 51,900 (H200), 59,200 (B200) | Money below, engineering above | Fitted plan from the H100 probes. The m blocks are independent, so a driver could spread them over GPUs. No such driver exists |
| More than one GPU | Every method | Engineering | No solver queries the device count or uses NCCL. Each runs on the current device. Independent runs can share an 8-GPU node, one process per card, which is money |
| Out-of-core Schur (docs/ooc-schur.md) | 10λ completion | Passed: built and in use | completion/ooc_cholesky.py and `cipm.py --schur-ooc`: 23 of 23 checks, 7λ iterate-match to 8e-11 on an H200, 36 s factorization at 10λ against 35 s scaled from in core. Host memory grows as m² (105 GB, 398 GB, 1.65 TB), which is money |
| fp64 precision at Im χ 1e-2 | None seen through 10λ | Money | ε 1e-10 costs about 0.006% at 7λ (the bound moves 2.7e7 per unit ε). Proof error 6–7e-13 at 7λ and 10λ. The 7λ ε 1e-10 dual needed a 1.4e-4 correction, which the certifier makes |
| fp64 precision at Im χ 1e-4 | Between 7λ and 10λ, by model | Engineering, confidence 0.5 | The bound moves 7.6e10 per unit ε at 4λ. The proof floor grew 45× from 2λ (1.2e-13) to 4λ (5.4e-12), and the smallest certifiable ε at 4λ is about 1.5e-11. If tr X\* grows as L and the floor as N to N^2.8, the margin costs 0.3–2% at 7λ and 0.6–16% at 10λ (assuming the bound grows as L). The fix is a double-double y, a double-double Aᵀ(y) for the last steps, and a certifier that reads it. None is built (docs/precision-research.md). At 3λ and Im χ 1e-4 the dense IPM at ε 1.5e-8 certified 36,107 against a raw 423.6; ε 3e-12 certified 687.16. Low loss forces a tiny ε |
| Low-loss fast GCD certification | 10λ: the certifier refuses at ε 0 and ε 1e-7. 3λ to 7λ certify at ε 0 | Engineering, confidence 0.5 | The proof error is not this wall. With double-double residuals it is 7e-14 to 5.5e-13 from 3λ to 7λ, growing about as N, and reaches the 3e-12 shift near 16λ on the fit. At 10λ F(y) has six negative eigenvalues on null(L) at every field and both ε, and the y_ν correction cannot reach them (docs/gcd-calibration.md, "10λ"). An ε that clears them, or a conversion against dolphindes' own operator, is untested. verify2 refuses every low-loss GCD dual, so these stay one-checker |
| R growth in dense mode | Im χ 1e-4 | Engineering for dense mode only | Best proven R 1.3e9, 2e10, 1e11 at 0.5λ, 1λ, 2λ (docs/g6a-dense-certifier.md, E2). Sparse mode is R-free, because row ν is a constraint |
| Low-rank solvers past 1λ | cuLoRADS, solver-rs | Engineering; not needed | cuLoRADS did not converge on the 1λ instance in 3 h. solver-rs's inner L-BFGS stalls past 0.5λ, and its 1,560 px run never certified. Both are archived (archive/README.md). The IPMs and fast GCD cover those sizes |
| Low-loss IPM stops | Completion IPM at 4λ Im χ 1e-4 | Engineering for lower bounds | Runs stop on `schur_not_pd` with an infeasible primal. The duals still certify, so upper bounds are unaffected. No proved bracket exists at 4λ |
| Certifier time and memory, sparse mode | 20λ | Money | 1.5–10 h and 53 GB on a CPU pod, $3–17 |
| Second checker (verify2) | 10λ | Engineering | It refused the 10λ dual: its rounding bound 5.8e-9 is 3× the shift. Its inertia count agrees with the certifier's. An independent second proof past 7λ needs a sharper residual bound |
| Dense certifier memory | 10λ | Engineering; sparse mode covers it | 820 GB at 160,000 pixels. The kernel-table G is not built |
| 3D continuum | Every zone value | Engineering | C20 and C21 (research/3d/README.md): the values bound their finite models only. E34 is necessary; sufficiency is unproved. Obligation 2 of the continuum chain is unfinished; Codex puts 0.30 on it closing. More cells and larger l_max buy finer finite models only |
| 3D voxel builder at χ = 10 | Every voxel bound at high index | Engineering | The Yee grid at λ/20–24 overshoots the continuum global bound 63.33 by 1.4–2.7× (85.1–170.9). The voxels nearest the dipole set the value, and the error does not fall cleanly with h. The fix is a collocated (DDA) builder that does not exist, or grids far past the dense wall |
| 3D voxels past 1λ | 2λ cube | Engineering | 590 GB per complex matrix. A 3D field-form or completion solver does not exist |
| 1λ cube, full 3×3 certificate | 1λ | Engineering | SDPA text is about 660 GB. The structured reader is not built (docs/3d-plan.md, A4 gate) |

## 4. Verdicts

**(a) Completion IPM: passes at 10λ, likely passes at 14λ, fails at 20λ.** 10λ runs on one H200
with existing flags at 237 s per iteration, matching the 265 s prediction, and should finish for
about $25. 14λ needs about 14–22 h and $110–175 on a B200. Its device state is the open question:
it fits only if the 10λ live set is near the 48–54 GB estimate, and the 138 GB pool peak leaves
that open. 20λ needs 220–300 GB of device state, and no code splits it across GPUs. At Im χ 1e-4
the precision wall likely arrives first, between 7λ and 10λ. For fast GCD the low-loss wall is
also between 7λ and 10λ. It comes from an infeasible 10λ dual; the proof error stays far below the shift (section 3).

**(b) Dense IPM: fails at 5λ.** It needs distributed dense algebra past one H200. The completion
IPM replaces it at every size from 4λ up, so this wall costs the project nothing.

**(c) Fast GCD: passes to 20λ.** Its memory scales with pixels times constraints, so any size fits
by trading constraints for memory. A 20λ solve costs $35–53 on an H200. Two risks remain: how
loose the bound gets at about 185 constraints, and whether the 20λ dual certifies. The 10λ dual
needed the correction search.

**(d) Certifier: passes to 20λ in sparse mode.** A 20λ proof costs $3–17 of CPU time. The second
checker already fails at 10λ, so past 7λ every number rests on one checker. The zone certifier
passes up to blocks of about 59,000 rows on a B200.

**(e) 3D zone bounds: pass to the single-GPU limit on finite models, fail for the ball.** 512 cells
at l_max 24 and 64 cells at l_max 128 cost about $20–115 each. 64 cells at l_max 256 needs an H200
and $105–1,950, which is uncertain mostly through zone_opt's l_max exponent. Past blocks of 59,000
rows nothing fits one GPU. No amount of compute turns these into a bound on the ball until the
continuum argument closes.

**(f) 3D voxels: the 1λ per-component bound passes, everything past it fails.** It is about
$10–20 with existing code. Two pieces are unmeasured at that size: the constraint-set build and
the per-component solve. The full 3×3 set at 1λ solves on a big CPU pod for $150–1,300, but
nothing can certify it. The 2λ cube and any χ = 10 voxel bound need code that does not exist.

**Overall.** In 2D at moderate loss, existing code reaches 10λ tight for about $25, very likely
14λ tight for $110–175, and 20λ with fast GCD for under $100. That part of the claim is true, and
it is cheaper than "hundreds to thousands". Past 14λ tight, at low loss past about 7λ, and in 3D,
the next step needs new code: multi-GPU device state, a double-double dual chain, a 3D field-form
solver, a DDA builder, or the continuum proof. Confidence 0.15 that the unqualified claim holds.
Confidence 0.55 for the restricted 2D claim above. The falsifiers and the cheapest experiment are
in "Verdict" at the top. A second cheap experiment is a 7λ Im χ 1e-4 completion run on an H100
(about $6–8): if it certifies with under 1% margin cost, the low-loss wall moves out to 10λ or
beyond. Fast GCD has since certified 7λ at Im χ 1e-4 with no ε for $4.11 (2395.670, one checker),
and the certifier refuses its 10λ duals at ε 0 and ε 1e-7 (docs/gcd-calibration.md). So the
low-loss wall for GCD sits between 7λ and 10λ, set by an infeasible 10λ dual.

## 5. What a budget buys

Only projections from section 2. Every size listed runs on existing code.

| Budget | 2D tight (completion IPM) | 2D fast GCD | 3D ball, finite models | 3D voxels |
|---|---|---|---|---|
| $1k | Many 10λ runs at about $25 (loss, frequency, ε ladders). 5–9 runs at 14λ if the B200 probe passes | Every size to 20λ at several ε and constraint counts: $40–70 per certified 20λ bound | The full ladders to 512 cells × l_max 24 and 64 cells × l_max 128, with room to spare. One 64 × 256 model at the low end of its range | The 1λ cube per-component bound, several times. One full 3×3 1λ solve on CPU, uncertified |
| $10k | The same sizes, about 50 runs at 14λ. No 20λ tight run | The same sizes, hundreds of runs | 64 × 256 with margin. Nothing past blocks of 59,000 rows | The same. No 2λ cube |

$10k buys about ten times the breadth of $1k, at the same largest sizes.

## Sources

ledger.jsonl; pod/prices.json; docs/week-results.md; docs/2d-10lambda-2026-11-07.md;
docs/gpu-spend-audit.md; docs/g7-open-release.md; docs/ooc-schur.md; docs/precision-research.md;
docs/l1-ldos-route.md ("Memory", "Card"); docs/gcd-fast.md ("Projected cost to 100 λ²");
docs/g6a-dense-certifier.md (E1, E2); docs/3d-plan.md; docs/review-2026-11-07-performance.md;
research/3d/README.md (512 voxels; A2 at R = 0.3λ; "Overnight 2026-11-07/08"; claims C20, C21);
archive/README.md; HANDOFF.md; the run directories named in each table. The live 10λ trace was
read on the twod pod at 02:29Z.
