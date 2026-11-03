# Solver conventions: cuLoRADS 1.1.0 and cuHALLaR

Measured on 2026-11-01 (G2a) on one NVIDIA L4, driver 595.112.07, using max-eigenvalue SDPs with known answers
(`archive/culorads/g2a/gen_maxeig.py`; `archive/culorads/g2a/instances/truth.json` holds lambda_max and the top eigenvector of each).
Raw runs are in `runs/*-L4-*`. Nothing here is certified; the certifier recomputes every bound from the SDPA file.

## The test problem and the SDPA names used below

SDPA file: m constraints, `c` (the header vector), matrices `F_0 ... F_m`.

- SDPA y-form (the "dual" in SDPA terms): minimize `c.y` subject to `F(y) = sum_i y_i F_i - F_0 >= 0`.
- SDPA X-form: maximize `F_0 . Y` subject to `F_i . Y = c_i`, `Y >= 0`.

Max-eigenvalue SDP: `m=1, c=[1], F_1=I, F_0=M`. Then `y_1 = t`, the optimum is `lambda_max(M)`, and `Y = v v^T` (trace 1).

Both solvers read the same file but think in the opposite direction. They treat `Y` as their primal variable `X`, with
`C = -F_0`, `A_i = F_i`, `b = c`, and they minimize `C . X`. Their reported objective is therefore `-F_0 . Y = -c.y`.

## Rules for the certifier

1. SDPA `y = -dual / s` for cuLoRADS and `y = -p` for cuHALLaR. Both solvers return the negated y. `s` is 1 on small
   instances and 1000 on G1 (see "cuLoRADS dual scale").
2. The solver objective is `-lambda_max`, never `+lambda_max`. Do not use it as a bound.
3. The raw cuLoRADS dual is slightly infeasible: `lambda_min(F(y))` was -3.9e-5 to -5.8e-5 on all three instances, so
   `c.y` sits below the true optimum. The certifier must shift y until `F(y) >= 0` in fp64 and report the shifted value.
4. cuHALLaR's dual includes a trace-bound term `theta >= 0`. The valid bound is `c.y + tau*theta`, and it only holds when
   `Tr(Y) <= tau` is true for every feasible Y. Max-eig has `Tr Y = 1`, so any `tau >= 1` is valid there.
5. Never trust the sign of `p` or the split between `theta` and `p` across runs (see the cuHALLaR table). Always rebuild
   `S = F(y) + theta*I` from the file and check `lambda_min(S)` in fp64.

## cuLoRADS 1.1.0

Command: `bin/cuLoRADS --filePath X.dat-s --outputPath DIR --timeSecLimit T --juliaWarmStart false`.

- Default `--optSense false`. The log's "primal objective value" and "dual objective value" equal `-c.y`:
  5x5 `-2.193106` / `-2.193075` (truth `-2.193133`), 50x50 `-9.477750` / `-9.477735` (truth `-9.477785`),
  two blocks `-3.392371` / `-3.392344` (truth `-3.392384`). The packaged `tiny.dat-s` agrees: `F_0` has +1 off the
  diagonal, the answer `F_0 . Y = 2` is reported as `-2`.
- `dual` (in `<input>.out.mat`) is a vector of length m. `dual = -y`: 5x5 `-2.1930748` vs lambda_max `2.1931330`;
  50x50 `-9.4777351` vs `9.4777845`; two blocks `-3.3923445` vs `3.3923838`.
- `primal_sdp` is one factor U per SDP block, in the block order of the file. `X_b = U_b U_b^T` is the SDPA `Y` block.
  Checked: `tr(X) = 1.000002`, `M.X = 2.193106`, top eigenvector overlap 0.99999. In the two-block case the block
  without the maximum has `tr(X) = 2e-5`, the block with it has `tr(X) = 1.0`. `primal_lp` is `[0]` (no LP part).
- `--optSense true` changes `C` to `+F_0`. The objective is then `min F_0 . Y = lambda_min` (5x5: `-2.568358` vs
  `-2.568360`) and `dual = -2.5683553`, which is `lambda_min` itself. Avoid it; the certifier assumes the default.
- The `.out.mat` is MATLAB v7.3 (HDF5). `scipy.io.loadmat` raises "Please use HDF reader for matlab v7.3". Use `h5py`:
  matrices come out transposed (`U` is `(rank, n)`), `primal_sdp` is an object-reference array. See
  `archive/culorads/g2a/inspect_run.py`.
- Solving does not need a CUDA toolkit. The log prints a "Could not (fully) discover the local CUDA toolkit ... nvdisasm"
  error block on every start; it is harmless.


### cuLoRADS dual scale (found on G1, 2026-11-02)

On `g1-modeconv-60x96` (c = (0, ..., 0, 1, 2300)) the `dual` in `out.mat` is 1000 times too large. The solver's printed
objectives are in the file's units, but `c.(-dual)` is 1000 times the printed dual objective, in both an unconverged run
(83838.6 vs -83.8386) and a converged one (978.644 vs -0.9786441). On the G2a toy instances (c = [1]) the factor is 1.
Dividing by 1000 gives a `y` with `c.y` = the printed dual objective, and that `y` certifies; the undivided `y` certifies
only to 978.69 on a true value of 0.9786. The G4 LDOS family (m = 801, one 801 block, no LP block, c_nu 230 on imchi2)
shows the same factor 1000 on all four loss levels, so it is not tied to the LP block or to the size of c, and the
earlier guess `10^floor(log10(max|c|))` is wrong. The G5a auxiliary trace-bound SDPs (c = (0, ..., 0, 1)) show 1000 too
(runs `*-L4-aux-*-culorads`). The G2a toy instances (m = 1, c = [1]) show 1. Read the factor off
every run: `archive/culorads/g2a/certify_run.py` takes `c.(-dual)` over the printed dual objective and accepts it only when within 1%
of a power of ten. Check this ratio on every run. The certifier does not depend on it, so a wrong factor gives a worse bound, never a false one.

## cuHALLaR 1.0

Command (run from the `cuHALLaR` directory): `./bin/cuHallar -i X.dat-s -p primal.csv -d dual.csv --trace_bound TAU --time_limit T`.

- The executable is `bin/cuHallar`. `./bin/cuHALLaR` does not exist on Linux.
- It reads one SDPA block only. The two-block file crashed it: `BoundsError: attempt to access 1-element Vector{Int64}
  at index [2]` while reading the model. Merge the blocks into one block-diagonal block first
  (`archive/culorads/g2a/merge_blocks.py`); that 10x10 instance solved exactly.
- SDPA input needs `--trace_bound`. The README says it defaults to -1 for SDPA input; we always passed a value.
- `dual.csv` is one line `[theta, p_1, ..., p_m]`. The dual matrix is `S = -F_0 - sum_i p_i F_i + theta*I = F(y) + theta*I`,
  so `y = -p`. Weak duality gives `max F_0.Y <= c.y + tau*theta`. The unscaled dual objective in the log is
  `b.p - tau*theta = -(c.y + tau*theta)`.
- `primal.csv` is `Y` (n x r), one row per matrix row, with `X = Y Y^T`. It is not scaled by tau: `tr(YY^T) = 1` in
  every run.
- The log's "Primal Obj" and "Dual Obj" are divided by tau. "Primal val unscaled" is the real objective, `-F_0 . Y`.
  For tau = 10 on the 50x50: Primal Obj `-0.94778`, unscaled `-9.47784`.
- The split between `theta` and `p` moves with tau on the same problem (50x50, truth lambda_max `9.4777845`):

  | tau | theta | p | bound `y + tau*theta` | lambda_min(S) |
  |---|---|---|---|---|
  | 1 | 9.4777845069 | -1.6e-14 | 9.4777845069 (error -1.8e-15) | -5e-16 |
  | 1.0000001 | 9.4777760 | -8.5e-6 | 9.4777855 (+9.5e-7) | -7e-15 |
  | 1.001 | 2.9e-5 | -9.4777559 | 9.4777845 (+2.9e-8) | -1e-14 |
  | 1.5 | 1.2e-4 | -9.4776662 | 9.4778437 (+5.9e-5) | -1e-14 |
  | 2 | 1.1e-4 | -9.4776728 | 9.4778962 (+1.1e-4) | -7e-15 |
  | 3 | 5.3e-5 | -9.4777310 | 9.4778915 (+1.1e-4) | -1e-14 |
  | 10 | 0 | -9.4777871 | 9.4777871 (+2.6e-6) | +2.6e-6 |

  Every row is a valid upper bound to the stated precision (default tolerances 1e-5). The dual stays valid when tau is
  loose, but the bound degrades to about 1e-4 (the trace term multiplies the leftover theta).
- Small matrices can stall it. The 5x5 instance never converged: with tau = 1 and tau = 2 it ran into the time limit
  (120 s and 60 s) with gap 0.28 and 0.40. Its dual at tau = 1 is still a valid bound (`theta = 4.29`, `S > 0`) but loose.
  The 10x10, 50x50 instances converged in 0.2 s and 1.3 s.

## Environment

- AMI `ami-00dc060a4dfb01df5` (Deep Learning Base OSS NVIDIA Driver GPU, Ubuntu 24.04), driver 595.112.07, driver-API
  CUDA 13.2, L4 (compute capability 8.9, 23034 MiB), AMD EPYC 7R13, 4 vCPU, 15 GiB RAM, kernel 7.0.0-1014-aws.
- The AMI exports `LD_LIBRARY_PATH=/usr/local/cuda-13.2/...` and puts CUDA 13.2 on `PATH`. With that, both solvers load the
  system CUDA libraries before their own and fail:
  `cuHallar: symbol lookup error: .../libcublas.so: undefined symbol: cublasLtDDDMatmulAlgoGetHeuristicForStream, version libcublasLt.so.13`
  and cuLoRADS exits 127. The driver was new enough. Fix: `unset LD_LIBRARY_PATH CUDA_HOME CUDA_PATH CUDA_ROOT` and remove
  the cuda entries from `PATH` before running (done in `archive/culorads/remote/install.sh` and `solve.sh`). Logs:
  `archive/culorads/g2a/install-logs/attempt1-ld-library-path-failure.txt`.
- cuLoRADS v1.1.0: `cuLoRADS-1.1.0-linux-x86_64.tar.zst` sha256 `6f055f8866d2c985db4d042862ca1e2f39bc23c5fa6adcf4012470bc6bf7496c`
  (matches the release note and the `.sha256` asset). `verify_install.sh` passed; `run_example.sh` solved `tiny.dat-s`
  ("Problem Solved", 2.92 s).
- cuHALLaR has no GitHub release. `github.com/OPTHALLaR/cuHALLaR/releases` is empty. The binary is a git-lfs file,
  `cuHALLaR.tar.xz` (1457991204 bytes), in the repo. We fetch it from `media.githubusercontent.com` at commit
  `790680ff374dcea8d41ab9b23e9501cfa93906bd` ("Binary architecture fix", 2026-08-17) and check the sha256 against the
  LFS pointer: `d7d97261f8cd6db9e431815edd9b84d0783bfa04e8b220e4c35259409ff9c1c2`. `--run_tests` passed (HSLR and SDPA).
- cuHALLaR's README says it is free for academic use. The repo `LICENSE` is MIT, but the README sentence limits free use to academic work.
  Ask Ian before using it beyond this study.

## Timing (L4, one pod session; wall includes Julia process start and GPU init)

| solver | instance | wall s | solver-reported s | result |
|---|---|---|---|---|
| cuLoRADS | maxeig_5 | 9.8 | 2.38 | solved, gap 5.8e-6 |
| cuLoRADS | maxeig_50 | 10.5 | 2.44 | solved, gap 7.6e-7 |
| cuLoRADS | maxeig_2blk | 9.9 | 2.40 | solved, gap 3.3e-6 |
| cuHALLaR (tau 1) | maxeig_5 | 130.0 | 121.9 | time limit, gap 0.28 |
| cuHALLaR (tau 1) | maxeig_50 | 9.3 | 1.28 | solved, gap 0 |
| cuHALLaR (tau 1) | maxeig_2blk | 9.0 | n/a | crashed (multi-block) |
| cuHALLaR (tau 1) | maxeig_2blk merged to 10x10 | 8.3 | 0.21 | solved, gap 6e-17 |

The solver-reported time excludes process start (about 7 s for cuLoRADS and 8 s for cuHALLaR). The GPU stayed under 260 MiB
and mostly idle on these toy sizes, so these timings say nothing about the L4's throughput.
