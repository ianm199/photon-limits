# schur-lab: saved Newton systems of the completion IPM

The completion IPM (completion/) builds a dense Schur matrix M, (2N+1)^2 for N pixels, at every
Newton step. This directory holds M, the right sides, the solves and the factors that apply M v
without M, saved at several iterations of real runs at 0.5λ, 1λ, 1.5λ and 2λ (Im χ 1e-2). It is
the input for two questions: can Newton steps run matrix-free (CG on M v), and does M compress
(HODLR, HSS, H-matrix)? Nothing in completion/, ipm/, gcd/ or certifier/ was edited.

## Read this first

- One M v costs 0.14 to 0.25 of building M (one thread, CPU seconds; about 0.3 on 4 threads, wall), not
  a small fraction. The operator is M v = A(X̂ A*(v) W), and X̂ and W = S⁻¹ are dense n × n matrices
  that exist only as sparse factors. Each M v therefore solves with both factors against all n columns
  (2n solves). The build solves 4N columns once. A dense Cholesky of M costs 4–20% of a build. Matrix-free
  CG pays only if it converges in about 2 (0.5λ) to 4 (1λ, 1.5λ) iterations per solve. A cheaper M v needs
  structure in X̂ and W (compress the eight N × N pieces, below) or a different operator.
- M is badly conditioned late in the run: cond(M) is 1e2 at iteration 1, 1e4 to 1e8 in the middle,
  1e11 to 1e15 near the end (table below). Plain CG needs hundreds to thousands of iterations. Jacobi
  scaling helps by 2 to 6 times, not by orders of magnitude.
- The saved final iteration is the last one that built an M. The solver stops at the top of the next
  iteration (it 61 of 63 at 1λ), so the converged iterate itself never has a Schur matrix.

## Layout

    research/schur-lab/
      cipm_trace.py     copy of completion/cipm.py with a capture hook (the only edits: hook calls, --save-* flags)
      capture.py        the hook; what it writes
      load.py           loader (below)
      run_chunks.sh     run an instance to completion in resumed chunks of ~LIMIT_S seconds
      run_control.sh    the same with the unmodified completion/cipm.py (value control)
      certify.sh        certifier/bin/certify sparse-ldos on a run's y.npy
      finish.sh         after a run: certify, bench_cost, spectra (used for 2λ)
      summarize.py      reprints the tables of this file from data/
      bench_cost.py     cost of build M, Cholesky of M, M v, M V (writes data/cost_*.json)
      spectra.py        cond(M), Jacobi scaling, CG and Jacobi-PCG iteration counts (data/spectra_*.json)
      data/<TAG>/       TAG in L0p5 L1 L1p5 L2 (0.5, 1, 1.5, 2 λ)
        geometry.npz    xy (N,2) pixel grid coordinates; con_pixel, con_part; perm; N, n, L_cells
        run.json        instance path and sha256, relax, block, supernodes, constraint order
        saver.json      which iterations were saved and why
        trace.jsonl, result.json, y.npy, cert-sparse.json     the run, its dual, its certificate
        it<NNNN>/       one saved Newton system (gitignored, large)
          M.npy         float64 (2N+1, 2N+1), full symmetric matrix as the solver built it, before its Cholesky
          vecs.npz      y (current dual iterate), rhs_pred and dy_pred (predictor), rhs and dy (corrector),
                        dy_final (dy after iterative refinement), AW
          state.npz     x, S (data on the chordal pattern E'); LD_flat/LD_shapes/D (inverse factor of X̂);
                        LS_flat/LS_shapes (Cholesky factor of S), the supernodal blocks of completion/chordal.py
          dense.npz     Xhat, W: dense n × n X̂ and S⁻¹ (0.5λ and 1λ only; load.System.dense() makes them elsewhere)
          meta.json     roles, mu, gap, pinf, dinf, pobj, dobj, sigma, step lengths, Schur regularization,
                        phase seconds of that iteration
      data/cost_*.json, data/spectra_*.json, data/*-control/   measurements and value controls (small, tracked)

Constraint order of M, rhs, dy and y: rows 0..N-1 are the real part of pixel k, rows N..2N-1 the
imaginary part of pixel k, row 2N is the normalization multiplier t. `geometry.npz` has con_pixel
(pixel of each row, -1 for t) and con_part (0 Re, 1 Im, 2 t). Pixel k = i·L_cells + j has grid
coordinates xy[k] = (i, j), a square design region of side √N pixels (40 pixels per λ). dy and y are in the
solver's internal coordinates (a, b, t), not the SDPA y (completion/field.py sdpa_y converts).

## Loader

Run it under the sparse environment, which has numpy, scipy and scikit-sparse:

    OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 completion/run.sh research/schur-lab/load.py 1   # lists saves, self-check

    import sys; sys.path.insert(0, "research/schur-lab"); import load
    load.iterations(1)                       # {iteration: [roles]}
    M, rhs, dy, apply_M = load.load_system(1, "final")      # size 0.5, 1, 1.5, 2; it = number or role
    s = load.System(1, "mid")                # more: s.vecs, s.state, s.meta, s.dense(), s.pieces(), s.apply_M_multi(V)
    Xp, Wp = s.pieces()                      # eight N × N complex matrices (vu, vv, uu, uv of X̂ and of W)
    M2N = load.pieces_to_M(Xp, Wp)           # M[:2N,:2N] from the pieces (agrees to 1e-11)

Roles: `early` (it 1), `mid` (it 20; 25 at 2λ), `transition` (first gap < 0.5, where the dual
becomes feasible), `late` (first gap < 1e-2 or 1e-6), `final`. M is a read-only memory map unless
`mmap=False`. `apply_M(v)` takes a real vector of length 2N+1 and needs M only for checks. It imports
completion/ read-only, rebuilds the instance and the chordal ordering, and checks the ordering against
`geometry.npz`. `apply_M_multi(V)` shares the W solves across the columns of V, so per-vector cost
falls from 2n solves toward n.

`pieces()`: with V = U/χ − [I 0], the pieces are H_vu = V H Uᴴ, H_vv = V H Vᴴ, H_uu = U H Uᴴ,
H_uv = U H Vᴴ for H = X̂ and H = W. M is their Hadamard combinations (load.pieces_to_M), so the rank
of M's off-diagonal blocks is bounded by products of the ranks of these pieces. They are the
natural objects to test for hierarchical structure.

## What was run

    research/schur-lab/run_chunks.sh L1 field-L1-imchi2 100 --save-dense
    research/schur-lab/run_chunks.sh L2 field-L2-imchi2 75 --save-its 1,25 --save-gaps 1e-2

Flags of the solver: `--eps 1e-10 --x0 1000 --s0 1000`, defaults otherwise (`--relax cholmod`, `--block 512`,
refinement on, CPU, no mirror). 4 BLAS threads, niced. Each process runs one chunk of at most about LIMIT_S
seconds (the time limit is checked at the top of an iteration) and writes state.npz; the next process resumes it.
A resumed run reproduces the unbroken one (1λ below).

## Runs and certificates

`certifier/bin/certify sparse-ldos` proves each run's `y.npy`. The control is the unmodified
completion/cipm.py with the same flags, chunking and threads (run_control.sh).

| run | N | iterations | saved iterations | dual (raw) | certified bound | control, certified |
|---|---|---|---|---|---|---|
| L0p5 | 400 | 58 | 1, 20, 41, 47, 53, 56 | 1.646572169559 | 1.646572169559 | 1.646572169559 |
| L1 | 1600 | 63 | 1, 20, 37, 48, 59, 61 | 3.810093995851 | 3.810093995851 | 3.810093995851 |
| L1p5 | 3600 | 70 | 1, 20, 48, 57, 66, 68 | 8.046149758390 | 8.046149758390 | not run |
| L2 | 6400 | in progress | 1, 25, then 2 gap-based and the last | | | existing run: 12.693390764 (58 iterations) |

- 0.5λ and 1λ: the instrumented run and the control have the same `y.npy` sha256, so capture changes
  nothing. At 1λ the earlier unchunked 4-thread run (runs/20261103T0736Z-desktop-completion-L1-imchi2-eps1e-10)
  certified 3.81009399585213, which agrees to 12 digits.
- 1.5λ: no earlier completion run exists. The capture hook is the only change, so the 0.5λ and 1λ
  identity applies. A control run is still open.
- 2λ: the run is slow because the desktop load stays above 60 (about 150 s per iteration at 4 threads,
  25 s unloaded). `data/L2.progress` ends with `finished HH:MM:SS` when it is done. The background job
  `finish.sh L2 2` then certifies it and measures its costs into `data/L2.finish.log`, `data/cost_L2_*.json`
  and `data/spectra_L2.json`. `completion/run.sh research/schur-lab/summarize.py` reprints the tables below
  with the 2λ rows. Until `finished` appears, `data/L2/it*/` holds only the iterations saved so far (the last
  saved `final` role appears with the finish).
- The 1.5λ and 2λ saves hold M at 415 MB and 1.3 GB per iteration. All saves total 79 MB (0.5λ),
  1.1 GB (1λ), 2.7 GB (1.5λ) and about 5 GB (2λ).

## Cost of M v against building M

`bench_cost.py`, one thread, CPU seconds (the desktop load average was 60–80 during these runs, so
wall times are not usable; the 4-thread wall figures measured earlier at load 5 are in the next
paragraph). The build is `DevOps.schur` from the saved factors, the solver's own code. Cholesky is
scipy's dense `cho_factor` of M. `M V` is `apply_M_multi` with 8 vectors.

| size | it | build M | Cholesky of M | M v | M V per vector (k=8) | M v / build | M V per vector / build | CG iterations per solve to break even |
|---|---|---|---|---|---|---|---|---|
| 0.5λ | 20 | 0.0823 | 0.00411 | 0.0207 | 0.0143 | 0.25 | 0.17 | 2.1 |
| 0.5λ | 56 | 0.114 | 0.00433 | 0.0256 | 0.0126 | 0.22 | 0.11 | 2.3 |
| 1λ | 20 | 2.83 | 0.645 | 0.401 | 0.31 | 0.14 | 0.11 | 4.3 |
| 1λ | 61 | 3.13 | 0.618 | 0.488 | 0.267 | 0.16 | 0.09 | 3.8 |
| 1.5λ | 20 | 13.9 | 2.02 | 1.95 | 1.24 | 0.14 | 0.09 | 4.1 |
| 1.5λ | 68 | 13.4 | 2.29 | 1.90 | 1.23 | 0.14 | 0.09 | 4.1 |

- Both costs grow as N² between 1λ and 1.5λ (build 2.83 to 13.9 s, M v 0.40 to 1.95 s), so the ratio
  stays near 0.14. It does not fall with size in this range.
- "Break even" is (build + Cholesky) / (2 × M v): the CG iterations per solve at which two matrix-free
  solves (predictor and corrector) cost as much as build, factor and two back-solves. The solver also
  runs about 10 further passes of the same cost as one M v per iteration, which both routes pay.
- 4 BLAS threads, wall, desktop at load 4–5, 0.5λ and 1λ iteration 20 (JSON not kept): M v / build was
  0.29 and 0.31. The build uses the threads better than M v does, so on a threaded CPU matrix-free
  loses more.
- `apply_M` agrees with `M @ v` to 1e-11 relative, `DevOps.schur` from the saved factors reproduces the
  saved M exactly, and the saved dy solves M dy = rhs to 1e-14 (1e-9 at the last iterations).
- Why M v is not cheap: M v = A(herm(X̂ A*(v) W)). X̂ and W are dense n × n and exist only as sparse
  factors, so the product solves with both against all n columns. The build solves 2N + 2N columns once.
  `apply_M_multi` reuses the W solves across vectors (ratio 0.09 per vector at k=8).

## Conditioning of M

`spectra.py`: dense eigenvalues for 0.5λ, 1λ and 1.5λ, and CG iterations on the corrector right side
to |r|/|rhs| < 1e-8 (cap 4000 at 0.5λ and 1λ, 1500 at 1.5λ; ">" marks a run that hit the cap).

| size | it | role | cond(M) | cond after Jacobi | CG | Jacobi-PCG |
|---|---|---|---|---|---|---|
| 0.5λ | 1 | early | 1.4e2 | 3.6e2 | 17 | 13 |
| 0.5λ | 20 | mid | 1.9e4 | 1.1e4 | 70 | 46 |
| 0.5λ | 41 | gap<0.5 | 4.2e4 | 3.4e3 | 99 | 49 |
| 0.5λ | 47 | gap<1e-2 | 2.9e4 | 7.4e3 | 369 | 86 |
| 0.5λ | 53 | gap<1e-6 | 1.6e9 | 2.5e8 | 1469 | 385 |
| 0.5λ | 56 | final | 1.2e11 | 3.3e10 | 1577 | 533 |
| 1λ | 1 | early | 1.1e2 | 2.6e2 | 26 | 19 |
| 1λ | 20 | mid | 1.9e6 | 4.9e4 | 282 | 82 |
| 1λ | 37 | gap<0.5 | 9.8e7 | 1.5e6 | 1415 | 173 |
| 1λ | 48 | gap<1e-2 | 3.4e7 | 1.8e7 | 2698 | 682 |
| 1λ | 59 | gap<1e-6 | 7.4e11 | 5.5e11 | >4000 | >4000 |
| 1λ | 61 | final | 6.4e13 | 5e13 | >4000 | >4000 |
| 1.5λ | 1 | early | 96 | 1.6e2 | 29 | 24 |
| 1.5λ | 20 | mid | 1.2e6 | 4.6e4 | 323 | 100 |
| 1.5λ | 48 | gap<0.5 | 3.4e9 | 2.3e7 | >1500 | 211 |
| 1.5λ | 57 | gap<1e-2 | 1e8 | 4e7 | >1500 | 414 |
| 1.5λ | 66 | gap<1e-6 | 4.9e13 | 3.1e13 | >1500 | >1500 |
| 1.5λ | 68 | final | 1.7e15 | 8.8e14 | >1500 | >1500 |

Early on (iteration 1) M is well conditioned and CG needs 17–29 iterations. By the middle of the run
the matrix-free route needs hundreds of iterations with a Jacobi preconditioner, and in the last 10
iterations Jacobi-PCG does not converge within 1500–4000. Condition numbers grow with size at fixed
iteration role. A useful preconditioner has to be much stronger than the diagonal.

## What the analysts must know

- Verify any new method against `M.npy` and `dy`, not against the certificate: the certifier proves
  whatever dual comes out, so only speed and memory are at stake. The saved `rhs` and `dy` are the
  corrector pair; `rhs_pred` and `dy_pred` are the predictor pair; `dy_final` includes refinement.
- M is symmetric to 1e-13 relative and positive definite; the solver's Cholesky needed no
  regularization at any saved iteration (`schur_reg` is 0.0).
- X̂ is the maximum-determinant completion of x on the chordal pattern, S⁻¹ = W. Both are dense but
  have sparse inverse factors (`state.npz`). Their pieces (`System.pieces()`) are the objects whose
  off-diagonal blocks decide whether HODLR/HSS pays; the Hadamard products in `pieces_to_M` multiply
  ranks, so test the pieces and M separately. Pixel order (row-major in the design square) is the natural
  geometric order; the solver's own ordering is `geometry.npz` `perm` (metis).
- The same instance shape repeats across sizes: iteration counts are 58, 63 and 70, with the dual
  becoming feasible near iteration 32–48 and the last 10 iterations carrying the ill-conditioning.
- Load: the desktop runs at load 60–80 from other sessions. Time with `time.process_time()` and one
  thread, as `bench_cost.py` does.
- No file under completion/, ipm/, gcd/ or certifier/ changed. `load.py` and `cipm_trace.py` import
  completion/ modules read-only, so they run only with `completion/run.sh` (the sparse environment).
