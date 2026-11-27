# Scaling guide: computing a larger bound

This guide is for someone who wants a bound at a size, loss level or geometry that is not
in the results table. It gives the commands, what each size costs, which resource runs out
first, and the open problems.

The numbers come from the paper,
[Toward scalable computed bounds for 2D photonic design](https://doi.org/10.5281/zenodo.24599824),
Sections 5 and 7. The paper has the measurements behind them.

**What was tested and when.** `./quickstart.sh` was run from a fresh clone on a desktop
CPU on 2026-11-27, at 0.5 λ and 1 λ. The GPU commands below are the ones the published
runs used. They are recorded in each run's folder under `runs/`. They have not been
re-run from a fresh clone by someone outside the project.

## 1. The loop

Every bound goes through the same four steps. `quickstart.sh` runs them at a small size.

    # 1. Build the problem: side in wavelengths, loss, mirror-symmetric ("axis") family.
    env/sparse.sh builder/ldos_field.py --L 2 --source-row axis --imchi 1e-2 \
        --out instances/field --name my-L2
    env/sparse.sh builder/ldos_field_spec.py --inst instances/field/my-L2.json \
        --out instances/field/my-L2.sparse-spec.json

    # 2. Solve. This writes RUN/y.npy, the multipliers.
    completion/run.sh completion/cipm.py --inst instances/field/my-L2.json --out RUN \
        --eps 1e-10 --x0 1000 --s0 1000 [--device gpu]

    # 3. Prove the bound. The certifier needs only the problem file and the multipliers.
    certifier/bin/certify sparse-ldos --spec instances/field/my-L2.sparse-spec.json \
        --y RUN/y.npy --out RUN/cert.json

    # 4. Optional second proof, by a checker written separately from the certifier.
    verify2/env.sh python3 verify2/sparse_ldos.py --spec instances/field/my-L2.sparse-spec.json \
        --y RUN/y.npy --residual dd --threads 1

The certifier exits 0 and writes `"status": "certified"` with the proven bound, or exits 2
with the reason it refused. A refusal is a real outcome. Twice in this project the
certifier refused every answer a solver had stopped on.

### The choices in step 1

- **Size.** `--L` is the side in wavelengths at 40 cells per wavelength. `--L-cells N`
  sets the cell count directly.
- **Loss.** `--imchi` is Im χ of the material. The benchmark's own value is `1e-4`. The
  largest per-pixel bounds here are at `1e-2`. Lower loss is harder: the proof sits closer
  to the limit of double precision.
- **Family.** `--source-row axis` puts the source on the mirror axis and gives an odd cell
  count. The solver then uses the mirror symmetry, which halves the rows of its dense
  matrix. `--source-row offset` is the benchmark's own geometry, with the source half a
  cell off the axis. Values from the two families do not rank against each other.
- **Grid.** `--refine K` (odd K) builds the same physical problem on a grid K times finer.

`audit/spec_check.py --spec S.json` rebuilds the physics of a problem file with its own
forward solve and compares. Run it on any new kind of instance.

## 2. Which method

| | Per-pixel (`completion/`) | Few-constraint (`gcd/`) |
|---|---|---|
| Constraints | one pair per pixel | a few hundred, chosen as it runs |
| Tightness | the tightest bound of this kind | looser by −0.03% to +1.4% in four comparisons |
| Largest proven here | 78,961 pixels (7 λ) | 160,000 pixels (10 λ) |
| What limits it | one dense matrix, two rows per pixel | GPU memory per constraint |
| Growth | solve time grew as pixels^1.5 from 2 to 10 λ; a cubic term takes over near 20 λ | no cubic term |

Use the per-pixel method when the value matters, and the few-constraint method when the
size matters. On one instance, a per-pixel bound can also check how much a few-constraint
bound gave up. [gcd-calibration.md](gcd-calibration.md) has those comparisons.

The few-constraint route:

    DOLPHINDES_SRC=DIR gcd/py.sh gcd/fast.py L IMCHI RUN --ls fast --inner newton [--gpu]
    MARGIN=1e-4 gcd/cert_local.sh RUN IMCHI final

`DOLPHINDES_SRC` is a checkout of dolphindes at commit 759ef85. `cert_local.sh` converts
the solver's output into multipliers in the common format and certifies them.

## 3. Running on a rented GPU

`pod/` rents one machine, runs under a spend cap, and deletes the machine at a time
limit. It needs a Runpod API key in `~/.config/runpod/api_key`. `CAP_USD` (default 200)
is the cap over everything recorded in `ledger.jsonl`.

    BOUNDS_POD_SLOT=completion-gpu pod/runpod_pod.sh up "NVIDIA H100 80GB HBM3" 240
    completion/gpu_pod.sh setup "my-L7"            # pushes code and the instance, builds a venv
    completion/gpu_pod.sh worker                   # starts a warm worker
    completion/gpu_pod.sh job TAG PREDICTED_S LIMIT_S my-L7 [solver flags]
    pod/watch.sh                                   # one status line per minute
    BOUNDS_POD_SLOT=completion-gpu pod/runpod_pod.sh pull    # copies the run into runs/
    BOUNDS_POD_SLOT=completion-gpu pod/runpod_pod.sh down    # deletes the machine, logs the spend

Certification then runs on the desktop, as in step 3 of the loop.
[pod/README.md](../pod/README.md) documents every option, including AWS, which needs
`BOUNDS_AWS_PROFILE` set to your own profile.

### The recorded 7 λ run

The 78,961-pixel bound, 43.624, came from this instance and these solver flags, on one
H100 with 80 GB. The solve took 58 iterations and 67 minutes.

    env/sparse.sh builder/ldos_field.py --L 7 --source-row axis --imchi 1e-2 \
        --out instances/field --name field-sym-L281-imchi2
    completion/gpu_pod.sh job l7 7200 14400 field-sym-L281-imchi2 \
        --eps 2e-8 --x0 1000 --s0 1000 --relax leaf --block 1536 \
        --mirror --batch-solves --inplace-schur

Runs started through the job scripts record their flags in `runs/<run>/config.json`. The proof is the
bundle `ldos-L7-axis-imchi2-completion-eps2e-8`.

The few-constraint solver has its own setup script, `gcd/gpu_setup.sh`, and a job runner,
`gcd/fast_job.sh`, which certifies on the machine after the solve.

## 4. What each size costs

Measured GPU rental for one solve, on one GPU. Per-pixel rows are on axis instances at
Im χ = 10⁻².

| Side | Pixels, axis | Per-pixel | Few-constraint, 10⁻² | Few-constraint, 10⁻⁴ |
|---|---:|---|---|---|
| 2 λ | 6,561 | 2 min, $0.13 | | |
| 3 λ | 14,641 | 5 min, $0.32 | 4 min, $0.24 | 10 min, $0.67 |
| 4 λ | 25,921 | 12 min, $0.77 | 4 min, $0.60 | 25 min, $1.68 |
| 5 λ | 40,401 | 23 min, $1.54 | | 35 min, $2.34 |
| 6 λ | 58,081 | 39 min, $2.58 | | 41 min, $2.71 |
| 7 λ | 78,961 | 67 min, $4.47 | 38 min, $2.50 | 61 min, $4.05 |
| 10 λ | 160,801 | 4.4 h, $24, certified only as a blend | 35 min, $5.16 | 2.4 h, $9.43 |

Most few-constraint runs are on offset instances, which have slightly fewer pixels
(160,000 at 10 λ). The low-loss few-constraint runs from 3 to 7 λ stopped at a time limit. The $9.43 at 10 λ
covers two solves. The proof runs on a CPU. It took 27 seconds at 7 λ and 1 to 11 minutes
at 10 λ.
`bench/` times each phase of a solve, and [cost-to-frontier.md](cost-to-frontier.md) has
the cost model.

### Which resource runs out

- **7 λ per-pixel** uses 72.3 GB of an 80 GB GPU.
- **10 λ per-pixel** needs a 141 GB GPU and 162 GB of host memory.
- **10 λ few-constraint** at the higher loss used 410 constraints and 80.8 GB.
- The per-pixel solver holds one dense matrix in host memory. Its lower triangle is 105 GB
  at 10 λ, 398 GB at 14 λ and 1.65 TB at 20 λ. Factoring it grows as the cube of the pixel
  count. At 10 λ that is about 15% of an iteration. At 20 λ a two-term model puts it near
  half.
- Without mirror symmetry the dense matrix has twice the rows. That needs about four times
  the memory and eight times the factorization work. The benchmark's own geometry
  therefore reaches these limits at smaller sizes.

## 5. The next sizes on this code

Two larger bounds are priced on the code as it stands. Neither has been run.

- **20 λ, 640,000 pixels, few-constraint: $35 to $53.** A 141 GB GPU holds about 185
  constraints at that size, 100 on an 80 GB card and 235 on a 180 GB card. The 10 λ run
  used 410. How tight a 20 λ bound is with so few constraints is unmeasured. The proof is
  projected at 1.5 to 10 hours on a CPU machine, $3 to $17.
- **14 λ, 314,721 pixels, per-pixel: $110 to $175.** It needs a 180 GB GPU on a host with
  about 515 GB of memory, for 14 to 22 hours. We tried to rent such a host and none was
  offered. The 10 λ experience applies: a solve that finishes need not certify.

Past 14 λ the per-pixel solver needs code that spreads its GPU state over several GPUs.
If that code matched single-GPU speed, the same model gives $340 to $910 at 20 λ. Further
extrapolation is an order of magnitude at best.

## 6. Open problems, and where each one starts

Each item is a contribution someone could make with this repository.

1. **Run the 20 λ few-constraint bound.** It would be the largest computed bound of this
   kind, at four times the pixels of the 10 λ one. The question it answers is how much
   tightness a small constraint count costs at that size. Start: `gcd/fast.py`,
   `gcd/fast_gpu.py`, [gcd-calibration.md](gcd-calibration.md).
2. **Run the 14 λ per-pixel bound.** It needs a large-memory host and the out-of-core
   factorization. Start: `completion/cipm.py`, [ooc-schur.md](ooc-schur.md).
3. **Make the 10 λ per-pixel multipliers certify by themselves.** The solve finished and
   its multipliers certified only as a 96/4 blend with the few-constraint ones. Start:
   [2d-10lambda-2026-11-07.md](2d-10lambda-2026-11-07.md).
4. **Spread the per-pixel solver over several GPUs.** At 20 λ its GPU state is 220 to
   300 GB. Start: `completion/devops.py`, the layer that runs the same code on numpy and
   CuPy.
5. **Treat the dense matrix differently.** Its cubic term is what ends the per-pixel
   method's growth. This is a research question.
6. **Add a second checker where there is only one.** Past 7 λ only the 10 λ value 56.404 has
   two checkers, and at Im χ = 10⁻⁴ none past 2 λ does. Start: `verify2/sparse_ldos.py`.
7. **Explain the 2 λ gap at low loss.** The best binary design reaches 56% of the bound
   there, and 84% to 88% at 1 λ and 3 λ. Start: `research/lowdesign/README.md`.
8. **Bound another device.** This is one source problem at one frequency. Lenses, films,
   mode converters and multi-wavelength devices are untouched. A new device needs a
   builder that writes the same problem-file format. The solvers and the certifier then
   apply. Start: `builder/README.md`, `certifier/README.md`.
9. **Compare against an established chordal solver on the same instances.** The growth
   rates here are fitted to a handful of runs on one problem.
10. **Re-run a bundle.** Nobody outside this project has. A pass or a failure is equally
    useful to report.

Three dimensions are out of reach of these solvers. A 10 λ cube at this grid has 64
million voxels.
