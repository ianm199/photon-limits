# photon-limits: proven performance bounds for photonic design, at scale

A performance bound says how well *any* structure in a design region can perform. It tells
a designer whether a stalled design sits near the limit of the physics or far below it.
These bounds are costly to compute, and published cases have stayed small.

This repository computes them at larger scale and proves each one. A builder writes the
problem. A solver on one GPU finds a set of multipliers. A separate program, the
certifier, proves the bound those multipliers imply. A number counts only when the
certifier accepts it.

- **Paper:** [Toward scalable computed bounds for 2D photonic design](https://doi.org/10.5281/zenodo.24599824) (Zenodo preprint).
- **Benchmark:** the line source beside a square of binary pixels from
  [Chao et al., arXiv 2504.10469](https://arxiv.org/abs/2504.10469), at 40 grid points
  per wavelength.
- **License:** MIT.

## Try it in one command

    ./quickstart.sh

This runs on a CPU from a fresh clone. It needs [nix](https://nixos.org/download) and
`jq`. The first run took about 7 minutes on a desktop. Most of that was fetching the
pinned dependencies and building the certifier. It does four things:

1. Re-checks a stored bound with both checkers (`bundles/ldos-L0p5-imchi2-tight/verify.sh`).
2. Builds a new problem file: a 0.5 λ square, 441 pixels, Im χ = 10⁻².
3. Solves it with the sparse interior-point solver.
4. Proves the bound with the certifier and prints it: **1.6830279**, the first row of
   the table below.

Another size or loss level works the same way. This one took about 3 minutes:

    ./quickstart.sh 1 1e-2      # 1 λ, 1,681 pixels: 4.2121300

## What is proven so far

Per-pixel bounds have a constraint for every pixel. These are on the mirror-symmetric
instances at Im χ = 10⁻². The cost is the GPU rental for one solve.

| Side | Pixels | Certified bound | Checkers | Solve | Cost |
|---|---:|---:|:---:|---|---:|
| 0.5 λ | 441 | 1.6831 | 2 | desktop CPU | |
| 1 λ | 1,681 | 4.2122 | 2 | desktop CPU | |
| 2 λ | 6,561 | 12.899 | 2 | 2 min, one H100 | $0.13 |
| 3 λ | 14,641 | 20.761 | 2 | 5 min, one H100 | $0.32 |
| 4 λ | 25,921 | 27.748 | 2 | 12 min, one H100 | $0.77 |
| 5 λ | 40,401 | 33.265 | 2 | 23 min, one H100 | $1.54 |
| 6 λ | 58,081 | 38.429 | 2 | 39 min, one H100 | $2.58 |
| 7 λ | 78,961 | 43.624 | 2 | 67 min, one H100 | $4.47 |

Past 7 λ:

- **10 λ, 160,000 pixels, few-constraint method:** 56.404 at Im χ = 10⁻² for $5.16, and
  3,376.7 at the benchmark's own loss of 10⁻⁴ for $9.43.
- **10 λ, 160,801 pixels, per-pixel:** the solve ran for $24. Its multipliers certified
  only as a blend with the few-constraint multipliers, at 55.550.
- **Benchmark loss, Im χ = 10⁻⁴:** per-pixel bounds are certified to 3 λ (14,400 pixels).

Every number, with its evidence and the command that reproduces it, is in
[docs/results-register.md](docs/results-register.md). Every stored proof is listed in
[docs/bundle-table.md](docs/bundle-table.md).

## Go bigger

[docs/scaling-guide.md](docs/scaling-guide.md) is the practical guide. It covers:

- the commands that build a larger instance, solve it on a rented GPU and certify it;
- what each size costs, and which resource runs out first;
- two larger bounds that are priced on this code and have not been run;
- the open problems, each with the place in the code where the work would start.

The short version of the ladder:

| Step | Method | Status | GPU rental |
|---|---|---|---:|
| 2 to 7 λ | per-pixel | ran and proven | $0.13 to $4.47 |
| 10 λ | few-constraint | ran and proven | $5 to $10 |
| 10 λ | per-pixel | ran, certified only as a blend | $24 |
| 14 λ, 314,721 pixels | per-pixel | priced, not run | $110 to $175 |
| 20 λ, 640,000 pixels | few-constraint | priced, not run | $35 to $53 |
| 20 λ and beyond | per-pixel | needs new multi-GPU code | |

## Check a bound yourself

A proof bundle holds a problem file, the multipliers, and the expected result. One
command re-runs the proof and compares:

    bundles/ldos-L0p5-imchi2-tight/verify.sh

Of the 44 bundles, 11 re-check from a clone alone. The others need input files larger
than 1 MB, which are kept outside git. They are archived on Zenodo as one 3.6 GB file,
[doi:10.5281/zenodo.24608662](https://doi.org/10.5281/zenodo.24608662). Unpack it and
point `BUNDLE_BLOBS` at its `blobs` folder:

    tar --zstd -xf photon-limits-bundle-inputs.tar.zst
    BUNDLE_BLOBS=$PWD/photon-limits-bundle-inputs/blobs \
        bundles/ldos-L7-axis-imchi2-completion-eps2e-8/verify.sh

That bundle holds the 78,961-pixel bound. The archive's `BUNDLES.tsv` and
[bundles/README.md](bundles/README.md) list what each bundle needs.

## Use the certifier with your own solver

The pieces exchange files only. A solver uses no code from the certifier, and the
certifier uses none from the builder or the solvers. Any solver that writes its
multipliers in the same format can have its bound proven the same way:

    certifier/bin/certify sparse-ldos --spec PROBLEM.sparse-spec.json --y Y.npy --out cert.json

The certifier exits 0 with `"status": "certified"` and the proven bound, or exits 2 with
the reason it refused. [certifier/README.md](certifier/README.md) specifies the file
formats and states exactly what the proof covers.

## What is in the repository

| Directory | What it does |
|---|---|
| `builder/` | Writes the problem files, in the dense and the sparse form |
| `completion/` | Sparse interior-point solver for per-pixel bounds (GPU or CPU) |
| `ipm/` | Dense interior-point solver, used as the reference at small sizes |
| `gcd/` | Few-constraint solver, started from the public code of Chao et al. |
| `certifier/` | Proves a bound from a problem file and a vector of multipliers (Rust) |
| `verify2/` | Second checker, written separately from the certifier (Python) |
| `bundles/` | The stored proofs and the script that re-checks one |
| `audit/` | Independent checks, including `spec_check.py`, which rebuilds the physics of a problem file with its own code |
| `research/lowdesign/` | Search for binary designs, started from the bound's own solution |
| `pod/` | Rents one cloud machine for a run, under a spend cap, and deletes it at a time limit |
| `bench/` | Times each phase of a solve at fixed sizes |
| `paper/` | The paper's source, figures, data files, review rounds and number audits |
| `docs/` | Method notes and results. Start with `docs/README.md` |

The repository is also the full working record of the project. `runs/` holds the logs of
past runs, `HANDOFF.md` is the running project log, and `archive/`, `research/`, `rmath/`,
`dash/` and `site/` hold superseded routes, side studies and drafts. None of that is
needed to use the tools.

## Requirements

- **Desktop:** nix and `jq`. The wrapper scripts pin every dependency: `env/sparse.sh`
  (numpy, scipy, scikit-sparse with CHOLMOD), `pod/py.sh`, `builder/env.sh`,
  `verify2/env.sh`, and `certifier/bin/certify` (Rust, through the certifier's flake).
- **Without nix:** build the certifier with `cargo build --release` in `certifier/` and
  call `certifier/target/release/certify`. The Python tools need numpy, scipy and
  scikit-sparse 0.5.0. This path is how the cloud machines are set up, and it is not
  tested on a desktop.
- **GPU runs:** CuPy. The few-constraint solver on a GPU also needs nvmath-python with
  cuDSS, and dolphindes at commit 759ef85 (`DOLPHINDES_SRC`).
- **Regression check:** `./check.sh` solves and certifies small cases with all three
  solvers. It needs instance binaries that are not in git. `builder/README.md` gives the
  commands that rebuild them.

## What the proof does and does not cover

Each bound is proven for its problem file: a discrete model on a 2D grid. The step from
the physics to that discrete model is ordinary numerical modelling and is not proven.
Section 3.2 of the paper and `certifier/README.md` state the guarantee in full. The
paper's Section 7 lists what remains open. Nobody outside this project has re-run a
bundle yet. A report of a failed or passed re-check is welcome as a GitHub issue.

## Cite

    Ian McLaughlin, "Toward scalable computed bounds for 2D photonic design,"
    Zenodo (2026). https://doi.org/10.5281/zenodo.24599824

## Licenses

The project is MIT-licensed (LICENSE). Borrowed code keeps its own notice:

- gcd/DOLPHINDES_LICENSE: dolphindes (MIT), adapted in gcd/ and audit/.
- builder/MODECONV_LICENSE: cvxgrp WaveOperators.jl and PhysicalBounds.jl (MIT),
  ported in builder/modeconv.py.

Runtime dependencies keep their own licenses. SuiteSparse's CHOLMOD is LGPL, and
cuDSS is NVIDIA's.
