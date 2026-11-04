# Certified photonic bounds at scale

Tools that turn compute into proven upper bounds on photonic design problems. A
builder writes the problem, one of three solvers finds a dual, and an independent
fp64 certifier proves the bound that dual implies. Nothing is reported until the
certifier accepts it. Status, rules and the run log: HANDOFF.md. The release goal:
docs/g7-open-release.md.

## How the pieces fit

    builder/  ── instance ──┬─> ipm/          tight interior point, GPU or CPU ────────── y ──┐
    (spec, G,               ├─> completion/   completion interior point, field form ───── y ──┼─> certifier/ ─> certified bound
     field form)            └─> gcd/          fast GCD ── multipliers ── make_spec_and_y ─ y ──┘      (verify2/ re-proves SDPA files)

    pod/    runs any solver on a self-deleting cloud machine, with a spend ledger and live traces
    bench/  measures cost and growth rate per phase
    check.sh  the pre-commit regression check (about 1 minute on a desktop CPU)

| Library | Role | Entry point | Docs |
|---|---|---|---|
| builder/ | Every instance: LDOS emitter (dense, mirror-averaged, field form, SDPA), Stanford mode converter | `ldos_g.py`, `ldos_dense_spec.py`, `ldos_field.py`, `ldos_field_spec.py`, `ldos_mirror.py` | builder/README.md |
| ipm/ | Tight dense interior point; the ruler and the low-loss route | `ldos_ipm_gpu.py` | ipm/README.md, docs/l1-ldos-route.md |
| completion/ | Interior point with X stored on a chordal extension; the memory-lean tight route | `cipm.py` | completion/README.md |
| gcd/ | Few-constraint method with a constraint-count dial; the cheap route for large 2D | `fast.py`, `cert_local.sh` | gcd/README.md, docs/gcd-fast.md |
| certifier/ | Independent proof of a bound from any solver's dual: SDPA, `dense-ldos`, `sparse-ldos` | `bin/certify` | certifier/README.md |
| verify2/ | Second, independently written checker for SDPA certificates | `verify2.py` | verify2/README.md |
| pod/ | AWS and Runpod lifecycle, spend cap, ledger, watcher | `bounds_pod.sh`, `runpod_pod.sh`, `watch.sh` | pod/README.md |

Each library talks to the next through files: instance specs and binaries (sha256 in
the JSON), a dual `y.npy` in the SDPA convention, and a certificate JSON that records
the sha256 of every input. A solver needs no code from the certifier, and the
certifier needs none from the builder or the solvers.

## Quick start

    ./check.sh            # solves 0.5λ with all three solvers, certifies each, iterate-matches 1λ

Then follow the canonical commands at the top of HANDOFF.md to build an instance,
solve it and certify it. builder/README.md lists every instance form.

## Certified results so far

LDOS emitter of arXiv 2504.10469, Im χ 1e-2, certified with no correction:

| Size | Tight interior point | Completion interior point | Fast GCD |
|---|---:|---:|---:|
| 0.5λ | 1.6465722 | 1.6465722 | |
| 1λ | 3.8100940 | 3.8100940 | |
| 2λ | 12.693391 | 12.693391 | |
| 3λ | 20.694913 | | 20.689422 |
| 4λ | 27.601784 (one H200) | 27.601784 (one H100) | 27.607937 (cap 1,500) |
| 7λ | | | 43.686921 (ε 1e-5) |
| 10λ | | | 59.632340 |

The 10λ value is the bundled certificate. A later run certified 56.403403, but only through a
1.01% correction to y_ν and with one checker. It has no bundle yet.

Low loss, the mode converter and the full history: HANDOFF.md "Gates" and the docs
it links.

## Requirements

Desktop work runs through nix (the wrappers pin nixpkgs): `pod/py.sh`, `env/sparse.sh`
(numpy, scipy and scikit-sparse with CHOLMOD), `builder/env.sh` (CSDP, SCS, Clarabel)
and `certifier/bin/certify` (Rust via the certifier's flake). GPU runs need CuPy, and
fast GCD on a GPU needs nvmath-python with cuDSS. Fast GCD needs dolphindes at
759ef85 (DOLPHINDES_SRC).

## Licenses

The project's own license is not chosen yet. Borrowed code keeps its notice:

- gcd/DOLPHINDES_LICENSE: dolphindes (MIT), adapted in gcd/ and audit/.
- builder/MODECONV_LICENSE: cvxgrp WaveOperators.jl and PhysicalBounds.jl (MIT),
  ported in builder/modeconv.py.

Runtime dependencies keep their own licenses. SuiteSparse's CHOLMOD is LGPL, and
cuDSS is NVIDIA's.
