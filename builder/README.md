# builder

Builds SDPA instances for the bounds project and runs the CPU reference
solves. The GPU solvers and the certifier read the same `.dat-s` bytes.

## Toolchain

Everything runs through `builder/env.sh`, which pins nixpkgs
`fe13242281a67641c0102cdb1087f0ebe586c7df` and provides:

| Tool | Version |
|---|---|
| Python | 3.14.7 |
| numpy | 2.5.2 |
| scipy | 1.18.1 |
| scs (Python) | 3.3.1 |
| clarabel (Python) | 0.11.1 |
| cvxpy | 1.9.3 (installed, not used by the pipeline) |
| CSDP | 6.1.1 |

`env.sh` sets `OPENBLAS_NUM_THREADS=1` so float reductions in the builder run
in a fixed order. The byte-identical rebuild check depends on it.

The cross-check of the original Julia code used `julia-bin` from the same
nixpkgs rev (Julia 1.12), with PhysicalBounds.jl at d211344, WaveOperators.jl
at 2a5c2f4, JuMP 1.32.1, SCS.jl 2.7.1 (SCS 3.3.1) and COSMO 0.8.11. That
environment lived in a scratch depot and is not part of this repo.

## Commands

```sh
builder/env.sh python3 builder/build.py                 # G0 and G1 instances -> instances/
builder/env.sh python3 builder/build_g4.py              # G4 LDOS instances
builder/env.sh builder/check_determinism.sh             # two fresh builds, compare sha256
builder/env.sh python3 builder/solve_cpu.py instances/g0-maxeig-real.dat-s --solver scs
builder/env.sh python3 builder/g0_report.py             # G0 pass table from ledger.jsonl
builder/env.sh python3 builder/trace_bound.py --b-factor 1 --b-scale 256 --workdir /tmp/tb
```

The G1 build takes about 10 s and writes a 45 MB file. G1 CPU solves take
minutes to tens of minutes; run them in the background.

## Files

| File | Role |
|---|---|
| `sdpa_write.py` | Deterministic SDPA writer: sorted upper-triangle entries, `%.17g` numbers |
| `sdpa_read.py` | Independent SDPA reader, written from the format spec, plus `eval_F` |
| `solve_cpu.py` | Reads a `.dat-s` back and solves with SCS, Clarabel or CSDP; writes `runs/` and `ledger.jsonl` |
| `build.py` | G0 known-answer instances and the G1 mode converter |
| `modeconv.py` | Python port of WaveOperators.jl and `PhysicalBounds.construct_matrices` |
| `trace_bound.py` | Derives the trace bound R behind the G1 identity direction |
| `g1_trace_bounds.json` | Inputs for the G1 instances: variant, R, expected value |
| `g0_report.py` | G0 pass check |
| `ldos.py` | 2D TM FDFD (SC-PML) Green's function and the LDOS pixel-constraint QCQP/SDP (G4) |
| `build_g4.py` | G4 LDOS instances: loss sweep plus the anchor bracket |
| `ldos_design.py` | Heuristic binary LDOS designs for the G4 sandwich check |
| `record_run.py` | Records and certifies a CSDP run made on a pod, appends the ledger line |
| `check_determinism.sh` | Rebuild check |

## Solver choice

- G0: SCS and Clarabel through the Python reader, plus CSDP reading the file
  directly. All three must agree with the known answer to 1e-6 relative.
- G1: SCS through the Python reader and CSDP reading the file directly.
  Clarabel cannot run G1: its PSD cone forms a dense KKT block of size
  n(n+1)/2 squared, which is about 1e11 entries for n = 801.

CSDP is the strongest CPU reference here. It parses the `.dat-s` file with its
own reader, so it also cross-checks `sdpa_read.py`.

## SDPA conventions

The file is the SDPA y-problem: minimize c^T y subject to
F(y) = sum_i y_i F_i - F_0 PSD. CSDP calls this its dual problem, with
SDPA's F_0 as its C and c as its a. A negative block size marks an LP block.
`physical_bound = sense.scale * c^T y + sense.offset`; every instance so far
has scale 1 and offset 0.

Complex Hermitian data is embedded as `[[Re, -Im], [Im, Re]]`. Each
eigenvalue of the complex matrix appears twice in the real one.
