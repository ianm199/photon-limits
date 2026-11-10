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

`ldos_field.py` pins its BLAS threads to 1 itself, so `env/sparse.sh` and pod runs build the same bytes and
are not slowed by oversubscribed BLAS threads. The committed 1λ and 2λ field instances were built with 4
threads and differ from a rebuild by about 3e-16 relative.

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
`physical_bound = sense.scale * c^T y + sense.offset`; scale and offset vary by
builder, so read them from the instance JSON. The matrix, mode-converter and
`build_g5b.py` instances use scale 1 and offset 0. Instances from `build_g4.py`,
`ldos_field.py` and `ldos_dense_spec.py` use offset 1 and their LDOS
normalization as scale.

Complex Hermitian data is embedded as `[[Re, -Im], [Im, Re]]`. Each
eigenvalue of the complex matrix appears twice in the real one.

## Public API: LDOS instances in three forms

Every LDOS solver reads its instance from here. The dense and field forms are
congruent views of the same SDP, so a dual y certifies in either.

**Size and source row.** `ldos_g.py` and `ldos_field.py` take `--L-cells N`, or
`--L` in wavelengths with `--source-row offset|axis`. The source sits on design
row L_cells // 2, so the parity of the cell count picks the instance family:

- `offset` (even count, the default with `--L`): the source sits half a cell off
  the design's mirror axis. This is the G4/G5b ladder and dolphindes' setup, and
  every certified value before 2026-11-03 uses it.
- `axis` (odd count; `--L 1 --source-row axis` gives 41 cells): the source is on
  the axis, the instance is mirror-symmetric, and the mirror solvers can use it.

The two families are different instances (1λ: 3.8100940 offset, 4.2121300 at 41
cells), so compare numbers only within one. Both builders record `source_row`
and `mirror_symmetric` in their JSON, and `completion/cipm.py` turns mirror mode
on exactly for `axis` instances (`--mirror` / `--no-mirror` override; `--mirror`
on an `offset` instance stops).

**Grid refinement.** `ldos_field.py --refine K` (odd K) builds the same physical
instance on a grid K times finer: K = 3 gives λ/120. The design side, the distance
from the source to the design's edge (7.5 cells at λ/40, 0.1875λ), the source's
height, the margin and the PML thickness keep their values in wavelengths. The
design pixels refine with the grid. The instance JSON records the full geometry,
and `ldos_field_spec.py` reads it. Instances are named `field-L<base cells>x<K>-…`.

| Form | Command | Read by |
|---|---|---|
| Dense G | `pod/py.sh builder/ldos_g.py --L-cells 40 --imchi 1e-2 --out instances/dense --name ldos-L1 --kappa-for 1e-2` | |
| Dense spec | `pod/py.sh builder/ldos_dense_spec.py --src instances/dense/ldos-L1.spec.json --imchi 1e-2 --kappa K --out ipm/specs/ldos-L1-imchi2.json` | ipm/, `certify dense-ldos` |
| Mirror average (`--source-row axis`) | `pod/py.sh builder/ldos_mirror.py --spec S.dense.json --g S.G.c128 --out DIR --name symavg-L41-imchi2` | `ipm/ldos_ipm_gpu.py --mirror` |
| Field form | `env/sparse.sh builder/ldos_field.py --L-cells 40 --imchi 1e-2 --out instances/field --name field-L1-imchi2 --dense-spec ipm/specs/ldos-L1-imchi2.json` | completion/ |
| Field spec | `env/sparse.sh builder/ldos_field_spec.py --inst instances/field/field-L1-imchi2.json --out instances/field/field-L1-imchi2.sparse-spec.json` | `certify sparse-ldos` |
| SDPA files (G4, G5b) | `builder/env.sh python3 builder/build_g4.py`, `build_g5b.py` | CSDP, verify2, `certify --sdpa` |

Cross-checks that tie the forms together:

- `ldos_field.py --dense-spec` checks A G = I, A E_i + a = 0, r_D G = g and
  r_D E_i + r_s = 0 against the dense files (2e-14 at 0.5λ to 2λ).
- `ldos_mirror.py` reproduces research/memory/inst/symavg-L21-imchi2.G.c128
  byte for byte (sha256 028ad0ac…).
- Fast GCD runs Princeton's dolphindes on its own FDFD model, and
  gcd/make_spec_and_y.py builds the sparse-ldos spec its multipliers certify
  against with its own copy of the grid and PML. `builder/check_agree.py`
  compares that spec with the builder's: grid, PML and layout are identical,
  and E_i, ρ_vac and the objective scale agree to 6e-15 at 0.5λ and 1λ.
  check.sh runs it.
