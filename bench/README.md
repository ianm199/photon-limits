# bench: cost and growth-rate harness for the bounds pipeline

Every change to a solver, the certifier or the builder is judged by two
numbers: what it costs at the sizes we can run, and how that cost grows
toward the sizes we need. The targets are the G6a LDOS instance at 7λ
(n = 78,401) and the 100 λ² design region (n ≈ 160,000).

bench/ owns no component code. It builds each component from a git ref or
from the working tree into its own cache, runs the component's CLI on a
ladder of instance sizes, and writes one metrics record per run. Then it
fits a power law per phase and extrapolates to the targets.

```
bench/run SUITE [--tier micro|fast|pod] [--ref worktree|HEAD|<sha>] [--repeat K] [--rungs a,b] [--record-baseline]
bench/report [RESULT_DIR ...]          # no argument: report on every recorded baseline
bench/pod.sh setup|run|check|pull       # pod tier, on a BOUNDS_POD_SLOT=bench pod
```

Both wrappers enter `bench/env.sh`, a nix shell pinned to the certifier's
nixpkgs (rustc 1.99.0, Python 3.14 with numpy and scipy, perf). The first
entry fetches about 700 MB.

## 1. Metrics schema

`schema/metrics-v1.schema.json` (`"schema": "bounds-bench/metrics/v1"`).
JSONL, one object per (instance, repeat). A component may write these
records itself; until then bench derives them from the component's traces.

| Field | Meaning |
|---|---|
| `component`, `mode` | `certifier`/`sdpa`, `solver-rs`/`operator-bench` or `solve`; `dense-ldos` and `builder` reserved |
| `source` | `git_sha`, `ref` (`worktree` or a git ref), `dirty`, `tree_sha256` of the component's sources, build flags and rustc |
| `instance` | `id`, `family`, `sha256`, `size` {`n`, `n_real`, `m`, `pixels`, `L`, `rank`} |
| `host`, `threads` | CPU model, logical CPUs, memory, GPU, pod type and slot; threads used and the BLAS/OMP/RAYON env |
| `work` | the unit one record covers (`certificate`, `inner_iteration`, `solve`) and its count; per-unit cost = seconds / count |
| `wall_s`, `cpu_s`, `load1` | process wall, user + system CPU from wait4, the 1-minute load average before and after |
| `phases[]` | `name`, `seconds`, `clock` (`wall` or `task-clock`), `share`, `source` (`self`, `perf`, `derived`), `flops`, `bytes`, `flop_rate`, `byte_rate`, `model` |
| `phase_total_s` | sum of phase seconds; fits and regression checks use this |
| `flops`, `flop_rate`, `bytes_moved` | totals over phases that have them |
| `mem` | `peak_rss_bytes` (wait4), `peak_gpu_bytes`, operator and resident bytes when the component reports them |
| `result` | `status`, `raw_bound`, `certified_bound`, `delta`, `R` = c_ν / λ_min(F_ν), `reference`, `gap_to_reference`, `method`, `certifier_source_sha256` |

The axis `n` is the Hermitian dimension of the largest PSD block: pixels + 1
for LDOS, the complex size for embedded complex blocks. SDPA-path components
see `n_real` = 2n, because the repo embeds complex data as
[[Re, −Im], [Im, Re]]. Only `certified_bound` is a bound.

### Where phases come from

- **solver-rs** reports per-kernel nanoseconds (`timing.jsonl`) and flops and
  calls (`trace.jsonl`); `solver-bench` reports the same per inner iteration.
  bench copies them (`source: self`, `clock: wall`). `setup_and_certify` is
  the process wall minus the sum of `iter_ns`.
- **certifier** reports no timing today. bench runs it under
  `perf record -e task-clock -F 499 --call-graph=fp` and classifies each
  sample by the first matching rule in `adapters.py`
  (`CERTIFIER_PERF_RULES`): residual, factor, symbolic, extract, estimate,
  fill, assemble, parse, exact, hash, other. Phase seconds are samples / 499
  (on-CPU time, which is less noisy than wall on the shared desktop). bench
  builds every Rust component with `-C force-frame-pointers=yes`; this does not
  change floating-point results. faer's GEMM microkernels keep no frame
  pointer, so their samples carry only the leaf; bench counts them as
  `factor`. On the dense path (n_real ≤ 1000) a few of them belong to the
  eigensolve estimate.
- **certifier `dense-ldos`** logs `[t s, rss x GB] message` after each step.
  bench turns each line into a phase that runs from the previous line: read,
  alloc, factor, estimate, residual, and one `proof_*` phase per matrix when
  the proof logs a single line (below the iterative-estimate size). The
  record's `result.method` says which path ran: `dense-ldos-eigh` or
  `dense-ldos-iterative`.
- **FLOP and byte models**, where a component counts nothing: the certifier
  residual over a dense lower factor does Σ_j (j+1)(N−j) ≈ N³/6 products per
  pass, counted as 2 flops and 16 bytes (value + row index) each, one pass for
  F(y) and one for F(y′) when the correction is applied. The model is named in
  the phase's `model` field.

A component that adds its own timing should write `phases` with
`source: self` and the phase names above; bench then stops using perf for it.

## 2. Size ladder

`ladder.json` holds the suites, tiers and targets.

| Suite | Component | Instances | micro | fast (desktop, < 2 min) | pod |
|---|---|---|---|---|---|
| certifier-synth-herm | certifier, SDPA | dense random Hermitian A, max-eigenvalue SDP | n = 500 | n = 250 … 1,189 (8 rungs, ratio 2^¼ to √2) | 1,414 … 16,000 |
| certifier-synth-ldos | certifier, SDPA | A = Sym(D G) from the 2D Helmholtz kernel on a √n × √n grid | n = 500 | 256 … 1,024 | 1,444 … 16,129 |
| certifier-dense-synth | certifier, `dense-ldos` | the certifier's own synthetic dense-LDOS instance (`examples/dense_synth.rs`), known optimum σ; 8 threads on the desktop, 16 on a pod | n_px = 2,000 | 500 … 4,000 | 5,657 … 22,627 |
| certifier-fixtures | certifier, SDPA | G0 ×4, G1 60×96, G4 L = 0.5λ Im χ = 1e-4, with their recorded CSDP duals | – | all | – |
| solver-operator | solver-rs `solver-bench` | maxcut and phase fixtures n = 50 … 400 at rank 20; G1 60×96 (400 px, rank 41); G1 120×192 (1,600 px) | G1 60×96 | all | – |
| solver-g1 | solver-rs `solver-solve`, f64 CPU | G1 60×96, tol 1e-9 | – | 12 outer iterations, certified at the end | to convergence |

Synthetic certifier instances (`lib/synth.py`) are `minimize y s.t. yI − A ⪰ 0`
with y set 1e-9·max|A| below λ_max(A). F(y) is then slightly indefinite, so
every rung runs the path a real dual takes: bound F_ν, bound F(y), apply the
correction, re-check F(y′). The reference is λ_max(A) from numpy. Files are
generated once per (family, n, seed), single-threaded, and cached in
`.cache/instances/`. G5b and the G6a dense-LDOS instances join the ladder
when their duals exist (see "Next adapters").

The fast tier must finish in about 2 minutes on the desktop, so `bench/run`
stops a desktop run after 120 s and refuses `--tier pod` unless
`BENCH_POD_TYPE` is set (bench/pod.sh sets it) or `--allow-long` is passed.

## 3. bench/run

1. Builds the component at `--ref` into `.cache/target/<component>-<tree id>`.
   `worktree` (the default) builds what is on disk now. A git ref builds a
   `git archive` of the component's tree, so commits elsewhere in the repo
   reuse the build.
2. Runs each rung `--repeat` times. Each run gets one record in
   `results/<stamp>-<suite>-<tier>/metrics.jsonl`, with the component's stdout,
   stderr and outputs beside it.
3. `--record-baseline` replaces this suite's records for the same tier and
   CPU model in `baselines/<suite>.jsonl` (committed).
4. Writes the report for the run against the baseline.

## 4. bench/report

- Takes the fastest repeat per rung.
- Fits log(seconds per unit) = log a + k log n by least squares, per phase,
  per series. A series is (mode, family, host, threads, source tree,
  certifier path), so the certifier's dense path (n_real ≤ 1000) and sparse
  path never share a fit, and desktop and pod points never mix. It drops
  points under 20 ms or 20 perf samples, and fits only a span of 1.5× in n or
  more. The interval on k is the 95% t-interval. The extrapolation
  interval is the 95% interval of the fitted mean at the target n. It
  assumes the power law holds out to the target; a cache or memory cliff
  between the ladder and the target breaks that assumption.
- Fits peak RSS the same way.
- Flags regressions against `baselines/<suite>.jsonl`: more than 15% slower
  at the same rung, in total or in any phase above 10% share; an exponent
  whose interval lies above the baseline's interval; any change of status or
  certified bound.
- Writes `report.md`, `fits.json` and one SVG per series (log-log, measured
  points, fit, dashed extrapolation, both targets marked).
  `baselines/report/` holds the report over every recorded baseline.

On the shared desktop one run can be 2× slow under load: the first solver-g1
baseline took 29.3 s, and an A/B of the same code minutes later took 15.2 and
15.5 s. Use `--repeat 2` or more; the report takes the fastest repeat and
prints the 1-minute load average next to each rung.

## 5. How to bench a change

Every agent that changes solver, certifier or builder code follows these
steps and records the numbers in its HANDOFF log line.

1. **Micro-benchmark** the code you touched before and after:
   `bench/run <suite> --tier micro --ref HEAD`, then `bench/run <suite> --tier micro`
   (your working tree). For the certifier this is one n = 500 certificate; for
   solver-rs it is the G1 operator per inner iteration. Compare the phase you
   changed.
2. **Ladder fit** on the desktop: `bench/run <suite> --repeat 2`. The report
   prints k with its interval per phase and flags any regression against the
   baseline. Results must match too: the same status and the same certified
   bound, or an explanation.
3. **Extrapolated target cost**: read the `at 7λ` and `at 100λ²` columns. If
   the change targets large n, run the pod tier (below) and use its fit.
4. **Record**: one HANDOFF line with suite, ref, k [interval] and the 7λ cost
   of the phase you changed and of the total, plus the report path. When the
   change lands, re-record the baseline:
   `bench/run <suite> --ref HEAD --repeat 2 --record-baseline`, and commit
   `bench/baselines/`.

Pod tier (anything over about 2 minutes):

```
BOUNDS_POD_SLOT=bench pod/bounds_pod.sh up c8a.4xlarge 90
BOUNDS_POD_SLOT=bench bench/pod.sh setup            # or: setup HEAD; bench/pod.sh sync re-pushes bench/ only
BOUNDS_POD_SLOT=bench bench/pod.sh run certifier-synth-herm --tier fast
BOUNDS_POD_SLOT=bench bench/pod.sh run certifier-synth-herm   # --tier pod
BOUNDS_POD_SLOT=bench bench/pod.sh check
BOUNDS_POD_SLOT=bench bench/pod.sh pull && bench/report bench/results/<pod run dirs>
BOUNDS_POD_SLOT=bench pod/bounds_pod.sh down
```

Run the fast tier on the pod as well, so the pod fit spans the whole ladder on
one host.

## 6. Next adapters

- **Real dense-LDOS instances**: the builder's dense G at L = 1λ and 2λ once
  solver-rs writes duals for them; add them to `certifier-dense-synth`'s
  ladder as a `dense-ldos` fixture suite with the certified bound as the
  reference.
- **solver-rs GPU** (`--gpu`): the same trace files; set `mem.peak_gpu_bytes`
  from the trace and record the GPU in `host.gpu`.
- **solver-rs matrix-free and LDOS operators** (`solver-ldos`, `--green`): a
  pixel ladder per operator, so the operator choice is a fitted crossover.
- **builder**: wall and peak RSS of `ldos_g.py` per L.
- **Certifier timing**: the SDPA mode could log the same `[t s, rss] step`
  lines as the dense mode; bench would then drop perf for it.
