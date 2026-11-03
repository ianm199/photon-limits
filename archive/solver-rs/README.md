# solver-rs

Rust low-rank SDP solver spike for the bounds project: Burer–Monteiro
augmented Lagrangian with eigenvector rank steps, real and native complex
Hermitian blocks, f32 or f64 iterations with an f64 dual. Design:
`../docs/solver-design.md`. Decision: `../docs/solver-rs-decision.md`.
Conformance tables: `../docs/solver-rs-conformance.md`.

## Commands

Toolchain: `nix shell nixpkgs#cargo nixpkgs#rustc nixpkgs#gcc`.

```sh
cargo build --release
cargo test --release
target/release/solver-solve --sdpa ../instances/g0-maxeig-herm.dat-s --meta ../instances/g0-maxeig-herm.json \
  --complex-native --certifier ../certifier/target/release/certify --certify-every 5
target/release/solver-report runs/<run>            # summary, kernel profile, chart.svg
target/release/solver-report --table runs/a runs/b # one row per run
target/release/solver-plant fixtures               # rewrite the planted fixtures
target/release/solver-bench --sdpa fixtures/phase-200.dat-s --rank 16 --complex-native
scripts/conformance.sh runs/conformance            # full matrix; minutes, run in the background
scripts/table.sh runs/conformance > ../docs/solver-rs-conformance.md
```

`solver-solve` exits 0 when converged, 1 when it stopped unconverged (the last
y is still certified), 2 on an error, 64 on a usage error. Set
`SOLVER_LOG=solver=trace` to see the per-kernel `tracing` spans on stderr.

## Run directory

| File | Content |
|---|---|
| `config.json` | instance, sha256, options, block conversions |
| `trace.jsonl` | one record per outer iteration; no wall time in deterministic mode |
| `timing.jsonl` | per-kernel ns per iteration; kernels + `untimed_ns` = `iter_ns` |
| `certify.jsonl` | certifier status and certified bound every N iterations and at the end |
| `duals/` | the y files and certifier outputs (git-ignored) |
| `summary.json` | final status, objectives, residuals, final and best certificate |
| `y_final.txt` | final SDPA y, one value per line |
| `certifier-meta.json` | the metadata handed to the certifier |

Only numbers in `certify.jsonl` and `summary.json` under `certified_bound` are
bounds. `raw_physical_bound` and `dual_obj` are uncertified.

## Layout

| Path | Role |
|---|---|
| `src/sdpa.rs` | SDPA reader; refuses out-of-range, duplicate and non-finite entries |
| `src/model.rs` | X-problem in min form; exact de-embedding of [[A, −B], [B, A]] blocks |
| `src/operator.rs` | `SdpOperator` trait; sparse union-pattern implementation; dense GEMM path |
| `src/alm.rs` | ALM loop, L-BFGS inner solve, rank steps |
| `src/linesearch.rs` | exact quartic line search |
| `src/eig.rs` | λ_min of S: faer dense up to n = 1024, Lanczos above |
| `src/trace.rs`, `src/profile.rs` | records, kernel counters and `tracing` spans |
| `src/certify.rs` | certifier CLI wrapper |
| `fixtures/` | planted instances from `solver-plant` (certifier metadata format) |
