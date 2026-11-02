# G6a step 2: dense in-memory certifier, conformance, E1–E3

2026-11-02. `certify dense-ldos` exists, reproduces the G4 certificates, and
passes its planted-dual tests. No pod was launched and no money was spent.
E1 and E2 came back before any 768 GB run, as the coordinator asked, and
both are at or over their lines. The certifier is pinned at source_sha256
`dd2c250887f39c92870f233ef1a86310a67a2182b4af7f3e9db74b702d22cbdb`.
README.md, "dense-ldos mode", has the formulation, the proof that complex PSD
equals PSD of the SDPA embedding, and the guarantee.

## What was built

- **The subcommand.** `certify dense-ldos --spec S.json --g G.bin --y Y
  [--threads N] [--margin file|tight]`. F(y) is assembled as an
  (N+1)-dimensional complex Hermitian matrix straight from G. Each entry
  carries a rigorous rounding bound.
- **The witness.** faer's parallel LLT, factored in place.
- **The residual check.** The certifier's own tiled kernel. It uses a fixed
  summation tree and regenerates F(y) from G during the pass.
- **Memory.** G plus one n² work matrix.
- **Determinism.** The JSON is byte-identical across runs and across 1, 3
  and 8 threads (tested). faer's LLT gives the same bits for Seq and 2–16
  threads at n = 2000 and 6000.
- **The correction.** The file mode's: Weyl correction along F_ν, then a
  direct re-check of F(y'). When λ_min(F(y)) is proven ≥ 0, the certified
  value is c·y with t = 0, in both modes (tested).
- **`--margin tight`.** τ = 4·slack + 2^-52·max|F| in place of the file
  mode's 8·slack + 2^-30·max|F|. The default stays `file`. At R ≥ 1e7 the
  2^-30 term dominates the certificate's cost (see E2).

## Conformance (must pass before anything new is certified): PASS

The test-only generator `certifier/tests/dense_g4_extract.rs` writes G.bin
and the spec from each G4 SDPA file. The builder has no G writer for the G4
SDPA instances. Its new `ldos_g.py` G for L = 0.5 differs from the G inside
the SDPA file in the last bits, because it comes from a separate LU route.
The dense assembly rebuilds every F_0…F_801:

- pixel matrices: bit for bit;
- F_0: within 2e-19;
- F_ν: within 1.7e-18 on entries up to 260.

That pins the variable ordering and every sign.

All nine existing G4 duals certify in both modes. The data is in
runs/20261102T050000Z-cpu-g6a-dense-conformance/ (table.tsv, certs/,
conformance.sh).

| Instance | Dual | File-mode η | Dense η | Dense − file |
|---|---|---:|---:|---:|
| imchi1 | CSDP | 1.595152338 | 1.595152203 | −1.4e-7 |
| imchi2 | CSDP | 1.646817020 | 1.646815879 | −1.1e-6 |
| imchi3 | CSDP | 1.653106186 | 1.653103327 | −2.9e-6 |
| imchi4 | CSDP | 1.653806021 | 1.653802701 | −3.3e-6 |
| dc9-imchi4 | CSDP | 1.582768613 | 1.582765738 | −2.9e-6 |
| imchi1 | cuLoRADS | 1.595153009 | 1.595152874 | −1.4e-7 |
| imchi2 | cuLoRADS | 1.646831656 | 1.646830518 | −1.1e-6 |
| imchi3 | cuLoRADS | 1.653138243 | 1.653135382 | −2.9e-6 |
| imchi4 | cuLoRADS | 1.654020251 | 1.654016942 | −3.3e-6 |

The values do not match to the last digit, and they cannot. The two modes
prove the same matrix with different arithmetic.

- **What agrees.** The raw objectives are identical, and the λ_min
  estimates agree to 6e-19.
- **Why the dense mode is lower.** Its proof slack is 30% smaller, 8.1e-13
  against 1.16e-12. Its proven d is 5.7e-7 relative larger, because the
  file mode's proof of λ_min(F_ν) carries more slack.
- **How that moves η.** Both feed t = (τ − l)/d, and Δη = scale · κ · Δt.
- **The dense mode is never above the file mode.** File-mode numbers are
  unchanged from HANDOFF.
- **Tight margin.** With `--margin tight`, imchi4 certifies 1.6530972 (CSDP)
  and 1.6533114 (cuLoRADS). That is 7e-4 below the file-mode margin's value,
  and 6e-6 above CSDP's raw 1.6530912.

**G5b.** There is no dense conformance for G5b. Its 1λ–3λ instances are in
field form, with variables E on every FDFD cell, so their multipliers do not
map onto the dense form. No G5b dual exists either: cuLoRADS reported
numerical errors at 1λ, the 2λ Im χ = 1e-4 build has no PD direction, and
3λ was not built.

**Planted bad duals.** tests/dense_tests.rs runs 84 cases on synthetic
instances with exactly known optima: 60 with the file margin and 24 with the
tight margin. The synthetic G, E and g are dyadic, so binary64 arithmetic is
exact, and that is checked in rationals. Each case certifies at or above the
optimum or refuses. With the file margin, 57 certify and 3 refuse.

## E1: parallel against current, projected to 78,401 — at the 45-minute line, not under it

Per-attempt cost on the desktop (Ryzen 9 9950X, loaded, 16 threads):

| Complex n | Dense factor, 16 threads | Dense residual, 1 / 16 threads | File-mode factor (Seq, real 2n+1) | File-mode residual (scalar) |
|---:|---:|---:|---:|---:|
| 1,001 | 0.04 s | 0.10 / 0.012 s | 0.04 s | 2.1 s |
| 2,001 | 0.09 s | 0.67 / 0.059 s | 0.25 s | 23 s |
| 4,001 | 0.21 s | 4.9 / 0.37 s | – | – |

- **Measured end to end.** At n_px = 4,000 the full certification (F_ν,
  F(y), F(y')) takes 6.8 s with 0.5 GB peak RSS. At n_px = 16,000 the F(y)
  proof alone (two factors, Krylov estimate, residual) takes 36.7 s.
- **Projection to 78,401 (n³ scaling).** The F(y) proof takes 72 min on 16
  desktop cores. I assume 3.5–4.5× that throughput on r7a.24xlarge (96 Zen 4
  cores; residual scaling measured 13× on 16 threads). That gives 16–21 min
  per proof. A full run is about 2.6 proofs plus 1–2 min to read and hash
  G, so **about 45–55 min**. The file mode would take about 16 days per
  residual.
- **Ozaki at 6–15× the residual cost** would push a 7λ run to 2–5 h.
- **Memory.** 197 GB at 7λ fits a 384 GB r7a.12xlarge. 160,000 pixels need
  820 GB, which does not fit 768 GB without the kernel-table G (tricks doc
  #3). Time there projects to 6–8 h.

## E2: R and slack against the budget — fails at Im χ = 1e-4; at Im χ = 1e-2, plain fp64 passes only if c·y stays below about 125

**R measured by the certifier.** The scan runs the certifier's own proof of
λ_min(F_ν) at θ = 0 over κ, on the builder's G files. G, E and g do not
depend on χ. Logs: e2-imchi4.txt and e2-imchi2.txt in the run folder.

| L | Im χ = 1e-4, best proven R | Im χ = 1e-2, best proven R | Builder, Im χ = 1e-2 (θ tuned) |
|---|---:|---:|---:|
| 0.5λ | 1.3e9 | 2.6e6 (θ = 0) | 4.9e5 |
| 1λ | 2.0e10 | 4.2e6 | 4.2e6 |
| 2λ | 1.0e11 | 1.15e7 | 1.1e7 |

At Im χ = 1e-2, R agrees with the builder's table. The budget at 7λ, R ≈ 4e7,
is 2.5e-11 (the coordinator's figure, 1e-3/R in c·y units).

**What the proof spends.** The relative columns divide by max|F(y)| = c·y.

| Term | Real G4 dual, n = 401 | Synthetic, n = 1k–16k | Model at 78k / 160k |
|---|---:|---:|---:|
| fp64 residual rounding bound | 2.3e-13 | 2.0e-12 | 4·DEPTH·u (‖F‖_F + tr F): 8.9e-14 / 1.07e-13 per unit |
| computed residual + assembly + gap (exact-residual floor) | 1.3e-15 | 1.4–3.8e-15 | about 5e-15 (gap policy 2^-48 ≈ 3.6e-15) |
| File-mode margin 2^-30 | 9.3e-10 | 9.3e-10 | 9.3e-10 |

- **The real dual's trace is dominated by the (s, s) entry.** tr F ≈ 1.1
  max|F|, and the Collatz–Wielandt ratio ‖L‖_F²/ρ(|L||L|ᴴ) is only 1.1.
  With that structure, the plain fp64 floor at 78k is about 2e-13 · c·y. It
  passes 2.5e-11 only while c·y ≲ 125.
- **If pixel diagonals carry the trace,** as in the synthetic family (tr ∝ n),
  plain fp64 is over budget by orders of magnitude.
- **No dense L ≥ 1 dual exists yet,** so the 7λ trace and c·y are unknown.
  At 0.5λ, c·y = 0.71.
- **An exact (Ozaki-class) residual** keeps the floor near 5e-15 · c·y.
  That passes up to c·y ≈ 5,000, at E1's cost above.
- **The file-mode margin fails outright at R ≈ 4e7.** It costs 3.7% of c·y.
  Any correction-route certificate for G6a must use `--margin tight`.
- **The budget's units decide part of the verdict.** If the target is 1e-3
  of η rather than 1e-3 absolute in c·y, the budget is c·y times larger.
  Plain fp64 then passes with R · 2e-13 ≈ 1e-5 relative.

## E3: smallest margin ε the dense mode proves (for the strictly-feasible route)

A dual with F(y) ⪰ εI certifies as c·y with no correction once ε exceeds the
proof slack. Measured on synthetic duals made strictly feasible (y_ν + 1e-6
relative), relative to max|F|:

| Complex n | Proof slack, current policy | Plain fp64 floor | Exact-residual floor |
|---:|---:|---:|---:|
| 1,001 | 2.0e-12 | 2.0e-12 | 3.8e-15 |
| 2,001 | 2.9e-12* | 2.0e-12 | 3.1e-15 |
| 4,001 | 2.0e-12 | 2.0e-12 | 2.3e-15 |
| 8,001 | 5.6e-12* | 2.0e-12 | 1.9e-15 |
| 16,001 | 2.0e-12 | 2.0e-12 | 4.8e-15 |
| 78,401 (extrapolated) | | 2e-13 · c·y on real structure; ∝ tr F | about 5e-15 |
| 160,001 (extrapolated) | | 2.4e-13 · c·y on real structure | about 5e-15 |

\* These runs predate the 2^-48 gap policy, which now applies at every n
above 2048. Cholesky succeeded at a gap of u · max|F| at every measured n.

In absolute terms, the plain fp64 floor grows linearly with tr F(y). It was
3.3e-10 at 1k and 5.5e-9 at 16k on the synthetic family. The exact floor
tracks ‖F‖.

## Recommendation

1. **Get one dense dual at 1λ or 2λ, Im χ = 1e-2,** from solver-rs. Its tr F
   and c·y decide whether the plain fp64 residual is enough for 7λ. It
   takes minutes with this certifier.
2. **If c·y·(tr F/max|F|) at 7λ projects above about 125,** implement the
   exact residual. Pair it with the kernel-table G and a faster residual
   kernel, so that E1 stays near an hour.
3. **Run the 4λ timing on the cert pod** once (1) is settled. The
   synthetic generator (`certifier/examples/dense_synth.rs`) writes any
   size.
