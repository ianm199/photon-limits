# Breaking the memory wall of the tight LDOS bound

2026-11-03. Replaces the 2026-11-02 version of this note, which was written
before the structured interior-point method (IPM) existed. Desktop runs only,
$0 of pod spend. Prototypes are in `research/memory/`; runs are in
`runs/20261103T01*-desktop-memory-*` and `runs/20261103T02*-desktop-memory-*`.
"Measured" means a run in this note or in a doc it cites. "Estimate" means
operation counts.

## Scorecard after the overnight runs (2026-11-03, afternoon)

Other sessions ran plan steps 1–3 overnight in the real solvers
(docs/overnight-2026-11-03.md; `ipm/ldos_ipm_gpu.py --mirror`, `completion/`).
Both reformulations held up as exact. My cost model for the completion IPM
was wrong by about 30×, and the mirror speedup fell short of its falsifier.

| Prediction in this note | Confidence given | Outcome | Verdict |
|---|---:|---|---|
| The symmetry reduction is exact | 0.9 | Iterate-match with exact step lengths to 1e-11–1e-13 at 21, 41 and 81 cells. Mirror and full certify the same values: 4.2121299642 (41 cells), 12.898994810 (81), 20.868937293 (121), all with no correction | held |
| Symmetry cuts per-iteration cost at least 3× at n ≥ 6,000 | 0.9 | One H100, 3λ: 2.04 s against 3.86 s, 1.9×. Peak memory 31.0 against 55.5 GB. The n³ phases shrank 4–6×. The Schur build and the Lanczos step lengths did not shrink | **falsified** (1.9×, not 3×) |
| The completion IPM certifies the dense value at 2λ | 0.5 | 12.693390764 in 58 iterations against 71. Then 4λ on one H100: 27.601783903 in 68 iterations against 95, 41 GB on the device against 134.6 GB on an H200 | held, and beyond: 4λ |
| The primal drift is the method's open risk | — | The drift is the Newton-solve defect A(dX) − Rp. Up to 3 steps of refinement of dy against the exact operator hold pinf near 1e-10. A primal guard returns the best dual | resolved |
| The Schur Cholesky dominates the completion iteration, so 7λ runs at about 6 s per iteration on one H100, about $2 per bound | 0.5 | At 4λ the Schur Cholesky is 2.0 s of 43 s (5%). Sparse block solves dominate (passes 18.8 s, Schur build 6.0 s), and they are bound by per-supernode launches and bandwidth, not flops. Projection from the 4λ phases: about 180 s per iteration at 7λ with symmetry, $16–22 on one H100 | **refuted** (about 30× off) |
| The chordal extension stays near 170 entries per row | 0.9 | The stored extension with leaf amalgamation is 1.70× the synthetic factor at 4λ, inside the 2× falsifier | held |
| The 0.75λ emulation's slower path (114 against 80 iterations) | — | The real completion IPM is faster than dense at every size: 58 against 60, 63 against 87, 58 against 71, 68 against 95. A coarse ("wide") amalgamation crawls at 2λ and 4λ. So the emulation's slow path came from its extension or its coordinate round trips | emulation artifact |
| Low-rank IPMs cannot follow the path | 0.85 | 1λ: X needs ≥ 1,583 of 1,601 eigenpairs to gap 1.8e-3, below n/10 only at gap 2.2e-7 | held at 0.5λ and 1λ |

What the corrections change:

- **7λ tight is still affordable, at about 10× my estimate.** The measured
  projection is $16–22 on one H100 with symmetry added to the completion IPM
  (confidence 0.5 within 2×). That is against $125–205 on 8 × H200 for the
  dense route.
- **The lever is the block-solve cost, not flops.** The overnight log ranks a
  cheaper corrector first: the predictor pass is 3 S-solves and 2 X̂-solves per
  column, 23% of the iteration. Second come batched or graph-captured solves
  over the small supernodes. Mirror symmetry in the completion IPM comes third.
- **Symmetry pays less where work is not n³.** On the dense GPU IPM the gain
  is 1.9× at 3λ. In the completion IPM it halves the solves and cuts the Schur
  Cholesky 8×, so it should give at least 2× there too. Not measured.

## Summary as written before the overnight runs

The tight bound needs a second-order method. The only one that converges on
our near-degenerate optimum is the HKM interior-point method. Today it holds
the primal X, the dual slack S and about eight more dense n × n matrices, plus
a dense Schur matrix of twice that size. That is 1.0–1.1 TB at 7λ. Two exact
reformulations remove almost all of it, and both passed a cheap falsifier
today.

1. **Mirror symmetry.** Our square, grid and source are symmetric about the
   design's horizontal midline once the design has an odd number of cell
   rows. An invariant SDP has an invariant optimum, so X and S split into an
   even block and an odd block of size n/2 each. The method does a quarter of
   the flops and holds about half the memory (a quarter for the Schur
   matrix). The reduced solver takes the full solver's steps to 6 digits and
   runs 3.2× faster at n = 1,682. Its dual certifies 1.6830279114 (0.525λ)
   and 4.2121299642 (1.025λ) on the full instances, R-free and with no
   correction.
2. **Matrix completion in field coordinates.** In the design-field form
   (docs/sparse-ldos-ipm.md), every constraint, the objective and S touch X
   only on a sparse pattern: the 13-point stencil plus one dense boundary-ring
   block. An SDPA-C style IPM stores X only on a chordal extension of that
   pattern. It uses the maximum-determinant completion wherever the step
   needs more, and that completion has a sparse inverse factor. The chordal
   extension holds 164 entries per row at 7λ: 0.2 GB against 98 GB for a
   dense X. A dense emulation of this method at 0.5λ certifies 1.6465721696
   R-free, the same value as the dense IPM. At 0.75λ it certifies
   2.6906825466 against the dense 2.6906825466, but it needs 114 iterations
   against 80. In both runs the primal drifts after the dual converges, the
   same defect the sparse field-form IPM showed, and the drift starts earlier
   at the larger size.
3. **Together they leave one dense object, the Schur matrix.** At 7λ it is
   49 GB with symmetry, so one 80 GB GPU holds the whole solve. Estimated
   cost: 6 s per iteration and about $2 per 7λ bound, against $125–205 on
   8 × H200 for today's dense plan. [Refuted by the 4λ run: about 180 s per
   iteration and $16–22; see the scorecard.] 10λ needs about 205 GB on 2 × H200, about
   $10. A first 3D slab looks feasible on one GPU. That last estimate carries
   confidence 0.3, because the 3D field form has a dense surface block and is
   not built.
4. **Low-rank IPMs are refuted for this problem.** Along the 0.5λ path, X
   needs at least 398 of its 401 eigenpairs for a 1e-6 trace tail in the
   first 53 of 62 iterations. X − μS⁻¹ is just as full. X drops below rank 20
   only once the gap is below 1e-6. So a low-rank factor cannot carry the IPM,
   and matrix-free Schur products cost as much as building the matrix.
   Burer–Monteiro with second-order steps, low-rank IPMs (Loraine,
   Chiu–Zhang, Bellavia–Gondzio–Porcelli) and sketching IPMs all assume what
   this path does not have.
5. **ML-systems tricks are second order once the memory is gone.** Ozaki-II
   ZGEMM emulation (4–5.6× native on B200), an fp32 Schur Cholesky with
   iterative refinement (works while the Schur condition number is below
   about 1e7, which held for 54 of 62 iterations at 0.5λ), and tiled
   out-of-core GEMMs (compute-bound at 7λ, unlike the solver streaming the
   old note rejected). On H100/H200 each buys at most 2–5× in time. None
   moves the memory wall the way the two reformulations do.

**Recommendation, in order.** (1) Build odd-cell instances and put the
two-block structure into the dense GPU IPM. That is the cheapest exact win,
4× fewer flops on the code that already certifies 4λ. (2) Build the
completion IPM in field coordinates on the CPU at 1λ–2λ, with a primal-drift
guard. Port its Schur build and Cholesky to one GPU, then run 7λ with
symmetry. (3) Keep Princeton's GCD as the cheap screening tier and cross-check
(0.3–2% loose, 4.5 GB at 7λ). Details and the order of work are in "Plan".

## Where the memory goes today

| L | n = N + 1 | One complex n × n matrix | Real Schur matrix (2N + 1)² | Dense IPM peak (10–11 matrix units) |
|---:|---:|---:|---:|---:|
| 3λ | 14,401 | 3.3 GB | 6.6 GB | 64 GB measured on one H100 |
| 4λ | 25,601 | 10.5 GB | 21 GB | 140 GB measured on one H200 |
| 7λ | 78,401 | 98 GB | 197 GB | 1.0–1.1 TB |
| 10λ (100 λ²) | 160,001 | 410 GB | 819 GB | 4.1–4.5 TB |
| 3D slab, 4λ × 4λ × 0.3λ at λ/30, vector field | about 389,000 | 2.4 TB | 540 GB (m ≈ 260k) | about 25 TB |

Sources: docs/l1-ldos-route.md ("7λ design", "FFT products"),
docs/sparse-ldos-ipm.md ("3D thin slab"). The FFT products removed the dense
G from the iteration. X, S, W = S⁻¹, the directions, the corrector term and
GEMM outputs remain. Each iteration costs about 5 ZGEMM-equivalents, 6 FFT
products and three Cholesky factorizations. The iteration count is 62–130 on
the measured ladder and 170 on the symmetric 1.025λ instance below.

## What the falsifiers found

### F1. X is full rank along the IPM path [measured]

`research/memory/path_spectra.py` reruns ipm/ldos_ipm.py's iteration at 0.5λ,
Im χ 1e-2, ε 1e-10, X₀ = S₀ = 1000·I. At every iteration it records how many
eigenpairs of X, and of X − μS⁻¹, a rank-r representation needs. It also
records the Schur matrix's spectrum. The run reproduces the certified value
1.6465721696 in 62 iterations
(runs/20261103T0100Z-desktop-memory-pathspectra-L0p5).

| Iteration | Gap | Rank of X for a 1e-6 trace tail | Same, 1e-10 | Rank of X − μS⁻¹, 1e-6 of tr X | Schur condition | Schur eigenvalues above 1e-6 of max |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1.0 | 401 | 401 | 400 | 2.4e3 | 801 |
| 30 | 1.0 | 401 | 401 | 399 | 6.4e4 | 801 |
| 45 | 0.32 | 400 | 401 | 399 | 3.1e4 | 801 |
| 50 | 1.4e-2 | 400 | 401 | 395 | 1.5e4 | 801 |
| 55 | 1.2e-6 | 193 | 400 | 11 | 2.8e8 | 67 |
| 57 | 5.0e-8 | 3 | 398 | 3 | 1.5e10 | 9 |
| 61 | 8.6e-10 | 3 | 345 | 3 | 5.1e11 | 9 |

- X needs at least 398 of 401 eigenpairs through iteration 52 (gap 7e-4) and
  393 at iteration 53. It drops to 14 at iteration 56 (gap 2e-7) and to the
  optimum's rank, 3, at 57. Even then a 1e-10 trace tail needs 345 of 401.
- X − μS⁻¹ is not low rank either. It needs at least 386 eigenpairs through
  iteration 51 (gap 5e-3). So "μS⁻¹ plus a low-rank correction", which would
  let a sparse S carry the primal, fails as well.
- The Schur matrix has no small set of outlying eigenvalues until the end.
  Loraine-style low-rank preconditioners assume such a set.
- Falsifier for the claim "a low-rank IPM cannot follow this path"
  (confidence 0.85): a 1λ or 2λ path whose X has a 1e-6 trace tail at rank
  below n/10 before the gap reaches 1e-4. It did not fire at 1λ
  (2026-11-03, n = 1,601, 89 iterations, certified value 3.8100940
  reproduced): X needs at least 1,583 of 1,601 eigenpairs through iteration 70
  (gap 1.8e-3), 1,444 at iteration 73 (gap 6e-5), and drops below n/10 only at
  iteration 77 (gap 2.2e-7). The Schur condition number rises from 1e6 at
  iteration 20 to 5e14 at the end
  (runs/20261103T2250Z-c8a.4xlarge-memory-pathspectra-L1).

### F2. Mirror symmetry is exact and pays 3–4× [measured, certified]

**The current instances are not symmetric.** `research/memory/mirror_check.py`
mirrors the design rows j → Lc − 1 − j. G is invariant to 8e-10 (LU roundoff).
The incident field and the source row move by 10%, because the source sits on
row Lc/2 of an even Lc, half a cell off the axis. The certified 0.5λ and 1λ
duals are 26–54% asymmetric. builder/ldos_g.py with an odd `--L-cells` puts the
source on the axis. Then E_i and g are invariant to 3e-9.

**The reduced solver.** `research/memory/sym_ipm.py` writes X = Q diag(X_e,
X_o) Qᵀ in the even/odd basis. One constraint per mirror orbit remains. Each
orbit constraint keeps the row-times-column shape of the pixel constraint in
each block, so the Schur matrix is the ldos_ipm.py Hadamard construction summed
over two blocks. A pair-orbit multiplier maps back as y_j = y_p(j) = ŷ/2. The
instance is mirror-averaged first (`symmetrize`; it changes G by 4e-10 to
6e-10 and E by 2e-9), so the certified instance is exactly invariant.

| Instance | Solver | n (blocks) | m | Iterations | Seconds per iteration | Certified η, R-free, no correction |
|---|---|---|---:|---:|---:|---:|
| 21 cells (0.525λ), Im χ 1e-2, ε 1e-10 | full | 442 | 883 | 55 | 0.199 | 1.6830279113644 |
| | reduced | 442 (232 + 210) | 463 | 57 | 0.077 | **1.6830279113576** |
| 41 cells (1.025λ), Im χ 1e-2, ε 1e-10 | full, first 16 iterations | 1,682 | 3,363 | | 6.0 | |
| | reduced | 1,682 (862 + 820) | 1,723 | 170 | 1.85 | **4.2121299642** |

- At 1.025λ the full and reduced runs agree to 6 digits in both step lengths
  and to 9 digits in the dual objective for all 16 compared iterations. So the
  reduction changes the cost and not the path.
- The speedup is 3.2× at n = 1,682 on 4 desktop threads, against 4× for the
  n³ parts. The Schur Cholesky gains 8×.
- The 1.025λ instance took 170 iterations, against 85 at 40 cells. The full
  solver takes the same steps, so that is the instance. It is not the
  reduction.
- Every certificate used `certify dense-ldos` (source 6478382b…) on the full,
  mirror-averaged instance. The λ_min lower bounds are 9.93e-11 and 9.68e-11
  against ε = 1e-10.
- Runs: runs/20261103T0130Z-desktop-memory-sym-L21-{full,sym},
  runs/20261103T0140Z-desktop-memory-sym-L41-{full,sym}. Instances:
  research/memory/inst/symavg-L{21,41}-imchi2.* (gitignored binaries; rebuild
  with the commands in research/memory/README.md).

### F3. A completion IPM certifies at 0.5λ; the primal drifts late [measured, certified]

**Fill.** `research/memory/chordal_fill.py` builds the design-field pattern
(13-point stencil, a dense block on the outer two rings and s) and factors it
with CHOLMOD's nested dissection
(runs/20261103T0150Z-desktop-memory-chordal-fill.jsonl):

| L | n | Dense block | nnz of the chordal extension (factor) | Per row | Largest clique | Complex GB | Dense X GB |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1λ | 1,601 | 305 | 1.48e5 | 92 | 310 | 0.002 | 0.04 |
| 3λ | 14,401 | 945 | 2.06e6 | 143 | 952 | 0.033 | 3.3 |
| 5λ | 40,001 | 1,585 | 6.45e6 | 161 | 1,591 | 0.10 | 25.6 |
| 7λ | 78,401 | 2,225 | 1.28e7 | 164 | 2,225 | 0.21 | 98 |
| 10λ | 160,001 | 3,185 | 2.73e7 | 171 | 3,215 | 0.44 | 410 |

The largest clique is the boundary-ring block. One sparse factorization costs
1.4e10 flops at 7λ, and one solve costs 2.6e7 flops per right-hand side (times
4 for complex).

**Numerics.** `research/memory/completion_ipm.py` emulates the method densely.
It builds T⁻¹ = [[G, E_i], [0, 1]], the map from P coordinates to field
coordinates. It reads the pattern of S_f = Tᴴ S_d T off a random dual point:
everything off the pattern is below 1.3e-15 of the maximum. After every
update, it replaces X_f by the max-determinant completion of X_f on the
chordal extension, using the clique formula for the sparse inverse factor.
The primal step length is the largest that keeps every maximal clique block
positive definite. That is exactly the condition for completability. The
completion self-check matches X on the extension to 5e-16, and its inverse
vanishes off the extension to 4e-17.

| Case | Dense IPM | Completion emulation |
|---|---|---|
| 0.5λ (20 cells), Im χ 1e-2, ε 1e-10; E′ 47k of 161k entries | dual feasible at iteration 35; converged at 62; certified 1.6465721695573 | dual feasible at 33; dual objective converged to 10 digits by 57; certified **1.6465721695529**, no correction, λ_min ≥ 9.94e-11 |
| 0.75λ (30 cells), Im χ 1e-2, ε 1e-10; E′ 143k of 812k | dual feasible at 48; converged at 80; certified 2.6906825466463, λ_min ≥ 9.83e-11 | dual feasible at 71; dual objective within 3e-10 of the dense one by 106; best dual (114) certifies **2.6906825466436**, no correction, λ_min ≥ 9.83e-11 |

- Both duals converge to the dense value, and both certificates sit 3–4e-12
  below the dense ones.
- The primal does not hold. At 0.5λ, pinf is 5e-10 at iteration 48, 1.6e-5 at
  55 and 4.4 at 63, where the Schur matrix stops being positive definite. At
  0.75λ it passes 1e-6 at iteration 100 (gap 3e-4), reaches 0.8 at 110, and a
  clique block loses definiteness at 114. In both runs the dual converged
  first, but at 0.75λ the margin was a few iterations. The sparse field-form
  IPM showed the same drift at 2λ (pinf 1e-6 at iteration 50, 0.96 at 69;
  docs/sparse-ldos-ipm.md). Field coordinates carry κ(T) = 4.5e3 at 0.5λ and
  6.1e3 at 0.75λ, and the emulation also pays two dense transforms per
  iteration. So these runs cannot tell how much of the drift belongs to the
  method.
- The path changes. Completion replaces the off-pattern entries of X, so the
  direction differs from the dense one. At 0.5λ that cost nothing. At 0.75λ the
  infeasible phase ran 71 iterations against 48, with primal steps of about
  0.03 against 0.04–0.07.
- Falsifier for "the completion IPM certifies the dense value at 2λ"
  (confidence 0.5): a field-coordinate implementation whose primal drift stops
  the run before the dual gap reaches 1e-8, under a guard that returns the
  best dual. Fixes to try first: iterative refinement of the Schur solve
  against the exact 𝒜, and carrying X in P coordinates on the pattern, as
  docs/sparse-ldos-ipm.md proposes.

## Ranked ideas

Times assume 100–170 iterations, fp64 Cholesky at about 35 TFLOPS sustained
per H100 or H200 (half the tensor-core peak), and $3.99 per H100 SXM hour and
$5.3 per H200 hour (Runpod, from the ledger). "Unit" means one complex n × n
matrix.

| # | Idea | Memory at 7λ / 10λ / 3D slab | Time and cost at 7λ / 10λ / 3D slab | Certificate risk | Confidence | Falsifier | Status |
|---:|---|---|---|---|---:|---|---|
| — | Today: dense HKM, FFT products | 1.0–1.1 TB / 4.1–4.5 TB / about 25 TB | 133 s per iteration on 8 × H200, $125–205 / out of reach / out of reach | none | measured to 4λ | | baseline |
| 1 | Mirror symmetry on the dense IPM | 0.45–0.5 TB / 2.0–2.3 TB / about 6 TB (order-4 group) | about 66 s per iteration on 4 × H200, $40–65 / out of reach / out of reach | None for validity: the expanded y is certified on the full instance. The instance must be exactly invariant, so the ladder is rebuilt with odd cell counts and the values move | 0.9 for 4× flops at 7λ | reduced and full iterates diverge before gap 1e-6, or a per-iteration gain below 2.5× at n ≥ 6,000 | F2 passed at 0.525λ and 1.025λ |
| 2 | Completion IPM in field coordinates | Schur 197 GB + 1 GB / 819 GB + 2 GB / 540 GB + about 160 GB for the dense surface clique | about 20 s per iteration on 2 × H200, $6–10 / about 41 s on 8 × H200, $50–85 / about 50 s on 8 × H200, $60–100 | None for validity: sparse-ldos certifies y. Risk to tightness: primal drift may stop the run early, so ε or the stopping dual is worse | 0.5 that it certifies the dense value at 2λ; 0.5 for the 7λ time | F3's falsifier | F3 passed at 0.5λ and 0.75λ (certified); drift open |
| 3 | 1 + 2 together | Schur 49 GB / 205 GB / about 34 GB + 10 GB cliques | about 6 s per iteration on one H100, under $2 / about 23 s on 2 × H200, $7–12 / estimate minutes per iteration on one H200, under $30 | as 1 and 2 | 0.5 for 7λ on one 80 GB GPU; 0.3 for the slab | the 7λ Schur build plus Cholesky above 30 s per iteration on one H100 | not built |
| 4 | Out-of-core tiles for the Schur Cholesky or the dense GEMMs | GPU holds 3 tiles; host RAM holds the rest | Schur Cholesky at 7λ: about 640 GB of PCIe traffic against 26 s of compute, so roughly balanced at 25 GB/s. Dense ZGEMM at 7λ: about 300 GB of traffic against 78 s of compute | none | 0.5 | a tiled potrf on one H200 with the factor in host RAM running below half of in-core speed | estimate |
| 5 | Ozaki-II ZGEMM/DGEMM emulation | none | 1.4× (GH200 DGEMM) to 4–5.6× (B200 ZGEMM) on the GEMM share | none: Newton directions only, the certifier stays fp64 | 0.5 | an emulated-GEMM iteration whose dual residual or step lengths differ from fp64 before gap 1e-8 | literature |
| 6 | fp32 Schur Cholesky with fp64 iterative refinement | none on Hopper; makes RTX PRO 6000 / L40S usable | 60× on L40S-class fp32 vs fp64 while the Schur condition is below about 1e7. That was 54 of 62 iterations at 0.5λ; condition reached 5e11 at the end | none | 0.4 | refinement needing more than 5 steps at any iteration with Schur condition below 1e7 | F1 measured the condition numbers |
| 7 | Aggregated constraints inside the completion IPM (MoE analogue) | Schur k × k: kilobytes | a sparse-solve-bound iteration; tightness of GCD-like constraint families, 0.3–2% at k = 100–300 | looser bound by design | 0.4 | an aggregated IPM at k = 300 more than 2% above the tight value at 2λ | not built |

### 1. Mirror symmetry

- **What it saves.** n³ becomes 2(n/2)³: 4× fewer flops in every GEMM and X/S
  factorization. The Schur matrix becomes (m/2)², 4× less memory, and its
  Cholesky 8× fewer flops. Units of X type halve. FFT products still apply:
  K applied to Q_e X_e is a full-grid convolution.
- **What it needs.** An odd number of design rows, so the source lies on the
  axis, and a mirror-averaged G, E_i and g. The existing even-cell ladder
  (1λ 3.8100940, 2λ 12.693391, ...) is a different instance family. The
  1.025λ value (4.2121) sits 10.6% above the 1λ value. The design grew by one
  row and column and the source moved half a cell; how the 10.6% splits
  between them is not measured. So the symmetric ladder has to be rebuilt,
  and re-anchored against Princeton's convention.
- **3D.** A source beside a slab, at mid-height and mid-width, has two mirror
  planes, a group of order 4. Four blocks of n/4 give 16× fewer flops and 4×
  less memory per unit.
- **Certifier.** No change. The certifier checks the expanded y on the full
  instance. A block certifier would be 4× faster, but sparse-ldos already
  proves 7λ in about 30 s.

### 2. Completion IPM in field coordinates

- **Mechanism.** Fukuda, Kojima, Murota and Nakata (SIOPT 2001) and Nakata et
  al. (Math. Prog. 2003) run the primal-dual IPM with X known only on a chordal
  pattern E′ and use the maximum-determinant completion X̂ in the search
  direction. X̂⁻¹ = L D Lᴴ has the sparsity of E′. Every product X̂ v is two
  sparse triangular solves. SDPA-C 7.3 (Yamashita and Nakata, 2015) solves
  max-cut with n = m = 12,000 in about 6,000 s, about 13× faster than SDPA.
  Its largest case, SpinGlass25 (n = 15,625), needed 48 GB.
- **Per iteration at 7λ (estimate).** The Schur build needs X̂ Uᴴ, X̂ Vᴴ, S⁻¹ Uᴴ
  and S⁻¹ Vᴴ, about 4N right-hand sides through two sparse factors:
  3e13 flops. The pattern part of X̂ dS S⁻¹ adds about 2e13. The Hadamard
  products stream in column blocks, about 10 GB of buffers. The dense Schur
  Cholesky, (2N)³/3 = 1.3e15 flops, is about 95% of the work. Today's dense
  iteration is about 2e16.
- **What blocks it.** (a) The primal drift in F3. (b) No library computes the
  max-determinant completion or the projected inverse for complex Hermitian
  supernodal factors. chompack does it for real ones, so this is our code
  (Rust/faer, or CuPy with cuDSS). (c) The Schur matrix is still dense m × m,
  which is why idea 1 matters.
- **3D.** The eliminated exterior couples the whole slab surface, about 1e5
  vector unknowns at 4λ × 4λ × 0.3λ. So the chordal extension has one dense
  clique of that size, 160 GB complex. The block is a Dirichlet-to-Neumann map
  and is likely H-matrix compressible, but that is untested.

### 3. Low-rank IPMs and second-order Burer–Monteiro: refuted here

- F1 shows the central path at 0.5λ runs through full-rank X. A method that
  keeps X = V Vᴴ of small rank leaves the central path, and the central path
  is what gets the IPM across the curvature gap.
- Chiu and Zhang (arXiv 2407.14013) keep the Newton system well-conditioned
  for low-rank optima and reach 1e-11 at n = 1,000. They assume strict
  complementarity and tangent-space injectivity: m ≥ n r* − r*(r*−1)/2 in the
  real case. With m ≈ 2n that allows r* ≤ 2. Our optimum has rank 3–5, and our
  complementarity is weak (S* gaps of 1e-7 to 1e-11).
- Loraine (Habibi, Kočvara, Stingl, OMS 2024) uses PCG with a low-rank
  preconditioner. Its regime is LMI size ≪ number of variables (814,726
  variables at size 1,276), the opposite of ours. On a tail of small
  eigenvalues it needed a larger rank estimate and a looser tolerance (1e-4).
- Riemannian trust region (ManiSDP) and Newton-CG on the factor still need
  about √κ CG steps per Newton step against our curvature gap
  (docs/inner-solve-prior-art.md). No paper reports second-order
  Burer–Monteiro convergence on a near-degenerate optimum.
- Matrix-free Schur products cost as much as the matrix. H v = 𝒜(X 𝒜*(v) W)
  costs n³ with dense X, or about 6N sparse solves in completion form. Building
  the whole Schur matrix costs about the same 4–6N solves. So PCG pays only if
  it converges in one or two steps, and F1's Schur condition numbers (1e4 to
  5e11) rule that out without a preconditioner nobody has.

### 4. Out-of-core tiles

The old note rejected NVMe and host-RAM streaming for the Burer–Monteiro
solver, because each G entry was reused only about 400 times per pass. Dense
IPM kernels reuse each entry about b times for tile size b. A tiled
right-looking Cholesky of the 7λ Schur matrix (157k, tiles of 16k) moves about
n³/(3b) words, about 640 GB. At 25 GB/s that takes 26 s, against 26 s of
compute on one H200. So the Schur matrix of idea 2 alone (197 GB) can live in
host RAM next to one GPU. CUDA managed memory ran 2.2× slower at 1.2×
oversubscription at 4λ. That was page faulting, not a tiled algorithm.
Confidence 0.5.

### 5–6. Precision tricks for the Newton system

- The certificate never sees the Newton system. A direction computed with
  emulated or lower-precision arithmetic changes the path. It cannot make an
  invalid bound valid, and the certifier still proves λ_min(F(y)) in fp64
  with a compensated residual.
- **Ozaki-II.** GH200 emulated DGEMM reaches 80.2 TFLOPS against 56.9–62.0
  native (arXiv 2504.08009). Emulated ZGEMM reaches 99–136 TFLOPS on GH200 and
  4.0–5.6× native on B200 (arXiv 2512.08321). B300 has about 1.2 TFLOPS of
  native fp64, so emulation is the only fp64 path there. cuBLAS's own fp64
  emulation lost at our skinny shapes on H100/A100 (docs/archive/gpu-performance-plan.md),
  so the gain needs square GEMMs.
- **fp32 Schur Cholesky with refinement.** On H100 fp32 non-tensor and fp64
  tensor peaks are both about 67 TFLOPS, so there is no gain there. On L40S or
  RTX PRO 6000 the fp64 rate is 1/64 of fp32. F1 shows the Schur condition
  number below 1e5 for 42 of 62 iterations, below 1e7 for 54, and above 1e8
  in the last 7. A
  hybrid that switches to an emulated-fp64 factor at condition 1e7 would run
  most iterations on a $1–2 per hour card. The 7λ symmetric Schur matrix
  (49 GB) fits the RTX PRO 6000's 96 GB.

### 7. What the MoE idea maps to

GCD is the MoE analogue. It activates a few generalized constraints, each a
learned combination of pixel multipliers, and reaches 0.3–2% of the tight
value with about 200 of them (docs/gcd-calibration.md). With ideas 1 and 2 the
per-pixel Schur matrix fits up to 10λ, so aggregation is needed only past
that, or in 3D. Two combinations are worth keeping:

- **Aggregated constraints in the completion IPM.** k constraints give a
  k × k Schur matrix. It is built as Dᵀ H D from the same streamed Hadamard
  blocks, so memory is a few GB at any 2D size. The open question is the
  basis. GCD grows it adaptively, and an IPM does not warm start, so the basis
  has to come from a cheap GCD run first.
- **GCD as the screening tier.** It runs at 7λ in 4.5 GB for $2–4. It tells
  the IPM where the bound sits, it is a validity cross-check, and it gives a
  certified fallback.

Rejected forms of the idea: piecewise-constant spatial clusters (+3.5% at
2,708 constraints; docs/gcd-calibration.md, `aref`) and tiles (worse at every
size).

## Tricks that do not transfer

- **Low-rank X in any form: refuted by F1.** This covers the low-rank IPM,
  low-rank plus μS⁻¹, Loraine and Zhang–Lavaei preconditioners, and matrix-free
  PCG.
- **Sketching IPMs.** Huang, Jiang, Song et al. (FOCS 2022, arXiv 2101.08208)
  is a complexity result with no implementation. Hutchinson or Nyström
  estimates of the Schur matrix still need one sparse solve per probe per
  constraint, so they cost more than the exact build.
- **Warm starts across L, multigrid on the multipliers.** The waste audit
  found that IPM start points other than the scale do not cut iterations, and
  smaller-L primals are not centered (docs/l1-ldos-route.md). No source shows
  a multigrid IPM for SDP.
- **Low-precision witnesses for the certificate.** As in the old note: the
  witness needs fp64-quality backward error. The certifier work since then
  (bisected shift, compensated residual, sparse-ldos) has made the certificate
  cheap: 13 s per attempt and 4.5 GB at 7λ in sparse-ldos, or 45–55 min dense.
  It is no longer the wall.
- **8-GPU dense distribution as the plan of record.** It works (cuSOLVERMp,
  SLATE; SDPARA factored Schur matrices with m = 2.33M on TSUBAME), but ideas
  1–3 make it unnecessary up to 10λ.

## Plan

Status 2026-11-03: steps 1–3 done overnight (scorecard above). Step 4 is
half done (afternoon, $3.12 of pods). `completion/` now has `--mirror`,
`--batch-solves` (level-batched block solves and batched clique step lengths)
and `--inplace-schur`. The mirror completion IPM certifies, R-free with no
correction, 1.6830279113634 (21 cells), 4.2121299641604 (41), 12.898994811 (81)
and **27.747845524 at 161 cells (4.025λ) on one H100 in 78 iterations and
19 minutes**. At 4λ on one H100, iterations 1–3: 39.9 s per iteration as
before, 13.9 s with mirror and batched solves, 11.1 s with every mode. The
7λ projection from the 4λ phases is 60–100 s per iteration, $4–10 per run
(estimate). The 7λ run waits for Ian. Low loss (Im χ 1e-4, ε 1e-12, X₀ 1e5)
certifies on the CPU: 1λ 4.5732850007 (the dense IPM's ε 2e-11 certificate is
2e-5 higher), 2λ 205.11629419 (dense 205.1162948), and the symmetric 81-cell
instance 217.95470913 with `--mirror`. At 4λ low loss (161 cells, mirror,
A10G, 72 iterations) the dual converged to gap 1.6e-5 at η ≈ 1170.47 but is
**not certified**: the sparse-ldos assembly error (5.4e-12) exceeds ε = 1e-12,
so the run needs ε of about 2e-11. Run list in HANDOFF, 2026-11-03. Each step names its falsifier. Steps 1 and 2 are independent.

1. **Symmetric ladder (builder, $0–3).** Build odd-cell instances at 1, 2 and
   3λ (41, 81, 121 cells), mirror-averaged. Certify each with sym_ipm.py on the
   CPU at 1λ–2λ, and on one H100 at 3λ. Falsifier: any certified reduced dual
   off the full solver's certificate by more than 1e-9 relative.
2. **Two-block GPU IPM (l1-route owner).** Generalize ldos_ipm_gpu.py's K
   products and Schur build to a list of blocks, as sym_ipm.py does. Measure 3λ
   seconds per iteration against the 2.1–2.5 s floor. Pass: at least 3× at 3λ
   and the same certified value. Then 4λ low loss and 5λ on one H200.
3. **Completion IPM on the CPU (new owner).** Field coordinates from
   builder/ldos_field.py, CHOLMOD for S, our own supernodal maxdet
   completion and projected products, X carried on E′ only. Gates: 0.5λ, 1λ
   and 2λ certified values within 1e-9 of the dense ones. Test the drift
   fixes first: refinement of the Schur solve, and X in P coordinates.
4. **Completion plus symmetry on one GPU.** Schur build from cuDSS or batched
   sparse solves, cuSOLVER potrf of the 49 GB Schur matrix. Run 7λ Im χ 1e-2
   first, with a GCD run on the same symmetric instance as the ceiling to beat
   (on the even-cell instance GCD certifies 50.855664). Falsifier: above 30 s
   per iteration on one H100.
5. **Later.** Ozaki ZGEMM, an fp32 Schur factor with refinement, out-of-core
   Schur tiles at 10λ, and the 3D field form with its surface block.

## Confidence

| Claim | Confidence | Falsifier | Outcome (2026-11-03) |
|---|---:|---|---|
| The HKM path runs through full-rank X, so low-rank IPMs cannot follow it | 0.85 | a 1λ or 2λ path with a 1e-6 trace tail at rank below n/10 before gap 1e-4 | held at 1λ (falsifier did not fire) |
| The symmetry reduction is exact and cuts per-iteration cost at least 3× at n ≥ 6,000 | 0.9 | step 1 or 2 of the plan | exact; cost cut 1.9× at 3λ, so the cost half failed |
| The chordal extension stays near 170 entries per row through 10λ | 0.9 (measured to 10λ) | a real field-form pattern whose CHOLMOD factor is more than 2× this synthetic one | held (1.70× at 4λ with leaf amalgamation) |
| The completion IPM certifies the dense value at 2λ | 0.5 | F3's falsifier | held; 4λ too |
| 7λ with symmetry and completion runs under 30 s per iteration on one H100 | 0.5 | plan step 4 | refuted by projection from 4λ: about 180 s |
| A first 3D slab fits one GPU with symmetry and completion | 0.3 | a measured 3D field-form pattern whose surface clique exceeds 50k per irrep | open; the 7λ miss lowers this to 0.2 |

## What happened to the 2026-11-02 list

- Blocked threaded certificate, compensated residual: done by the certifier
  agent. dense-ldos projects to 45–55 min at 7λ, and its proof slack is about
  1e-12 (HANDOFF, certslack).
- Kernel-table G: superseded. The solver uses exact FFT products of the
  Toeplitz part plus a low-rank remainder. The field-form certifier needs no G.
- PrecGD, device-resident Burer–Monteiro loop, LOBPCG: the low-rank solver
  stalls on the curvature gap for reasons none of these fix
  (docs/inner-solve-prior-art.md). PrecGD and LOBPCG were falsified.

## Sources

"Opened" means the abstract or text was read on 2026-11-03, by me or by a
literature subagent whose report is summarized here. "From memory" means not
re-read today.

Opened:

- Habibi, Kočvara, Stingl, "Loraine – an interior-point solver for low-rank
  semidefinite programming", Optim. Methods Softw. 39(6), 2024,
  doi 10.1080/10556788.2023.2250522; preprint hal-04076509.
- Chiu, Zhang, "Well-conditioned primal-dual interior-point method for
  accurate low-rank SDP", arXiv 2407.14013.
- Zhang, Lavaei, "Modified interior-point method for large-and-sparse
  low-rank SDPs", CDC 2017, arXiv 1703.10973; "Sparse SDPs with guaranteed
  near-linear time complexity via dualized clique tree conversion", Math.
  Prog. 2021, arXiv 1710.03475.
- Yamashita, Nakata, "Fast implementation for semidefinite programs with
  positive matrix completion", Optim. Methods Softw. 2015, arXiv 1310.6919.
- Andersen, Dahl, Vandenberghe, "Implementation of nonsymmetric
  interior-point methods for linear optimization over sparse matrix cones",
  Math. Prog. Comp. 2, 2010.
- Eltved, Dahl, Andersen, "On the robustness and scalability of semidefinite
  relaxation for optimal power flow problems", Optim. Eng. 2019,
  arXiv 1806.08620.
- Aguirre, Cifuentes, Guigues, Monteiro, Nascimento, Sujanani, "cuHALLaR",
  arXiv 2505.13719.
- Wang, Hu, "Solving low-rank SDPs via manifold optimization" (ManiSDP),
  arXiv 2303.01722.
- Ding, Udell, "On the simplicity and conditioning of low rank semidefinite
  programs", arXiv 2002.10673.
- Bellavia, Gondzio, Porcelli, "A relaxed interior point method for low-rank
  SDP problems with applications to matrix completion", arXiv 1909.06099
  (abstract only).
- Huang, Jiang, Song, Tao, Zhang, "Solving SDP faster: a robust IPM framework
  and efficient implementation", FOCS 2022, arXiv 2101.08208.
- Toh, "Solving large scale semidefinite programs via an iterative solver on
  the augmented systems", SIOPT 14, 2004 (abstract).
- Fujisawa et al., SDPARA at SC'12 (m > 1.48M); IPDPS 2014 (m = 2.33M) search
  result only.
- Ozaki, Uchino, Imamura, "Ozaki Scheme II", arXiv 2504.08009. Uchino, Ma,
  Imamura, Ozaki, Gutsche, Ozaki-II ZGEMM, arXiv 2512.08321. Schwarz et al.,
  cuBLAS emulated fp64, arXiv 2511.13778.
- NVIDIA product pages: H200 fp64 34/67 TFLOPS; HGX B200 296 TFLOPS per 8
  GPUs; HGX B300 10 TFLOPS per 8 GPUs.
- Chao, Amaolo, Molesky, Rodriguez, arXiv 2504.10469 (abstract); dolphindes
  docs (mirror and rotational symmetry in its polar solver).

From memory:

- Fukuda, Kojima, Murota, Nakata, "Exploiting sparsity in semidefinite
  programming via matrix completion I", SIOPT 11, 2001; Nakata et al., part II,
  Math. Prog. 95, 2003.
- Vandenberghe, Andersen, "Chordal graphs and semidefinite optimization",
  Found. Trends Optim. 2015 (the clique formula for the maxdet completion's
  inverse factor; verified numerically in completion_ipm.py's self-check).
- Gatermann, Parrilo, "Symmetry groups, semidefinite programs, and sums of
  squares", J. Pure Appl. Algebra 192, 2004; de Klerk, EJOR 201, 2010.
- Toh, Kojima, SIOPT 12, 2002 (conjugate residual on the Schur system).
- Haidar, Tomov, Dongarra, Higham, SC18; Carson, Higham, GMRES-IR (mixed
  precision refinement).
