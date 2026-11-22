# Scaling 2D photonic limits

Working draft, started 2026-11-21. Written fresh on the seven-part spine agreed that day.
Every claim is a row of `paper/claims.md` (tags like [B3] point there), and every number comes
from `paper/data/`. Marks in square brackets are for us and come out before anyone else reads
this.

Authors: [to fill]

## Abstract

Computed bounds tell a designer how well any photonic structure in a given region can
perform. The field's own 2026 tutorial names their cost as the first obstacle to routine use,
and published solves that keep one constraint per pixel stop near ten thousand unknowns. We
report progress on that obstacle in two dimensions. A sparse interior-point solver on one GPU
computes the per-pixel bound for a 78,961-pixel region in 67 minutes for $4.47, and its solve
time grows as the pixel count to the power 1.4 to 1.6 over the sizes we ran. A cheaper
few-constraint method reaches 160,000 pixels at the loss level of the published benchmark.
Each bound comes with a proof that a separate program checks. We give the measured cost of
every run from 2 to 10 wavelengths, the projected cost of the next sizes on the same code, and
the point where the growth law bends. Starting a design search from the bound's own solution
gives binary designs at 52% to 88% of the bound, which shows the bounds are close to
achievable at these sizes. We state what remains open.

## 1. The problem the field has named

*Point of the section: the reader should finish it knowing what a bound is, why it matters,
and that the field itself says cost is what stands in the way.*

Design software now shapes photonic structures with thousands to billions of free
parameters. It finds good structures and gives no statement about what it missed. A
performance bound supplies that statement: a number that no structure in the design region
can exceed. Miller and Monticone open their 2026 tutorial on the subject with the case for
it [A1]:

> "…we argue that, to fully harness the vast opportunities offered by such high-dimensional
> design spaces, it is critical to establish, a priori, the fundamental bounds and limits on
> what is achievable."

For a region divided into pixels that each hold material or nothing, the strongest general
bounds come from a convex relaxation of the design problem, solved as a semidefinite program
[refs: Angeris et al.; Kuang and Miller; Molesky et al.; Gertler et al.]. The tutorial
describes where this could lead, software that returns "an unsurpassable limit" for any
stated design problem, and then what prevents it [A1]:

> "Three open challenges stand between this vision and routine practice. First, scale: SDP
> relaxations remain expensive, and the sparsity exploited in Ref. [296] is one step among
> many needed to reach industrial-scale design problems."

The cost has a known shape. For N degrees of freedom, "the computational runtime of standard
SDP solver scales as N^3.5 or N^4, which inhibits application at large scale" [A2]. This paper
is about that first challenge, in two dimensions.

## 2. Where published work stops, and why

*Point: each group hit a specific wall. Naming the walls sets up Section 3.*

**Table 1.** Computed bounds from this relaxation, by group. [Every row must be re-checked
against the paper; status of each read is in the ledger, A4 to A9.]

| Group | Largest case | Method | The wall |
|---|---|---|---|
| Stanford 2022 [A4] | 400 design pixels | Full relaxation, first-order solver | Accuracy: the reported bound is a solve stopped at its default tolerance [HOLD until the authors have seen this] |
| DTU 2024 [A5] | 1,849 design variables | Full relaxation, commercial interior point | Size: dense interior-point cost |
| Yale 2025 [A6] | 8,400 unknowns, a lens 100 λ by 0.06 λ | Sparse decomposition, interior point | Shape: the decomposition needs one long, thin dimension |
| Princeton 2025 [A7] | 6 λ square, 57,600 pixels | About ten combined constraints | Tightness is traded for size; CPU code |
| Berkeley 2026 [A8] | 2D slices of four devices | Per-pixel relaxation, chordal interior point | Used to seed designs; no value is reported as a bound |

Three walls recur. Dense interior-point methods run out of time and memory near a few
thousand unknowns. Sparse methods reach far larger problems when the region is thin, and the
Yale group states the open case directly: "When will such a method be viable on large
two-dimensional 'square' design regions, or on three-dimensional design regions?" [A3].
Few-constraint methods reach large squares by giving up an unknown amount of tightness. A
fourth issue runs under all of them: none of these papers describes a check that the number
it reports is a valid bound [A10].

## 3. What we changed, one wall at a time

*Point: four changes, each aimed at one wall. Methods detail goes to Section 8.*

1. **The square region.** We keep one multiplier per pixel and exploit the sparsity of the
   grid operator on a square, with the one dense block that remains factored on a GPU and, at
   the largest size, streamed from host memory.
2. **GPUs.** All three solvers run on one rented GPU. We found no published bound of this
   kind computed on one [A10].
3. **A cost dial.** The few-constraint method of the Princeton group, rebuilt for a GPU with
   hundreds of constraints where the published runs used about ten.
4. **Proofs.** A separate program proves every reported bound in bounded arithmetic, so a
   fast solver in floating point can be used without being trusted. A second, independent
   checker repeats the proof for the headline values [B15].

## 4. How far that gets

*Point: the results, with their status. Figure 2 is the tight ladder; Figure 3 is the
benchmark's loss level with the published readings.*

- **One multiplier per pixel at every size from 0.5 to 7 λ** on the axis family at
  Im χ = 1e-2: 1.6830, 4.2121, 12.899, 20.760, 27.748, 33.264, 38.429 and 43.083, each with a
  proof [B1]. The 7 λ case is 78,961 pixels and is also proven with two checkers at
  43.623 [B3].
- **A 10 λ square, 160,000 pixels,** with the few-constraint method: 56.403 at Im χ = 1e-2,
  with two checkers, and 3,376.67 at the benchmark's Im χ = 1e-4 [B6]. That is 2.8 times the pixels of the
  published 6 λ case, on the same problem, grid and loss. [HOLD: the emitter-distance
  convention is unconfirmed with the authors.]
- **The benchmark's loss level, 0.5 to 10 λ** [B7, B8]: tight to 3 λ, few-constraint above.
- **What the cheap method gives up:** within 1.4% of the tight bound at the four sizes where
  both exist, with the gap growing with size [B9].
- **What the proof step changed** [B11], and the grid study [B12].

## 5. What it costs, and what going further costs

*Point: the paper's central figure. Cost of one proven bound against region size, measured,
priced, and hypothetical.*

**Figure 4** (from `paper/data/costs.json`): seventeen measured runs from 2 to 10 λ [B10],
two sizes priced on existing code [C1, C2], and hypothetical costs beyond [C3, C4].

- Measured: the tight method costs $0.13 at 2 λ, $4.47 at 7 λ and about $24 at 10 λ. The
  few-constraint method costs $0.24 to $5.16 from 3 to 10 λ at Im χ = 1e-2 and $0.67 to $9.43
  at Im χ = 1e-4.
- Over 2 to 10 λ the tight solve grows as the pixel count to the power 1.4 to 1.6 [B5],
  against the 3.5 to 4 quoted for standard solvers [A2]. Doubling the pixels costs about
  three times more.
- On existing code the few-constraint method is priced at $35 to $56 at 20 λ, and the tight
  method at $110 to $175 at 14 λ, the largest size that fits one GPU. Neither was run.
- The growth law bends. The tight solver carries one dense matrix with two rows per pixel,
  and its factorization grows as the cube of the pixel count. It is 15% of an iteration at
  10 λ. With code for several GPUs the same model gives about $600 at 20 λ, $5,000 at 30 λ and
  $20,000 at 40 λ [C3].

## 6. Are the bounds close to achievable?

*Point: a bound far above every known design is of little use. Designs found from the bound
itself show how close it is.*

At the benchmark's loss level, binary designs found by starting from the bound's dual
solution reach 56%, 88%, 85%, 76%, 70%, 66% and 52% of the bound at 2, 3, 4, 5, 6, 7 and
10 λ [B13]. The same search from a blank start reaches 26% to 47% [B14]. Before this the best
binary designs we had stood at 11% to 12%. **Figure 5:** bound and design against size, with
two design images.

This connects to the tutorial's second challenge, tightness: at 3 and 4 λ the relaxation is
within about 15% of a real design. At 2 λ it is within a factor of 1.8, and which side is
short is not known.

## 7. What remains open

*Point: tie each open item back to the tutorial's three challenges.*

- **Scale.** Past about 14 λ the tight method needs code for several GPUs, and past about
  20 λ its cubic term dominates. A different treatment of the dense block is the research
  question. Three dimensions are out of reach of these solvers.
- **Tightness.** The 2 λ gap. How loose the few-constraint bound becomes past 10 λ.
- **Trust at low loss.** The proof needs higher-precision arithmetic past about 10 λ at
  Im χ = 1e-4, and no second checker exists past 7 λ.
- **Scope.** One emitter problem and one small mode converter.

## 8. Methods

[From `docs/paper-methods-sources-2026-11-11.md`: discrete model, relaxation and dual, the
three solvers, the certifier and second checker, proof bundles, the design search, hardware
and prices.]

## Figures

1. The problem: emitter beside the square.
2. Tight bounds from 2 to 10 λ with the best designs (axis family).
3. The benchmark's loss level: bounds to 10 λ, published readings, designs.
4. Cost of one proven bound against size: measured, priced, hypothetical. Central figure.
5. Designs against the bound, with two design images.
6. Solvers and proof step.
7. Grid refinement.

## Code and data

A release repository holds the solvers, the checkers and one proof bundle per reported
number. [Working name `photonic-bounds`, local only as of 2026-11-21.]
