# G5b: what Princeton reports for their LDOS bounds

Source: Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints: towards
optimal and accelerated photonic inverse design", arXiv 2504.10469v1 (14 Apr
2025; Optics Express 34, 7337, 2026, per the 2026 tutorial). It is the only
LDOS bound computation in the two papers named. The companion paper
arXiv 2510.01128 (Virally, Chao, Amaolo, Rodriguez, Molesky, "Indexed singular
value bounds") mentions Purcell enhancement and the LDOS only as examples
(main.tex lines 95, 177, 353). It reports no LDOS bound values and no run
times for any LDOS case.

## Setup, common to every L (2504.10469)

| Item | Value | Where |
|---|---|---|
| Problem | Maximize the LDOS (Purcell) enhancement η of a 2D out-of-plane (TM) point dipole | Sec. III; Fig. 2 caption |
| Geometry | L × L square design region, dipole d = 0.2 λ from its side | Fig. 2a caption and inset |
| Material | χ = 5 + 1e-4 i, binary χ(r) ∈ {0, χ} | Fig. 2 caption; Sec. III |
| Grid | In-house FDFD, square grid, resolution λ/40, PML | Sec. III ("All Maxwell calculations…"); App. A.2, Fig. 5 |
| Unknowns | N = (40 L/λ)² design pixels; the largest system is "57600 × 57600" (L = 6 λ) | Sec. I; App. A.2 |
| Constraint type, "local dual" (the dashed bound) | Pixel-level, approximated by generalized constraint descent (GCD) with "up to 10 changing generalized constraints until the dual bound converged" | Fig. 2 caption; App. B.4, last paragraph |
| Constraint type, "global dual" | One constraint over the whole region | Sec. III |
| Formulation | Lagrange dual of the QCQP in a sparse change of variables p' = G0 p | App. A.1, A.2 |
| Dual solver | In-house; Newton-type ("second order") inner solves in GCD, dual derivatives from the constraint violations | App. A.1, B |
| Hardware | **Not reported** anywhere in the text, appendix or captions | — |
| Code | The GCD solver is public as dolphindes (MIT). The script that made Fig. 2a is not released. | — |

## Bound values at each L, read from Fig. 2a

Fig. 2a is a 5400 × 1800 px raster inside the PDF (`figures/scaling.pdf`).
I measured the black dashed "local dual bound" in pixels. The decades sit
420 px apart on the y-axis. On the x-axis, L = 1 is at 416 px with 303 px per
λ. Each value is the curve's vertex at that L, from the column traces on
either side.

| L / λ | Pixels N | Unknowns (complex) | Bound η (read) | Precision |
|---:|---:|---:|---:|---|
| 0.5 | 400 | 400 | 1.66 | ±0.03; the endpoint sits under a marker, so I extrapolated the straight log segment |
| 1 | 1,600 | 1,600 | 4.37 | ±0.03 (arXiv raster; the journal figure reads 4.33 to 4.36) |
| 1.5 | 3,600 | 3,600 | 42 | ±2 |
| 2 | 6,400 | 6,400 | 235 | ±10 |
| 2.5 | 10,000 | 10,000 | 575 | ±20 |
| 3 | 14,400 | 14,400 | 782 | ±15 |
| 4 | 25,600 | 25,600 | 1,300 | ±40 (left and right extrapolations 1,279 and 1,332) |
| 5 | 40,000 | 40,000 | 1,720 | ±60 (merges with the grey "~L" guide line) |
| 6 | 57,600 | 57,600 | 2,140 | ±80 |

## Run times

The paper states one time measurement. Fig. 5 in App. B.4
(`figures/gcd_timing.pdf`) covers **L = 4 λ** and is a vector figure, so its
markers decode exactly:

| Method | Constraints | Time (s) | Bound |
|---|---:|---:|---:|
| Naive sparse | 2 | 660 | 1,051.8 |
| Naive sparse | 4 | 734 | 1,048.0 |
| Naive sparse | 8 | 709 | 1,033.9 |
| Naive sparse | 16 | 796 | 996.5 |
| Naive sparse | 32 | 877 | 974.9 |
| Naive sparse | 64 | 1,493 | 967.4 |
| Naive sparse | 128 | 2,155 | 932.8 |
| Naive sparse | 256 | 4,918 | 920.8 |
| Naive sparse | 512 | 15,535 | 909.6 |
| Naive sparse | 1,024 | 42,411 | 877.2 |
| GCD | 10 (bound panel; the time marker sits at 2^4.25) | 3,751 | 863.9 |

- The text says GCD with ten constraints "achieve[s] a bound lower than the
  naive sparse method with 2^10 constraints in 8% of the time"
  (App. B.4): 3,751 / 42,411 = 8.8%. The caption says "five" constraints.
- The Fig. 5 bounds (864 to 1,052) do not match the Fig. 2a dashed value at
  L = 4 (about 1,300). The paper does not explain the difference. The
  timing study may use another normalization, resolution or iteration
  stopping rule. I record both.
- The paper gives **no run time for any other L**, no time for the Fig. 2a
  bounds themselves, and no hardware for any timing.

## What this means for a head-to-head

- Only L = 4 λ has a time: about 1 hour (3,751 s) for GCD on unknown hardware.
  The naive pixel-level route (1,024 constraints, still not per-pixel) took
  11.8 h.
- Their L = 4 bound is a GCD approximation of the pixel-level dual. GCD
  searches a ten-dimensional multiplier subspace, so its bound can only sit
  at or above the exact pixel-level Shor SDP that we solve. A tighter value
  from us at the same L would therefore be consistent with their numbers.
