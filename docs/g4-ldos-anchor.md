# G4: the low-loss LDOS family and its published anchor

## Anchor choice

The anchor is Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints"
(arXiv 2504.10469), Fig. 2a, at the smallest design size L = 0.5 λ. That
point uses χ = 5 + 1e-4 i, a point dipole d = 0.2 λ from the side of an L × L
square, out-of-plane (TM) polarization, and FDFD at λ/40. The bound is the
pixel-level "local dual" of the QCQP in its Appendix A. L = 0.5 λ gives 400
design pixels, so the real SDP block is 801 × 801, the same size as G1.

I passed over Chao et al. 2209.08668. Its finite-size bounds (Fig. 2) use a
lossless χ = 4, with loss entering only through the source bandwidth Q_src.
Its lossy case (χ = 5 + 1i) is a semi-analytic half-space bound with no grid.

Neither paper tabulates its bounds. The figure in 2504.10469 is a raster
image inside the PDF, so I read it by pixel measurement. In panel (a), the
decades sit 420 px apart and L = 1 sits at x = 416 px with 303 px per λ. The
dashed bound leaves the L = 0.5 marker at L = 0.571 and runs straight in log
scale to L = 1. A fit over 20 points along that segment extrapolates to
**η = 1.66 at L = 0.5**. The marker that covers the endpoint has its centroid
at η = 1.686, which the overlapping markers bias upward. I record the published value as **1.67 ± 0.03** (Fig. 2a,
dashed curve, L/λ = 0.5). At L = 1 the curve reads 4.41 to 4.48.

## Correction (2026-11-02)

The first version of this page overstated every η. The objective in
`ldos.py` dropped the source amplitude `scale` from ρ_sca but kept it in
ρ_vac. A direct FDFD solve of a random binary design exposed it: η = 1.1934
from the solve against 1.2112 from the code, with scale = 0.9155. The files
were correct. Only the physical scale was wrong, so the `.dat-s` hashes and
the CSDP duals stand. The metadata now carries `sense.scale = scale`, and η
is 1 + scale · cᵀy. I re-certified every run with the new metadata and
rewrote my ledger lines.

## Reproduction

| Instance | Source distance | CSDP η | Certified η |
|---|---|---:|---:|
| g4-ldos-L0p5-imchi4 | 8 cells (0.200 λ) to the nearest pixel center | 1.653091 | 1.653806 |
| g4-ldos-L0p5-dc9-imchi4 | 9 cells (0.225 λ) | 1.582147 | 1.582769 |
| paper, Fig. 2a | "d = 0.2 λ" | | 1.67 ± 0.03 (extrapolated dashed line 1.663) |

Our 8-cell bound, 1.6538, is 0.6% below the dashed line's extrapolated
value of 1.663. That is inside the reading precision. The direction is also
the expected one: the paper's local dual comes from GCD with ten rotating
constraints, so it can only sit at or above the exact pixel-level dual that
our Shor SDP computes. The 9-cell source gives 1.583, so the paper evidently
uses the nearer convention.

Our best heuristic binary design reaches η = 1.6298, 1.5% below our bound.
In the paper, the designs at L = 0.5 sit on the bound line, at about 1.66.

## Loss sweep (L = 0.5 λ, d = 8 cells)

| Instance | χ | m | n | Nonzeros | R | CSDP η (wall) | Certified η | Best design η |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| g4-ldos-L0p5-imchi1 | 5 + 1e-1 i | 801 | 801 | 1,599,547 | 5.2e4 | 1.595123 (417 s) | 1.595152 | 1.5772 |
| g4-ldos-L0p5-imchi2 | 5 + 1e-2 i | 801 | 801 | 1,599,547 | 4.0e5 | 1.646572 (444 s) | 1.646817 | 1.6237 |
| g4-ldos-L0p5-imchi3 | 5 + 1e-3 i | 801 | 801 | 1,599,547 | 1.0e6 | 1.652490 (447 s) | 1.653106 | 1.6292 |
| g4-ldos-L0p5-imchi4 | 5 + 1e-4 i | 801 | 801 | 1,599,547 | 1.15e6 | 1.653091 (466 s) | 1.653806 | 1.6298 |

- **Solves.** Each one ran CSDP 6.1.1 on a c8a.4xlarge pod with 3 threads,
  five solves in parallel. Every one ended "Success: SDP solved" with a
  relative gap below 1e-8. Each `.dat-s` file is about 58 MB.
- **R.** R = κ / λ_min(F_ν) is the certification cost per unit of negative
  eigenvalue in cᵀy units. The certifier adds 3e-5 to η at χ = 1e-1 and
  7e-4 at χ = 1e-4.
- **Saturation.** R grows only 22x over three decades of loss. The
  normalization direction gets its positive definite part from radiation
  (Asym G0) as well as from material loss.
- **Theta.** The normalization constraint −Σⱼ (cos θ Im Cⱼ + sin θ Re Cⱼ) +
  κ X_ss = κ is equivalent to X_ss = 1, and its quadratic part is
  Asym(e^{iθ} U). θ = −0.049 rad raises its smallest eigenvalue 56x at
  χ = 1e-4.
- **The first build left θ at 0.** There R reached 1.1e9 at χ = 1e-4. Those
  superseded runs are `runs/20261102T015637Z-*` and carry a SUPERSEDED.txt
  note.

## Open questions for a bounds expert

1. Is d measured to the region's edge or to the nearest pixel center? The
   bound moves by 0.11 per cell, so a third decimal on the anchor needs this
   answer.
2. Is the 2504.10469 local dual (GCD with ten rotating constraints) converged
   to the full pixel-level dual at L = 0.5? If it is, it should equal our
   Shor SDP value for the same geometry, and GCD can only sit above it.
3. Which FDFD details matter? We used a 5-point Laplacian, polynomial
   order-3 SC-PML with R = 1e-8, and 20 vacuum plus 20 PML cells. G0 and
   ρ_vac move by 1.5e-6 relative with 40 vacuum and 30 PML cells. The
   paper's solver is in-house. Its GCD code is public as dolphindes, but the
   script for Fig. 2a is not.
4. Is L = 1 λ worth a reference solve? Fig. 2a reads η ≈ 4.37 ± 0.03 there
   (the journal figure reads 4.33 to 4.36). That is below our certified 4.5733,
   so the point cannot pin down the source convention. That instance has
   n = m = 3201 and a file of about 0.9 GB, beyond CSDP in 30 minutes. I did
   not build it.
