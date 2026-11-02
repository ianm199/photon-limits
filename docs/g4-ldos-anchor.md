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
at η = 1.686. I record the published value as **1.67 ± 0.03** (Fig. 2a,
dashed curve, L/λ = 0.5). At L = 1 the curve reads 4.41 to 4.48.

## Reproduction

| Instance | Source distance | CSDP value η | Certified η |
|---|---|---:|---:|
| g4-ldos-L0p5-imchi4 | 8 cells (0.200 λ) to the nearest pixel center | 1.713406 | 1.714187 |
| g4-ldos-L0p5-dc9-imchi4 | 9 cells (0.225 λ) | 1.601940 | 1.602583 |
| paper, Fig. 2a | "d = 0.2 λ" | | 1.67 ± 0.03 |

The paper's value falls inside the bracket that the source-placement
ambiguity creates. On a λ/40 grid the dipole sits on a cell center. The
paper does not say whether d runs to the region's edge or to the nearest
pixel center. The two readings put the source 7.5 or 8 cells from the edge,
and a whole-cell shift moves the bound by 0.11. The paper's 1.67 sits between
our 8-cell and 9-cell values, about one-third of the way down from the
8-cell value.

The physics and the normalization match. A heuristic binary design (L-BFGS-B
topology optimization, then a 0.5 threshold) reaches η = 1.688 in the 8-cell
geometry. The paper's design markers at L = 0.5 read η ≈ 1.69. This also
settles the quantity: η is the total LDOS over vacuum, including the vacuum
term, so η = 1 + ρ_sca/ρ_vac.

## Loss sweep (L = 0.5 λ, d = 8 cells)

| Instance | χ | m | n | Nonzeros | R | CSDP η (wall) | Certified η | Best design η |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| g4-ldos-L0p5-imchi1 | 5 + 1e-1 i | 801 | 801 | 1,599,547 | 5.2e4 | 1.650084 (417 s) | 1.650116 | 1.6305 |
| g4-ldos-L0p5-imchi2 | 5 + 1e-2 i | 801 | 801 | 1,599,547 | 4.0e5 | 1.706284 (444 s) | 1.706552 | 1.6814 |
| g4-ldos-L0p5-imchi3 | 5 + 1e-3 i | 801 | 801 | 1,599,547 | 1.0e6 | 1.712749 (447 s) | 1.713422 | 1.6873 |
| g4-ldos-L0p5-imchi4 | 5 + 1e-4 i | 801 | 801 | 1,599,547 | 1.15e6 | 1.713406 (466 s) | 1.714187 | 1.6879 |

- **Solves.** Each one ran CSDP 6.1.1 on a c8a.4xlarge pod with 3 threads,
  five solves in parallel. Every one ended "Success: SDP solved" with a
  relative gap below 1e-8. Each `.dat-s` file is about 58 MB.
- **R.** R is the certification cost per unit of negative eigenvalue,
  κ / λ_min(F_ν). Certification costs 3e-5 at χ = 1e-1 and 7.8e-4 at
  χ = 1e-4.
- **Saturation.** R grows only 22x over three decades of loss. The
  normalization direction gets its positive definite part from radiation
  (Asym G0) as well as from material loss, and radiation does not vanish as
  Im χ → 0.
- **Theta.** The normalization constraint −Σⱼ (cos θ Im Cⱼ + sin θ Re Cⱼ) +
  κ X_ss = κ is equivalent to X_ss = 1. Its quadratic part is the embedding of
  Asym(e^{iθ} U). θ = −0.049 rad raises its smallest eigenvalue 56x at
  χ = 1e-4, from Im χ/|χ|² = 4e-6 to 2.25e-4.
- **The first build left θ at 0.** There R reached 1.1e9 at χ = 1e-4, and the
  same CSDP precision certified only to η = 2.446. Those superseded runs are
  `runs/20261102T015637Z-*` and carry a SUPERSEDED.txt note.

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
   paper's solver is in-house and unreleased.
4. Is L = 1 λ worth a reference solve? Fig. 2a reads η ≈ 4.4 there, which
   would pin down the source convention. That instance has n = m = 3201 and
   a file of about 0.9 GB, beyond CSDP in 30 minutes. I did not build it.
