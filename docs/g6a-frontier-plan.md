# G6a: a certified LDOS bound past Princeton's size, tonight

Ian asked on 2026-11-02 to push past the published frontier tonight. G5b stops at
L = 3λ (about 14,400 pixels). Princeton's largest tight 2D case is 57,600 unknowns
(arXiv 2504.10469). G6a targets the same LDOS family at L = 6.5λ and 7λ
(67,600 and 78,400 pixels at λ/40).

## Why the existing path stops

SDPA files grow with the square of the pixel count. At 6λ a G4-style file would be
about 1.2 TB. cuLoRADS and the file-reading certifier cannot run there.

## The path

1. **Solve: solver-rs, matrix-free.** Extend the FFT Green's-function operator from the
   g1 family to the G4 LDOS family: same χ, source convention (8 cells), λ/40, and the
   corrected η scale. Validate it against the G4 L = 0.5λ file (A(UVᵀ) and S(w)V to
   about 1e-12), then against the G5b files at 1λ, 2λ and 3λ. Then solve at 6.5λ and 7λ
   on a GPU pod (L4, or L40S if G3 says it is faster). Output: y (f64), the run trace and
   the final rank.
2. **Certify: a new dense in-memory mode in certifier/.** The mode reads the problem
   spec (JSON: geometry, χ, grid, source, normalization, the identity direction) and a
   dense complex Green's matrix G written by the builder in a raw binary format with a
   sha256. It assembles F(y) as a complex Hermitian matrix of size about n_px + 1,
   without the real embedding, and proves positive semidefiniteness with the same
   verified-residual Cholesky argument. It applies the identity-direction correction
   and reports the certified bound.
   - Memory: at 7λ, G is 78,400² complex, about 98 GB. F(y) and its factor are about
     98 GB each. Use an r7a.24xlarge (768 GB) or similar memory-heavy CPU pod.
   - Time: complex Cholesky is about (4/3)n³ ≈ 6e14 real flops, plus the verified
     residual of similar cost. Minutes to tens of minutes on 96 cores.
   - Independence: the certifier assembles F(y) from G by its own code, written from
     the formulation spec. It never imports builder or solver code. The certifier must
     reproduce the existing file-based certificate on G4 (L = 0.5λ) and on G5b (1λ to
     3λ) before it certifies anything new.
3. **G matrices: builder.** Write the dense G for each L as raw binary with a sha256,
   generated on the certifying pod, never on the desktop. Also write the spec JSON.
   Cross-check a sample of entries against an independent FDFD solve.

## Pass condition

A certified bound at 6.5λ or 7λ, consistent with the trend from 0.5λ to 3λ, above every
known design at that size, and stable under one coarser grid (λ/30) as a resolution
check. Report time to certify within 1e-3, and dollars.

## Falsifiers

- The solver-rs LDOS operator does not match the files: stop and fix before scaling.
- The dense certifier fails to reproduce the file-based certificates: stop.
- The solver stalls at large L, with δ not falling below about 1e-6 after polish:
  record where, and report the largest L that certifies.
- Memory or time exceeds a 768 GB pod: report the largest L that fits.

## Budget

About $60 of the $200 cap for G6a in total. Every pod gets a TTL and is torn down
after each session.

## Builder measurements: R as L grows (2026-11-02)

R is the certification cost: the certifier adds about R × |negative eigenvalue of
F(y)| to the bound. All rows use the dense Green's-function form (G4 style) at
χ = 5 + Im χ · i, λ/40, with the 8-cell source. "θ tuned" is the rotated
normalization direction; `builder/r_scan.py` measures it from the complex
Hermitian form, which bounds the file's R from above.

| L / λ | Pixels | θ tuned, Im χ = 1e-4 | R | θ tuned, Im χ = 1e-2 | R | Trace bound R, Im χ = 1e-4 | Trace bound R, Im χ = 1e-2 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 400 | −0.05 | 1.25e6 | −0.05 | 4.9e5 | 1.2e13 | 1.2e9 |
| 1 | 1,600 | 0 | 6.6e9 | 0 | 4.2e6 | 3.3e13 | 3.3e9 |
| 2 | 6,400 | 0 | 3.7e10 | 0 | 1.1e7 | 7.8e13 | 7.8e9 |
| 3 | 14,400 | see log | | | | 1.3e14 | 1.3e10 |
| 7 (extrapolated) | 78,400 | 0 | about 1.5e11 | 0 | about 4e7 | 3.2e14 | 3.2e10 |

- **θ tuned is the best direction found at every L.** The trace bound in the
  table is the one passivity gives with no extra solve. The global
  absorption constraint gives (Im χ/|χ|²)‖P‖² + Pᴴ Asym(G) P = Im(E_iᴴ P), so
  tr X ≤ 1 + (‖E_i‖ |χ|²/Im χ)². It is 10³ to 10⁷ worse than θ tuned. A
  G1-style auxiliary SDP could only lower it to the true maximum of tr X, which
  is the same order. At L ≥ 1 that SDP is also too large for CSDP.
- **Why the θ trick stops working above 0.5 λ.** At θ = 0 the smallest
  eigenvalue of the (P, P) block is exactly Im χ/|χ|²: 4.0000e-6 at
  Im χ = 1e-4 for every L. Asym(G) has a large null space, the non-radiating
  polarization patterns, and only material absorption penalizes them. Any
  rotation θ ≠ 0 brings in Sym(U) = Re(1/χ) − Sym(G). Above 0.5 λ, Sym(U) is
  indefinite on that null space, so the smallest eigenvalue goes negative.
  Per-pixel phases do no better. Gradient ascent on λ_min over 1,600 pixel
  phases at L = 1 never rose above 4.0e-6, and every step took it negative.
- **No physics argument bounds the excitation more tightly, within this
  constraint set.** Every bound on ‖P‖ or tr X that combines the pixel
  conservation laws runs through the same smallest eigenvalue, so it scales
  as |χ|²/Im χ. A tighter lever needs new physics in the relaxation, for
  example constraints that penalize non-radiating content directly, or a
  material with more loss.
- **Consequence for G6a at Im χ = 1e-4.** Certifying within 1e-3 at 7 λ
  needs |λ_min(F(y))| ≲ 1e-3/R ≈ 7e-15. That is below what an fp64 residual
  check can prove for n ≈ 1.6e5. G6a at Im χ = 1e-4 is not certifiable with
  this formulation. At Im χ = 1e-2, R is about 4e7, and the slack budget is
  about 2.5e-11, which is hard but within fp64 reach. My recommendation:
  run G6a at Im χ = 1e-2 (or 1e-1), or first add a relaxation constraint
  that controls non-radiating polarization.
