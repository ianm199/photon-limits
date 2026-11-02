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
