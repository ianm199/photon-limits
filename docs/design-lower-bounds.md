# Verified lower bounds from the best designs

2026-11-05. Each best binary design from `docs/design-floors.md` now carries a verified
lower bound: an interval around its LDOS enhancement, proven in binary64 on the exact dense
instance its ceiling was certified on. A binary design is a rank-one feasible point of the
relaxation, so D_low is a lower bound on both the best design and the relaxation optimum of that
discrete instance. Together with the certified upper bound U, it gives a proved bracket.

| Size | Im χ | Verified lower bound D_low | Error bound | Certified upper bound U | Proved headroom U / D_low − 1 |
|---|---|---:|---:|---:|---:|
| 1λ | 1e-2 | 3.5508835443 | 8.6e-9 | 3.8100939958 | 7.30% |
| 1λ | 1e-4 | 3.8333194864 | 1.2e-8 | 4.5733051357 | 19.30% |
| 2λ | 1e-2 | 10.502796339 | 1.2e-6 | 12.693390765 | 20.86% |
| 2λ | 1e-4 | 24.365628924 | 2.5e-5 | 205.11629476 | 8.42× |
| 3λ | 1e-2 | 17.036266860 | 1.3e-5 | 20.694913 | 21.48% |
| 3λ | 1e-4 | 74.954210591 | 2.1e-3 | 687.16315599 | 9.17× |

Every D_low sits within its error bound of the score recorded in `docs/design-floors.md`. These
bound the discrete λ/40 instance (grid, PML, source placement), not the continuum problem; one
fixed design moves 2.7% between λ/40 and λ/320.

What this settles and what it does not:

- At Im χ 1e-2 the bracket is proved: no design on these instances beats its best found design by
  more than 7.3% (1λ) to 21.5% (3λ).
- At Im χ 1e-4 the 8–9× gap at 2λ and 3λ remains. A proved bracket does not say whether the
  ceiling is loose, the relaxation is loose, or the design search is weak. The next step is a
  bound-informed design baseline (Chao et al., "Bounds as blueprints").

## Method

`research/lowerbound/verify_design.py`. The design value on the dense instance is
η = 1 − (scale / 2) Re(g_src · (d ∘ E)) / ρ_vac, with A E = E_i, A = I − G diag(d) and
d = χ · mask, exactly the form `builder/ldos_score.py` and the certifier use.

1. Solve A Ê = E_i in binary64.
2. Enclose the residual r = E_i − A Ê componentwise. The enclosure includes the rounding in
   forming A and the rounding of the residual's own dot products, using γ_k allowances doubled
   for complex arithmetic.
3. Take R ≈ A⁻¹ and bound δ ≥ ‖I − R A‖_F. The bound counts the computed product, its rounding
   (2γ_{N+2} ‖R‖_F ‖A‖_F) and the rounding in forming A. When δ < 1,
   ‖E − Ê‖₂ ≤ ‖R‖_F ‖r‖₂ / (1 − δ).
4. Enclose η through ‖g_src ∘ d‖₂ and the dot product's rounding.

Every computed norm is inflated to cover its own summation error. δ ranged from 1e-9 (1λ) to
2.9e-6 (3λ low loss). The stored G, E_i and g_src files match the certified specs bitwise
(`ipm/specs/ldos-L{1,2,3}-imchi{2,4}*.json`). As for the certifier, errors in building G and E_i
are outside the bound.

1λ and 2λ ran on the desktop with numpy (0.3–13.5 s). 3λ ran on an H100 with CuPy (4–8 s),
whose fp64 GEMMs satisfy the same γ_k bounds.

Runs: `runs/20261104T2341Z-desktop-lowerbound` (1λ, 2λ),
`runs/20261105T0008Z-H100-lowerbound-L3` (3λ).
