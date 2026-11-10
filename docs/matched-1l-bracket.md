# A proved bracket on the 1λ low-loss relaxation, against Princeton's Fig. 2a

2026-11-05. On our reconstruction of the Fig. 2a setup at 1λ (Im χ 1e-4, 40 × 40 pixels), the
optimum of the per-pixel Shor relaxation lies in

**[4.5729808, 4.5733051]** (relative width 7e-5).

The upper end is the certified dual (`certify dense-ldos` and `sparse-ldos`, 4.5733051352, bundle
`ldos-L1-imchi4-princeton`). The lower end comes from an exactly feasible primal matrix, built and
proven PSD in binary64 by `research/bracket/primal_bracket.py`. Fig. 2a's 1λ point reads 4.33 to
4.39. The same check at 0.5λ gives [1.6530866, 1.6530915], against a figure reading of 1.66 to
1.69. That reading sits above the bracket, as an upper bound should.

## What this shows

Every valid upper bound on this SDP is at least 4.5729808. Fast GCD and dolphindes' GCD bound the
same per-pixel relaxation, or a looser one: their projector constraints are pixel-local, so they
span no more than the per-pixel set. Any GCD value on this instance must therefore be at least
4.5729808. dolphindes 759ef85 on our instance gives 4.5955, which is consistent.

So a value near 4.37 cannot be a valid bound for this instance and this relaxation. These open
explanations remain, and this work does not decide between them:

- **Instance difference.** The paper's figure script is not public. Our instance follows the
  paper's text and dolphindes' notebook settings: 40 cells per wavelength, χ = 5 + 1e-4 i, the
  source 8 cells (0.2λ) from the centre of the nearest design pixel, which is 7.5 cells
  (0.1875λ) from the design's left edge, on row Ny // 2 (the offset family), and
  0.5λ of vacuum margin and PML. `builder/check_agree.py` ties our builder's instance to the
  dolphindes-convention spec to 6e-15 at 1λ. A different source distance, pixel count or PML
  would move the value.
- **Figure reading.** The 4.33 to 4.39 range comes from raster measurements of the arXiv and
  journal figures (`docs/correctness-audit.md`), not from data.
- **A tighter relaxation.** If the figure used constraints beyond the per-pixel set, its
  optimum could legitimately sit below 4.5729808. The paper describes none.
- **An error in the figure.**

The bracket also bounds only the discrete instance. Grid refinement moves one fixed design by
2.7% between λ/40 and λ/320.

## Method

The primal is max ⟨F0, X⟩ subject to (K X)_jj = 0 for every pixel j, X_ss = 1 and X ⪰ 0, with
K = [χ⁻¹ I − G, −E] (`ipm/ldos_ipm.py`). Any X that meets these exactly gives a lower bound.

1. **Iterates.** `research/bracket/ipm_iterates.py` runs the CPU reference IPM
   (`ipm/ldos_ipm.py`, ε 2e-11, `--dstall 1e-8`, the certified run's settings) and saves X at
   each late iteration. It reaches the same dual as the certified run: 4.5733051353 here, against 4.5733051357 for the H100 gate run.
2. **Exact repair.** Y is the iterate made exactly Hermitian, with Y_ss = 1. The residual
   r_j = −(K Y)_jj is enclosed componentwise in binary64. Only K_js = −E_j touches row s, so the
   correction Δ_sj = −r_j / E_j satisfies every constraint exactly. Its size is bounded from the
   enclosure, and it is never formed. A numerical check confirmed the arithmetic at 0.5λ: after
   the repair the residual drops from 7e-13 to 1.8e-15 (`runs/…-L0p5-imchi4/repair_check.py`).
3. **PSD proof.** An exact power-of-two scaling puts diag(D Y D) in [0.5, 2]. A floating-point
   Cholesky of the real embedding of D Y D − ℓI − cI then proves D Y D ⪰ ℓI. Here ℓ is a power
   of two, and c is Rump's constant, doubled (BIT 46, 2006, "Verification of positive
   definiteness"). The proof needs ℓ above the 2-norm of the scaled arrow D Δ D.
4. **Objective.** ⟨F0, Y⟩ is enclosed with dot-product rounding. The correction moves it by at
   most 2 Σ |g_j| |Δ_sj| / (4 ρ_vac).

Iterates 62 to 64 pass at 1λ. Iterate 64 needs ℓ = 2⁻²⁷ against a correction of 2.3e-9, and its
lower end 4.5729808 sits 6.6e-5 relative below its own estimate 4.5732840. Later iterates sit
too close to the PSD boundary for the Cholesky test. The 0.5λ check sees the same pattern
(iterate 64 of 69).

## Runs

- `runs/20261105T0008Z-cpu-bracket-L1-imchi4`: 70 iterations, 334 s on 8 pod CPU threads.
  Bracket per iterate in `bracket.jsonl`. The X files were deleted after the check (41 MB each).
  `ipm_iterates.py` reproduces them.
- `runs/20261104T2355Z-desktop-bracket-L0p5-imchi4`: the 0.5λ test and the repair check.
