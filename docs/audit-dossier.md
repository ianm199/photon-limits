# Audit dossier: certified photonic performance bounds

Snapshot: repo `.` at HEAD `1921f31` (2026-11-04), covering work from 2026-11-01 to 2026-11-04. All paths are relative to that directory unless stated.

This dossier is written for an independent auditor. Its job is to make every claim checkable: what the project computed, how, why the numbers are proofs, what they rest on, and where they are weakest. Six sections were drafted independently by agents reading the repo, then assembled. Each section ends with an "Audit flags" list of specific places to attack, with file paths and suggested tests.

Treat the repo's own prose (docs, comments, commit messages, this dossier) as claims to verify, not as evidence. Agents wrote nearly all of it, and several earlier diagnoses in it were later refuted (Part 6 lists them). The evidence is the code, the certificate JSON files, the instance files and the external sources.

## What the project claims

The project computes certified upper bounds ("ceilings") on how well any device design can perform, for two published 2D nanophotonics problems:

- **The LDOS emitter** from Chao, Amaolo, Molesky and Rodriguez (Princeton, arXiv 2504.10469; Optics Express 34(5) 7337, 2026). A dipole sits next to an L × L design square of pixels, each either material (χ = 5 + i·Im χ) or vacuum. The figure of merit is the emission-rate (LDOS) enhancement η. The ceiling holds for every pixel pattern.
- **The mode converter** from Angeris, Diamandis, Vučković and Boyd (Stanford, arXiv 2204.05243, code PhysicalBounds.jl). This line is parked as of 2026-11-04.

Each ceiling is the value of a dual-feasible point of a semidefinite (Shor) relaxation of the design problem's quadratically constrained program. Solvers produce the dual points: GPU interior-point methods, a chordal "completion" interior-point method, and a GPU rewrite of Princeton's few-constraint method (GCD). Solvers are untrusted. A separate Rust certifier (`certifier/`) proves each bound with rigorous floating-point error accounting, including a double-double witness added on 2026-11-03. A second checker in Python (`verify2/`) re-proves a subset.

## The trust chain, and what each link needs

| Link | What it guarantees | What it cannot catch | Where audited |
|---|---|---|---|
| Physics model (`builder/`) | The discrete FDFD model of the stated problem | Nothing downstream re-checks the physics | Part 1 |
| Relaxation (QCQP → SDP) | Every real design maps to a feasible SDP point, so dual bound ≥ design value | A wrong sign, factor or normalization in the formulation | Parts 1, 2 |
| Solvers (`ipm/`, `completion/`, `gcd/`) | Nothing; they only propose duals | Not needed for validity; they affect tightness and cost | Part 3 |
| Certifier (`certifier/`) | λ_min / inertia proof for F(y) with rounding errors bounded, so the reported number upper-bounds the SDP of the given instance | Errors in the instance itself, or in its own error models | Part 2 |
| verify2 (`verify2/`) | Independent re-proof where it can load the case | Shared assumptions with the certifier; corrected duals; dense-ldos | Part 2 |
| Bundles (`bundles/`) | Byte-level reproducibility of a claim | Claims with deleted inputs | Parts 2, 4, 6 |

## Headline claims and how strong each is

| Claim | Value(s) | Strength | Main weakness | Parts |
|---|---|---|---|---|
| Full per-pixel LDOS upper bounds, Im χ 1e-2 | 0.5λ 1.6466, 1λ 3.8101, 2λ 12.693, 2.5λ 16.919, 3λ 20.695, 4λ 27.602; 7λ 43.623 (281 cells, axis family, 2026-11-04 evening); candidate 43.083 at ε 1e-10 (2026-11-05, unmerged certifier branch) | Strong at 0.5–1λ (two checkers, cross-mode); medium at 2–7λ | Verified upper bounds only. Solved with ε 1e-8 to 2e-8; the primal estimates sit 0.43–1.15% lower, but those iterates are infeasible (pinf up to 4.8e-5), so the gap is an estimate, not a proved bracket. 3λ, 2.5λ and 7λ not re-checked by verify2 | 3, 4 |
| Low-loss LDOS bounds, Im χ 1e-4 | 1λ 4.5733, 2λ 205.12, 3λ 687.16; candidate 4λ 1172.69 (161 cells, axis, ε 3e-11, unmerged certifier branch) | Medium | One checker; the 3λ solve stalled; "likely true value" brackets use infeasible primal points | 3, 4 |
| Largest bounds, Princeton's method plus our checker | 7λ 43.69 (78,400 px), 10λ 56.40 (160,000 px) | 7λ medium; **10λ weakest on the page** | 10λ certified only through a 1.01% correction, by one checker, after two certifier changes reviewed only by AI agents, with no bundle and an untracked run directory | 2, 4 |
| Princeton's published ceilings are 10–19% looser at 2–3λ, and our 1λ estimates disagree with their Fig. 2a point (~4.37) | — | Weak to medium | Rests on raster readings of Fig. 2a; the figure's code was never released; readings disagree across docs. Our 4.5733 is an upper bound, so it cannot by itself show 4.37 is invalid: that needs a rigorously feasible primal above 4.37 on the exact instance (`docs/matched-1l-bracket.md`, planned) | 1, 4, 5 |
| Stanford's code has a factor-of-2 error; corrected bound 0.9786, 0.9771 with phase constraint | — | Medium | The project's own derivation, unconfirmed by the authors; the certificates are not R-free; it bounds a weighted purity, not plain mode-2 power | 1, 4, 5 |
| Mode-converter ceilings past 400 px | — | Conditional | Hold only for designs under a transmission floor and stored-energy cap; parked | 1, 4 |
| Fast GCD's 4λ upper bound is 0.046% above the full per-pixel upper bound | — | Supported as stated | Compares two upper bounds; says nothing about distance to the relaxation optimum, since the 4λ primal estimate is infeasible | 3 |

## Corrections after the independent review (2026-11-04)

An independent review of snapshot 27cbd17 (`docs/independent-audit-review.html`) found the computed
upper bounds sound and several interpretations overstated. Labels from now on: **verified upper
bound** (a certified dual), **estimated primal value** (an IPM iterate, possibly infeasible),
**verified lower bound** (a design or primal point with a rigorous error bound). "Within x%" and
"optimal" need a verified lower bound and a verified upper bound on the same instance.

- **Withdrawn:** "4.5733 is the certified optimum, so Princeton's 4.37 is invalid." A certificate
  proves an upper bound; a smaller valid upper bound is possible. Planned: `docs/matched-1l-bracket.md`.
- **Withdrawn:** "No purity ceiling below 1" for the mode converter. A recession direction makes
  every dual slack singular, but a singular slack can still prove a nontrivial ceiling (the
  review's 3 × 3 counterexample has unbounded trace and ceiling ½). Also withdrawn: "no
  law-of-physics constraint can bound the 1λ purity problem"; large observed stored energy does
  not prove an unbounded sequence.
- **Conditional:** the Stanford-reproduction bounds 0.97864 and 0.97707 (bundles modeconv-60x96,
  -60x96-phase) report `r_free: false` and `trace_bound.status: "not checked"`. They bound the
  trace-capped problem until the cap is proved redundant.
- **Relabeled:** every "above the relaxation value" and "bracket" percentage built on an infeasible
  primal iterate is an estimate. Design-value lower bounds: `docs/design-lower-bounds.md`,
  planned.
- **Narrowed:** "3× past the largest published" becomes "2.78× the pixels of the 6λ emitter
  benchmark, at 100× its material loss".
- **Open in the certifier:** propagated underflow in the double-double residual is not charged
  (`sparse_dd_residual.rs` test near line 561). No reported margin is near the gap; the fix is
  planned on its own branch (`docs/certifier-underflow.md`).
- **Scope:** every bound is for the discrete instance (grid, PML, source placement). One fixed
  design moves 2.7% from λ/40 to λ/320, far more than the certificate digits.

## Priority audit list (synthesized across parts)

1. **Re-derive the physics formulation independently.** The certifier proves whatever instance the builder writes, so a sign, factor or normalization error passes certification. Check the LDOS QCQP term by term, the source-distance convention ("d = 0.2λ" as 8 cells), and the `sense.scale`/offset convention, which HANDOFF and builder/README.md still misstate. (Part 1, flags 1–3, 7–8.)
2. **The 10λ value 56.40.** Try to confirm it with verify2 (larger delay tolerance), bundle it, and check the y_ν correction arithmetic. Until then, 59.632 (bundled) is the safer 10λ claim. (Part 2 flag 1; Part 4 flag 2; Part 6 flag 6.)
3. **The certifier's assembly-error models** in `dense_assemble.rs` and `sparse_bound.rs` were never re-derived by a reviewer and have no exact-rational test on non-dyadic data. At 10λ they are half the proof error. (Part 2 flag 3.)
4. **Floating-point assumptions not enforced in code:** gradual underflow (FTZ/DAZ), the underflow gap in the double-double residual, an unvalidated `inv_perm`, and small unbounded underflow terms in norm bounds. (Part 2 flags 4–7.)
5. **Provenance of the certifier version.** `source_sha256` does not cover `src/dd_ldl.rs`, some certificates came from uncommitted builds, and HANDOFF names a stale hash. (Part 2 flag 2; Part 4 flag 5; Part 6 flag 3.)
6. **Tightness and calibration claims.** The ε cost of the "tight" references (0.4–1.15%), infeasible primal brackets, and solvers that stopped early. (Part 3 flags 1–3.)
7. **Comparisons across non-identical instances.** The offset family (even cell counts) and axis family (odd, mirror) differ by 10.6% at 1λ. The tight 7λ run (281 cells, axis; 43.623, certified 2026-11-04 evening) cannot be compared directly with GCD's 43.69 (280 cells, offset). The GCD spec is tied to the builder's only at 0.5λ and 1λ. (Part 1 flag 4; Part 3 flag 4; Part 4 flag 16.)
8. **The Princeton comparison.** Fig. 2a readings disagree across docs. Princeton's Fig. 5 gives 863.9 at 4λ against about 1,300 in Fig. 2a. Only 0.5λ and 1λ at Im χ 1e-4 are directly comparable with the paper. (Part 4 flags 8–9; Part 5 flags 2–4, 10.)
9. **The Stanford findings.** Check the factor-of-2 derivation against `construct_sdp.jl` at commit d21134429361e5a9a2a9750fa0ca2f668dbbec22, the weighted-purity metric, and the R = 2300 eigvalsh argument behind non-R-free certificates. (Part 1; Part 4 flags 6–7, 15; Part 5 flags 5–6.)
10. **Reproducibility from a clean checkout.** `check.sh` needs gitignored binaries. Some inputs were deleted (the 3λ and 4λ fast-GCD specs, the 4λ dense G). Run directories behind headline numbers are untracked. Field instances differ across machines at about 1e-16. (Part 4 flags 3–4, 18; Part 6 flags 1–4, 7, 11.)
11. **Mirror reduction.** The residual asymmetry comes from one-sided boundary rows in `builder/ldos.py`, not LU roundoff (`audit/mirror_boundary_check.py` reproduces it). Dense mirror certificates bound a slightly averaged instance. (Part 1 flag 6.)
12. **Rounded instance data.** Solve error in E_i and G is not propagated into the bound; at low loss with large ‖y‖ that may matter. (Part 1 flag 7.)
13. **Sources.** The Gertler arXiv/journal citations are mismatched. One attribution of the dropped phase constraint is to the wrong Angeris paper. Several algorithmic sources (HKM, Mehrotra, SDPT3, Ozaki–Ogita–Oishi–Rump, Higham) are not cited or are cited from memory. Licenses need resolving. (Part 5 flags 1, 6, 7, 11–12.)
14. **Public-facing overclaims.** "Every number is checked by two independent verifiers" is false for seven values. "Tightest bound" and "Princeton's own method" are used loosely. "Silicon pixels" describes a χ = 5, 2D, vacuum-background model. Superlatives rest on negative searches. One label reads 0.97865 against a certified 0.97864405. (Part 1; Part 4 flags 1, 11, 13; Part 5 flag 9.)
15. **Discretization.** Every bound is for the discrete λ/40 (or λ/60) model. Resolution tests move designs 3–6%, and the 2× grid comparison for the mode converter is confounded by a 3.3% wider waveguide. (Part 1 flag 5; Part 4 flag 14.)

## Known issues already identified, with fixes pending

These were found while assembling this dossier. Commits 2fb8ee0 and 445fdd5 fixed all of them except the 56.40 bundle and its verify2 run, and the commit-level hash gap for certificates made before 2026-11-04. The rest of this dossier still describes the repo at 1921f31. Check that the fixes are right rather than rediscovering the issues.

- The showcase page's "every number checked by two independent verifiers" claim, the 0.97865 label, and "silicon" wording.
- HANDOFF "Certifier" hash (6478382b) against the current source (f4f4a005); HANDOFF and bundles still name 59.632 as the 10λ claim while the page shows 56.40.
- HANDOFF and builder/README.md state scale 1 and offset 0 for every instance, which is wrong for every LDOS instance.
- `source_sha256` omits `src/dd_ldl.rs`.
- The "within 0.046% of tight" phrasing in docs and memory, which should say +1.19% against the relaxation's primal value.
- Stale values in README, docs/l1-ldos-route.md, design-floors.md, site/data/design-floors.json, builder/design_ceilings.json, bundles/claims.json, and docs/friend-note-draft.md (the refuted indefinite-Z guess).
- The working tree is dirty: an uncommitted `--refine` option in `ipm/ldos_ipm_gpu.py`, uncommitted ledger lines, and about 190 untracked run directories. There is no git remote.

## Contents

1. Part 1 — The physical problems and their mathematical formulations
2. Part 2 — The certification math: why a reported number is a proof
3. Part 3 — Solvers and algorithms
4. Part 4 — Results ledger
5. Part 5 — Sources, prior art and external code
6. Part 6 — History, process, reproducibility, provenance and open issues


---

# Part 1. The physical problems and their mathematical formulations

Repo root for every path below: `.`.
Snapshot read on 2026-11-04. This part is read-only analysis. Nothing in the repo was edited.

## 0. How to read the provenance tags

Every equation or claim carries one tag.

- **[V-ind]** The repo checked it with code written separately from the code under test.
  Examples: the forward models in `audit/`, the second certifier `verify2/`, design
  sandwiches, the dolphindes cross-runs.
- **[V-ext]** The repo reproduced it against an external code base: the original Julia
  PhysicalBounds.jl, or Princeton's dolphindes.
- **[D]** Derived in a repo doc. I re-derived it here unless the tag says otherwise. No
  separate numeric check exists.
- **[P]** Taken from a paper. The repo did not check it.
- **[U]** Asserted in the repo with no check I could find.
- **[Mine]** I checked it myself for this dossier. The check is described where it is used.

One structural fact governs every tag. The certifier (`certifier/`) is independent of the
builder in code only. Its README says it implements the LDOS formulas with "their source
[as] builder/ldos.py and docs/g4-ldos-anchor.md, read as a specification"
(`certifier/README.md`, "dense-ldos mode"). So the certifier proves that $F(y)\succeq 0$
for the formulation the builder wrote down. It cannot detect an error in that formulation.
Independent physics checks come only from `audit/`, the dolphindes and Julia cross-runs,
and the design sandwiches.

---

## 1. The LDOS emitter problem (Princeton, arXiv 2504.10469)

### 1.1 Physics and units

Units are $c=\varepsilon_0=\mu_0=1$, wavelength $\lambda=1$, $\omega=2\pi$, time
dependence $e^{-i\omega t}$ (`builder/ldos.py`, module docstring; `ldos.OMEGA`).

The field is 2D TM: a scalar out-of-plane $E_z$, driven by an out-of-plane line current.

$$
-\nabla^2 E - \omega^2\,(1+\chi(\mathbf r))\,E = i\omega J,
\qquad \chi(\mathbf r)\in\{0,\chi\}\ \text{on the design square, } 0 \text{ elsewhere.}
$$

The material is $\chi = 5 + i\,\mathrm{Im}\chi$ in a vacuum background. The design is binary per pixel.

The discrete vacuum operator is $M = -\nabla_h^2 - \omega^2$ with a stretched-coordinate
PML (`ldos.vacuum_operator`). Every design field then satisfies

$$
G_0 = \omega^2 M^{-1},\qquad E_i = i\omega M^{-1} J,\qquad E = E_i + G_0 P,\qquad P = \chi E \text{ on filled pixels.}
$$

Derivation: $M E = i\omega J + \omega^2\chi E$, so $E = E_i + \omega^2 M^{-1}(\chi E)$. [D, re-derived; V-ind by
`audit/ldos_forward.py`, which solves with the structure inside the operator and no Green's
function, and matches the file data to 3e-15 (docs/correctness-audit.md, claim (c)).]

The power the dipole delivers is

$$
\rho = -\tfrac12\,\mathrm{Re}\!\int \bar J\,E\,dA .
$$

The current is one grid cell, $J = e_s/h^2$. That gives $\rho = -\tfrac12\,\mathrm{Re}\,E(r_s)$
(`ldos.py` docstring). The vacuum part and the scattered part split as

$$
\rho_{\rm vac} = -\tfrac12\,\mathrm{Re}\,E_i(r_s),\qquad
\rho_{\rm sca}(P) = -\tfrac12\,\mathrm{Re}\,(G_0P)(r_s) = -\tfrac12\,\mathrm{Re}\,(g\cdot P),
\quad g_j = G_0[s,j].
$$

The objective is the LDOS (Purcell) enhancement

$$
\eta = \frac{\rho_{\rm vac}+\rho_{\rm sca}}{\rho_{\rm vac}} = 1 + \frac{\rho_{\rm sca}}{\rho_{\rm vac}} .
$$

The audit checked the vacuum LDOS against the continuum. The 2D outgoing Green's function
is $\tfrac i4 H_0^{(1)}(kr)$. Its real part at $r=0$ gives $\rho_{\rm vac}\to\omega/8 = 0.785398$.
The grid value converges to it (docs/correctness-audit.md, "Grid and modeling grounding").
[V-ind; I re-derived $\omega/8$ from $J_0(0)=1$.] The dolphindes GCD log divides by
0.787831, the λ/40 value.

### 1.2 Discretization and geometry

All of this is in `builder/ldos.py` (`LdosGeometry`, `_pml_stretch`, `_deriv`,
`vacuum_operator`, `build_problem`). `builder/ldos_g.py:grid_layout` and
`builder/ldos_field.py:grid_layout` copy the same layout.

| Item | Value | Where |
|---|---|---|
| Grid spacing | $h = \lambda/40$ (`res = 40`) | `LdosGeometry.res` |
| Stencil | 5-point: $\nabla_h^2 = D_{x,b}D_{x,f} + D_{y,b}D_{y,f}$, each $D$ divided by the PML stretch at integer or half points | `vacuum_operator` |
| PML | 20 cells, polynomial order $m=3$, target reflection $R=10^{-8}$, $\sigma_{\max} = -(m+1)\ln R/(2\,n_{\rm pml}h) \approx 73.7$, $s = 1 + i\sigma(d)/\omega$, $\sigma(d)=\sigma_{\max}d^3$ | `_pml_stretch` |
| Vacuum margin | 20 cells between the design or source and the PML on every side | `margin_cells` |
| Design square | $L_c\times L_c$ cells, $L = L_c h$ | `L_cells` |
| Pixel count | $N = L_c^2$. The "40L × 40L" convention gives $N = (40L/\lambda)^2$: 400 at 0.5λ, 1,600 at 1λ, 6,400 at 2λ, 25,600 at 4λ, 78,400 at 7λ, 160,000 at 10λ | |
| Source column | $d_c = 8$ cells left of the first design column: $x_{\rm src} = x_0 - 8$ | `build_problem` |
| Source row | design row $\lfloor L_c/2\rfloor$ | `source_row` |
| Grid size | $n_x = L_c + 88$, $n_y = L_c + 80$; flat index $i_x n_y + i_y$ | `grid_layout` |
| Pixel order | $k = i\,L_c + j$ for cell $(x_0+i,\ y_0+j)$ | `ldos_g.py` spec |

**What "d = 0.2λ" means here.** The 8 cells run from the source cell to the center of the
nearest design pixel. The design's physical edge sits at 7.5 cells, which is 0.1875λ
(`build_g4.py` metadata, `geometry_choices`). The paper does not define d. dolphindes'
notebook uses `Dx = int(d/dl) = 8` pixel steps, which matches (docs/correctness-audit.md,
"Follow-up"). [V-ext] Moving the source one cell changes η by about 4% at 0.5λ and
about 15% at 1λ (d = 9 cells: 1.5828 vs 1.6538 at 0.5λ; 3.9739 vs 4.5733 at 1λ).

**Two instance families.** The source row is the parity switch (`ldos.source_row`,
`cells_from_args`; builder/README.md, "Size and source row").

- `offset`: an even $L_c$. The source sits half a cell off the design's horizontal mirror
  axis. This is the G4/G5b ladder and dolphindes' convention. Every value certified before
  2026-11-03 uses it.
- `axis`: an odd $L_c$. `--L 1 --source-row axis` gives 41 cells. The source is on the axis,
  so the instance is mirror-symmetric (section 3.4). The 7λ tight run uses 281 cells,
  $N = 78{,}961$.

The families differ a lot. At 1λ, Im χ 1e-2, `offset` (40 cells) certifies 3.8100940 and
`axis` (41 cells) certifies 4.2121300, which is 10.6% higher. How that splits between the
extra row and column and the half-cell source move was not measured
(docs/ml-systems-tricks.md, section 1).

**The +1 variable.** The homogenizing coordinate $s$ (with $s=1$) is the extra variable.
The complex vector is $w=(P,s)\in\mathbb C^{N+1}$. The real SDPA coordinates are
$x = (\mathrm{Re}\,P,\ \mathrm{Im}\,P,\ s)\in\mathbb R^{2N+1}$, with Im s dropped
(`ldos.sdp_data`, `emb`). So $n = 2N+1$ real (801 at 0.5λ) and $N+1$ complex (1,601 at
1λ). The constraint count is $m = 2N+1$: Re and Im per pixel, plus the normalization row.

### 1.3 Material and loss settings

- $\mathrm{Re}\,\chi = 5$ throughout (`build_g4.CHI_RE`, hard-coded `5.0` in
  `ldos_g.kappa_rule`, `ldos_dense_spec.py`, `ldos_field.py`). That is $\varepsilon = 6$,
  refractive index about 2.45.
- Loss sweep at 0.5λ: $\mathrm{Im}\,\chi \in \{10^{-1}, 10^{-2}, 10^{-3}, 10^{-4}\}$
  (`build_g4.SWEEP`). The certified sweep values are 1.5951233, 1.6465722, 1.6524907 and
  1.6530918 (strict, R-free; docs/r-reduction.md table).
- Above 0.5λ there are two working levels.
  - $\mathrm{Im}\chi = 10^{-2}$: the main ladder. Tight values are 3.8100940 (1λ),
    12.693391 (2λ), 20.694913 (3λ) and 27.601784 (4λ). GCD values go to 7λ (50.855664)
    and 10λ (59.632).
  - $\mathrm{Im}\chi = 10^{-4}$: Princeton's setting. Tight values are 4.5733051 (1λ),
    205.11629 (2λ) and 687.16316 (3λ). The 3λ solve stalled in the primal, so its distance
    to the relaxation value is unknown (HANDOFF.md, 2026-11-02 low-loss line).
- Princeton's paper uses $\chi = 5 + 10^{-4}i$ [P] (docs/g5b-princeton-reference.md).

`docs/design-floors.md` calls $\chi = 5 + i\,\mathrm{Im}\chi$ "silicon". That is wrong.
Silicon near 1.55 µm has $\chi \approx 11$ (see section 5).

### 1.4 Normalization of the source and the objective (`scale`, `sense`)

The builder rescales the source so that $\max_j |E_{i,j}| = 1$ on the design
(`ldos.build_problem`, `ldos_g.write_all`):

$$
\texttt{scale} = 1/\max_j|E^{\rm raw}_{i,j}|,\qquad
E_i = \texttt{scale}\cdot E_i^{\rm raw},\qquad
\rho_{\rm vac}^{\rm file} = \texttt{scale}^2\,\rho_{\rm vac}^{\rm phys}.
$$

In those units $P = \texttt{scale}\cdot P^{\rm phys}$. The objective matrix holds
$x^\top F_0 x = -\tfrac12\mathrm{Re}(g\cdot P)/\rho^{\rm file}_{\rm vac}$ (`sdp_data`,
`F0 = emb(Ko)/rho_vac`). Substituting gives

$$
\frac{\rho^{\rm phys}_{\rm sca}}{\rho^{\rm phys}_{\rm vac}}
= \frac{-\tfrac12\mathrm{Re}(g\cdot P)/\texttt{scale}}{\rho^{\rm file}_{\rm vac}/\texttt{scale}^2}
= \texttt{scale}\cdot x^\top F_0 x,
\qquad
\eta = 1 + \texttt{scale}\cdot x^\top F_0 x .
$$

So every LDOS instance carries `sense = {scale: scale, offset: 1}`, and

$$
\eta_{\rm bound} = 1 + \texttt{scale}\cdot c^\top y
$$

(`build_g4.py` metadata; `ldos_dense_spec.py`; `ldos_field.write`). At 0.5λ,
scale = 0.9154555816666179 and $\rho_{\rm vac}^{\rm file} = 0.66025$, so
$\rho_{\rm vac}^{\rm phys} = 0.7878$.

**History.** The first G4 build dropped `scale` from $\rho_{\rm sca}$ and kept it in
$\rho_{\rm vac}$. A direct FDFD solve of a random design exposed it: 1.1934 from the solve
against 1.2112 from the code. The `.dat-s` bytes were right, and only the metadata was
fixed (docs/g4-ldos-anchor.md, "Correction"). [V-ind after the fix: `audit/` finds η from a
direct solve equal to $1+\texttt{scale}\,x^\top F_0x$ to 3e-15 on all four loss files and the
d = 9 file. Its own source amplitude is 0.9154555816666176.]

**Stale statements.** HANDOFF.md ("Instance contract notes") and builder/README.md ("SDPA
conventions") both say every instance has scale 1 and offset 0. That holds for G0 and G1
only. Every LDOS file has offset 1 and scale ≈ 0.915. A reader who trusts those lines would
misread every LDOS number.

### 1.5 PML, and the comparison with dolphindes

| Setting | builder | dolphindes notebooks (git 759ef85) | Effect |
|---|---|---|---|
| PML thickness | 20 cells (0.5λ) | 20 cells | none |
| Vacuum gap | 20 cells | 20 cells | none |
| PML target reflection | $R = 10^{-8}$ ($\ln R \approx -18.4$) | $\ln R = -30$ | 1λ, Im χ 1e-4 rebuilt with $\ln R=-30$: η 4.573307 dual, 4.573286 primal, against the certified 4.5733051 (within 2e-6) |
| Source position | 8 cells, row $L_c/2$ | `Dx = int(d/dl) = 8`, row `Ny//2` | same |
| Current | $1/h^2$ in one cell | $1/dl^2$ in one pixel | same |
| η | total LDOS over same-grid vacuum LDOS | same | same |

Sources: docs/correctness-audit.md, "Follow-up: LDOS at 1λ against Princeton Fig. 2a".
Doubling the vacuum margin to 40 and the PML to 30 cells moves $G_0$ and $\rho_{\rm vac}$ by
1.5e-6 relative (docs/g4-ldos-anchor.md, question 3). [V-ext, V-ind]

`builder/check_agree.py` compares the spec that fast GCD certifies against
(`gcd/make_spec_and_y.py`, which keeps its own copy of the grid and PML) with the builder's
spec. Grid, PML and layout agree exactly. $E_i$, $\rho_{\rm vac}$ and scale agree to 6e-15 at
0.5λ and 1λ. `check.sh` runs it. [V-ind]

**Pixel-dual agreement with dolphindes** [V-ext; docs/correctness-audit.md]:

| Case | dolphindes pixel-level dual | Our certified SDP | Side |
|---|---:|---:|---|
| Notebook case: χ = 4 + 1e-4 i, 0.5λ, d = 0.1λ | η 1.94569 | 1.944885 | theirs 0.04% above |
| Fig. 2a setup, 0.5λ | 1.655647 | 1.6530915 | 0.15% above |
| Fig. 2a setup, 1λ | 4.595511 | 4.5733051 | 0.5% above |

A dual from a restricted or loosely converged multiplier search must sit at or above the
exact Shor optimum. Every row is on that side.

**Against the published figure** [P, read by pixel measurement from a raster]. Fig. 2a
reads 1.66–1.69 at 0.5λ, against our 1.6538. It reads 4.33–4.39 at 1λ (arXiv and journal
versions), which is *below* our certified 4.5733. A GCD bound cannot validly sit below the
exact pixel dual. The audit could not reproduce 4.37 with any stated setting or with the
public code. Its best guess is that the 1λ point used a different, unstated setting, such as
a 39-cell square (η 4.0675), with confidence 0.2 (docs/correctness-audit.md, "Follow-up 2").
Above 1λ the paper's values sit above ours: 235 ± 10 vs 205.11629 (2λ, Im χ 1e-4) and
782 ± 15 vs 687.16316 (3λ).

---

## 2. The QCQP and its Shor (SDP) relaxation

### 2.1 The pixel-level QCQP

For each design pixel $j$, every binary design satisfies (`ldos.py` docstring;
docs/correctness-audit.md, "LDOS" derivation):

$$
C_j(P) := \overline{P_j}\left(\chi^{-1}P_j - (G_0P)_j - E_{i,j}\,s\right) = 0,
\qquad \text{both } \mathrm{Re}\,C_j = 0 \text{ and } \mathrm{Im}\,C_j = 0 .
$$

Reason: at an empty pixel $P_j = 0$. At a filled pixel $\chi^{-1}P_j = E_j = E_{i,j} + (G_0P)_j$.
So these are $2N$ real equalities. This is App. A of 2504.10469 with $O = 0$, the "local"
constraints [P; form re-derived; V-ind: the pixel constraints vanish to 3e-15 on binary designs
in `audit/`].

The constraints hold for binary designs only. A grayscale pixel with $\chi(r) = \theta\chi$,
$0<\theta<1$, violates the equality. So the LDOS bound covers binary designs, and any other
$P$ that happens to satisfy the $2N$ equalities.

In matrix form, row $j$ of $K = [\chi^{-1}I - G_0,\ -E_i]$ acts on $w = (P,s)$, and
$C_j = \overline{w_j}\,(K_j w)$ (docs/sparse-ldos-ipm.md, "Dense form").

The QCQP is

$$
\max_{P\in\mathbb C^N,\ s=1}\ \ \mathrm{Re}\!\left(\bar s\cdot(-\tfrac12)\,g\cdot P\right)/\rho_{\rm vac}
\quad\text{s.t.}\quad \mathrm{Re}\,C_j = \mathrm{Im}\,C_j = 0\ \ \forall j .
$$

Its optimum, times scale and plus one, is η* over binary designs.

### 2.2 Shor lifting and the real embedding

Replace $xx^\top$ with $X\succeq 0$. Every constraint and the objective is a quadratic form
$x^\top A x = \mathrm{tr}(AX)$.

- Hermitian forms on $w$ become real symmetric matrices through
  $H\mapsto\begin{bmatrix}\mathrm{Re}H & -\mathrm{Im}H\\ \mathrm{Im}H & \mathrm{Re}H\end{bmatrix}$,
  then the Im s row and column are dropped (`ldos.herm_real`, `emb`). The Re constraint is
  $\mathrm{Herm}(K_j)$ and the Im constraint is $\mathrm{Herm}(-iK_j)$ (`sdp_data`).
- `sdp_data_sparse` builds the same matrices sparsely. `build_g4.py` uses that version.
- The dense IPM (`ipm/ldos_ipm.py`) and `certify dense-ldos` work in the complex Hermitian
  form of size $N+1$.

The real form with real $s$ and the complex Hermitian form give the same value. My argument:

- Dual side: the real dual slack is a principal submatrix of the real embedding of the
  complex slack. So a y that certifies the complex form also certifies the real file.
- Primal side: every complex $X_c=\sum w_kw_k^H$ can have each $w_k$ phase-rotated so that
  $s_k$ is real. That leaves every Hermitian-form trace unchanged and lands in the real
  form. So real primal ≥ complex primal.
- With strong duality in both forms the values coincide.

Empirically the same y certifies 3.810093995839194 in dense mode and 3.8100939958391926 on
the `.dat-s` file (docs/l1-ldos-route.md, "Certificates"). [D (mine) + V-ind]

### 2.3 The normalization row, θ, κ, and the identity direction

The SDP must pin $X_{ss}=1$. The builder writes a row that is equivalent on the feasible
set and also positive definite (`build_g4.best_direction`, `ldos.normalization_direction`,
`ldos_g.kappa_rule`):

$$
F_\nu:\quad -\sum_j\left(\cos\theta\ \mathrm{Im}\,C_j(X) + \sin\theta\ \mathrm{Re}\,C_j(X)\right) + \kappa X_{ss} = \kappa .
$$

On the feasible set every $C_j(X)=0$, so the row reduces to $\kappa X_{ss}=\kappa$.

Its quadratic $(P,P)$ block is the real embedding of $\mathrm{Asym}(e^{i\theta}U)$ with
$U = \bar\chi^{-1} - G_0^H$ and $\mathrm{Asym}(A) = (A - A^H)/(2i)$. At θ = 0 that block is

$$
Q = \frac{\mathrm{Im}\chi}{|\chi|^2}\,I + \mathrm{Im}\,G_0 .
$$

$\mathrm{Asym}\,G_0 = \mathrm{Im}\,G_0$ because $G_0$ is complex symmetric (reciprocity).
$\mathrm{Im}\,G_0\succeq 0$ is radiation loss. [Re-derived; numerically checked at build time:
"G0 reciprocal to 8e-15, Asym(G0) PSD to −6e-16" (`build_g4.py` provenance). The
positive-definiteness claim is cited to Chao et al. 2209.08668 SI for the continuum [P].]

The $(P,s)$ column is $b = -\tfrac i2 E_i$. The builder picks $\kappa$ so that the full
matrix is positive definite.

- 0.5λ (G4 files): θ maximizes $\lambda_{\min}$ of the $(P,P)$ block by golden section, then κ
  minimizes $R=\kappa/\lambda_{\min}(F_\nu)$. At Im χ 1e-4, θ = −0.049 raises
  $\lambda_{\min}$ 56× over θ = 0 and gives R = 1.15e6. The first build left θ = 0 and got
  R = 1.1e9 (docs/g4-ldos-anchor.md, "Theta").
- Above 0.5λ: θ = 0 and $\kappa = 2\,b^HQ^{-1}b$, which makes the Schur complement on s
  positive (`kappa_rule`). Examples are κ = 1100 (1λ, Im χ 1e-2), 16,964 (dense 1λ,
  Im χ 1e-4) and 3069 (2λ, Im χ 1e-2). With κ = 1100 at Im χ 1e-4 the certifier refuses,
  because $F_\nu$ is then not positive definite (docs/l1-ldos-route.md).
- Fast GCD uses κ = 1e11, which makes $F_\nu$ nearly pure s (docs/gcd-certified-ldos.md).

$F_\nu$ is the **identity direction**: adding $tF_\nu$ to any $F(y)$ raises its smallest
eigenvalue by at least $t\,\lambda_{\min}(F_\nu)$. The certifier proves $\lambda_{\min}(F_\nu)$
itself ("y = 0 gate", `ldos_g.py` spec note). So validity never depends on the builder's
eigenvalue claims.

A κ change is a reparametrization. `ipm/remap_kappa.py` maps y between κ values with $F(y)$
unchanged. The map moves $y_\nu$ and shifts every Im multiplier by the same amount. The
GCD converter does the same: $y_{2j} = b_j + y_m$ (`gcd/make_spec_and_y.py` docstring).

### 2.4 The SDPA y-problem and the bound

Every instance is an SDPA y-problem (builder/README.md, "SDPA conventions"):

$$
\min_y\ c^\top y\quad \text{s.t.}\quad F(y) = \sum_i y_iF_i - F_0 \succeq 0 .
$$

For LDOS, $y_1\ldots y_{2N}$ are free multipliers of the Re and Im pixel rows. The
SDPA index $2j-1$ is Re $C_j$ and $2j$ is Im $C_j$. $y_{2N+1}=y_\nu$ is free.
$c = (0,\ldots,0,\kappa)$. So $c^\top y = \kappa\,y_\nu$ and

$$
\eta \le 1 + \texttt{scale}\cdot\kappa\,y_\nu .
$$

The primal is $\max \mathrm{tr}(F_0X)$ s.t. $\mathrm{tr}(F_iX)=c_i$, $X\succeq0$.

The dense IPM writes the same dual with the normalization as $t\,e_se_s^\top$ and the
ε shift explicit (docs/sparse-ldos-ipm.md):

$$
\min t\quad\text{s.t.}\quad S_d(a,b,t)=\mathrm{Herm}\!\left(\mathrm{diag}(a-ib)\,K\right) + t\,e_se_s^\top - F_0 - \varepsilon I \succeq 0 .
$$

$a_j$ multiplies Re $C_j$ and $b_j$ multiplies Im $C_j$, because $\mathrm{Re}((a-ib)z) = a\,\mathrm{Re}z + b\,\mathrm{Im}z$.

### 2.5 Why a dual value bounds every physical design (the weak-duality chain)

Each link is an inequality that holds in exact arithmetic.

1. **Physics → QCQP.** Take any binary design on the λ/40 grid, and let $P$ be its FDFD
   solution. Then $x = (\mathrm{Re}P, \mathrm{Im}P, 1)$ satisfies every $C_j = 0$, and
   $x^\top F_0x = (\eta-1)/\texttt{scale}$. So $(\eta^\star - 1)/\texttt{scale} \le \mathrm{QCQP}^\star$.
   [V-ind on sample designs: `audit/` FDFD.]
2. **QCQP → SDP.** $X = xx^\top$ is SDP-feasible with the same objective, so
   $\mathrm{QCQP}^\star\le\mathrm{SDP}^\star$.
3. **SDP → dual.** For feasible $X$ and any $y$ with $F(y)\succeq0$:
   $\mathrm{tr}(F_0X)\le\mathrm{tr}\left(\sum_iy_iF_iX\right)=\sum_iy_ic_i=c^\top y$,
   because $\mathrm{tr}(F(y)X)\ge0$. Equality multipliers are free. Inequality multipliers
   (G1 only) need $y_i\ge0$, which the LP block enforces.
4. **Dual → certificate.** The certifier proves $F(y)\succeq0$ with rounding bounds, or it
   adds $tF_\nu$ until it can, and reports $c^\top y + c_\nu t$ rounded up. That is Part 2's
   subject.

Strong duality is not needed for validity. The IPM primal is a separate check of
tightness. At 1λ, Im χ 1e-2, the primal meets the dual to 1.5e-10 before the ε correction
(docs/l1-ldos-route.md).

**The gap in link 1.** The certified instance is the floating-point file, or the
floating-point spec. It is not the exact discrete model. $G_0$ comes from a sparse LU
(spot check 9e-15). $E_i$ and $\rho_{\rm vac}$ come from one solve each. Nothing bounds how
far the optimum of the exact discrete model can sit above the bound for the rounded data.
At Im χ 1e-2 the multipliers are moderate and the effect is surely negligible. At Im χ 1e-4,
$\mathrm{tr}X^\star$ reaches 2e10 at 3λ, and the margins are 1e-12. There the sensitivity
deserves a number (Audit flag 7).

### 2.6 Repair term R versus strict feasibility

**Identity repair.** Suppose a solver's y has $\lambda_{\min}(F(y)) = -\delta < 0$. The
certifier sets $y_\nu\leftarrow y_\nu+t$ with $t\ge\delta/\lambda_{\min}(F_\nu)$. That costs
$c_\nu t$, so the bound grows by

$$
R\,\delta,\qquad R = c_\nu/\lambda_{\min}(F_\nu) .
$$

For LDOS, $c_\nu = \kappa$ and $\nu$ is a genuine equality row of the problem. So the
repaired y is an ordinary dual point, and **no external trace bound enters**. R is only a
price. The values are 5.2e4 to 1.15e6 at 0.5λ, and 2.1e9 at 1λ on a λ/20 grid at
Im χ 1e-4 (docs/g4-ldos-anchor.md; docs/r-reduction.md).

For G1 (section 4), $\nu$ is a redundant constraint $\mathrm{tr}X + \sum_i s_i\le R$. Its
validity rests on R being a true upper bound on that trace over the relaxation. That R
comes from an auxiliary SDP (`builder/trace_bound.py`).

**Strict feasibility.** The solvers maximize $\mathrm{tr}((F_0+\varepsilon I)X)$. That is a
valid upper bound on the original problem, because $\mathrm{tr}(X)\ge0$. Their duals then
satisfy $F(y)\succeq\varepsilon I$ up to the dual residual. The certifier proves
$\lambda_{\min}>0$ directly and applies no correction (`correction.applied = false`). The
price is $\varepsilon\,\mathrm{tr}X^\star$ in $c^\top y$ units.
- 1λ, Im χ 1e-2, ε = 1e-10: negligible.
- 2λ, Im χ 1e-2, ε = 1e-8: 0.054 in η.
- 2λ, Im χ 1e-4, ε = 1.5e-9: 15 in η (219.87253 with the relaxation in [204.849, 219.873]).
  After the certifier was sharpened, ε = 1e-12 gave 205.11629.

Source: docs/l1-ldos-route.md, "Certifying without R"; docs/r-reduction.md.

The polish identity behind the price is exact. For a correction $\hat y$ with
$V^\top A(\hat y)V = (\delta+\varepsilon)I$ on the near-null space $V$, and
$X^\star = VWV^\top$: $c^\top\hat y = \sum_i\hat y_i\,\mathrm{tr}(F_iX^\star) = (\delta+\varepsilon)\,\mathrm{tr}X^\star$
(docs/r-reduction.md). It was measured at 5794.953 against $\mathrm{tr}X^\star = 5794.952$ on G4
Im χ 1e-4. [D + V-ind]

The GCD route uses the same idea in Princeton's variables. It adds $\varepsilon W\|P\|^2$
to the objective, with $W = h^2$. The cost is +4.4% at 2λ for ε = 1e-4
(docs/gcd-certified-ldos.md).

A further caveat from the audit, claim (d): "R-free" means one of two things. Either
$y_\nu c_\nu = 0$, or $\nu$ is the normalization row. On G1 files with $y_\nu>0$ the bound
still depends on R. The certificate output shows $c_\nu$ and $y_\nu$ but not their product.

### 2.7 "Tight" versus "few-constraint (GCD)"

- **Tight** means the exact Shor SDP with every pixel multiplier free: $2N$ real
  multipliers plus $y_\nu$. Its dual optimum is the pixel-level bound. The IPMs (`ipm/`,
  `completion/`) and CSDP solve this.
- **GCD** (Princeton's generalized constraint descent) restricts the multipliers to a
  subspace. With complex per-pixel multipliers $\phi\in\mathbb C^N$, it takes
  $\phi = \sum_{k=1}^K\gamma_kv_k$, $K\ll N$. It updates the generalized directions $v_k$
  between iterations, adding two per iteration and merging past the cap.
  - The paper uses "up to 10" [P].
  - Our fast GCD uses $K$ = 10 to 1000.
  - The "global dual" is $K=1$ with a uniform $v$.

  Princeton reports the closed-form dual $D(\phi) = z^HZ(\phi)^{-1}z$. Here
  $Z(\phi) = O + U\sum_j\phi_jI_j$, and the dual is finite only if $Z\succeq0$
  (docs/r-reduction.md, "How Princeton handles validity" [P]). Eliminating $y_\nu$ in our
  form is the same step: the Schur complement $\kappa y_\nu\ge b^HZ^{-1}b$.
- **Ordering.** Any feasible point of the restricted dual is a feasible point of the full
  dual. So $\text{GCD value}\ge\text{tight value}$, with equality only if the optimal
  multipliers lie in the span. This is why every GCD and dolphindes number must sit at or
  above our IPM number, and every one in the repo does.
  - docs/gcd-calibration.md: 79 runs, 65 certified, none below its ceiling.
  - Gaps are 0.3–2% with a few hundred constraints at Im χ 1e-2, and 5–13% with ten.
- **Multiplier map** from dolphindes to our y:
  $a_j = W\,\mathrm{Re}\,d_j/(\rho_{\rm vac}\,\texttt{scale}^3)$ and
  $b_j = W\,\mathrm{Im}\,d_j/(\rho_{\rm vac}\,\texttt{scale}^3)$, with
  $y_m = (\eta_D-1)/(\texttt{scale}\,\kappa)\cdot(1+\text{margin})$
  (`gcd/make_spec_and_y.py`). The 1λ certificate reproduces the GCD value to 9 digits with
  no correction, so the map is exact [V-ind]. Validity does not rest on the map. The
  certifier re-proves $F(y)\succeq0$ on our instance.

---

## 3. The coordinate forms, and why they give the same bound

### 3.1 Dense Green's-function form

The variable is $w=(P,s)$, and $G_0 = \omega^2(M^{-1})_{DD}$ is dense $N\times N$ complex.
The exterior is eliminated implicitly, because $G_0$ is a block of $M^{-1}$.

`builder/ldos_g.py` writes $G_0$ tile by tile from an LU of $M^\top$, using reciprocity to
get rows. It spot-checks 32 entries against columns from a separate LU of $M$; the max
relative error is about 9e-15. The 3λ rebuild on a second machine reproduced sha256
ae819eac… (docs/l1-ldos-route.md, "Reference certificates").

**Toeplitz plus low rank.** The solver (not the certifier) splits $G_0 = T + UV^H$.
- $T$ is the symmetric block-Toeplitz part, applied by zero-padded 2D FFTs.
- $UV^H$ is the remainder from PML reflections. Its rank at a 1e-14 tail is 69 at 1λ and
  104 at 2λ.
- At startup the solver checks the products against the dense GEMM: 2e-15 at 1λ and
  4e-15 at 2λ (docs/l1-ldos-route.md, "FFT products").

This changes speed only. The certifier reads the dense $G_0$ file. [V-ind]

### 3.2 Design-field form (`builder/ldos_field.py`; docs/sparse-ldos-ipm.md)

The variable is $w'=(E_D,s)$, the total field on design cells. The background equations
$M_{bb}E_b = f_bs - M_{bD}E_D$ have a unique solution. Only the boundary ring
$Q$ ($4L_c-4$ cells) couples to the background. So

$$
P = A E_D + a\,s,\qquad A = \left(M_{DD} - M_{Db}\,M_{bb}^{-1}M_{bQ}\,\Pi_Q\right)/\omega^2,\qquad a = M_{Db}\,M_{bb}^{-1}f_b/\omega^2 .
$$

$A$ is the 5-point stencil over $\omega^2$ plus one dense $|Q|\times|Q|$ block. Let $u_j$ be
row $j$ of $U=[A\ a]$ and $v_j = u_j/\chi - e_j$. Then the pixel constraint becomes
$\overline{(u_j\cdot w')}\,(v_j\cdot w') = 0$. The objective row $r$ satisfies
$r\cdot w' = g\cdot P = E(\mathrm{src}) - E_i(\mathrm{src})s$, and it is supported on $Q$ and $s$.

**Pattern.** The dual slack is
$S_f = \mathrm{Herm}(U^H\mathrm{diag}(a-ib)V) + t\,e_se_s^\top - C_f$. Each term is a
product of two 5-point stencils, so $S_f$ has the 13-point pattern (all offsets with
$|\Delta i|+|\Delta j|\le2$). It also has one dense block on $Q\cup Q_2\cup\{s\}$, where
$Q_2$ is the next ring in (about $8L_c$ cells, about 2,240 at 7λ).

**Congruence.** Let $T=\begin{bmatrix}A&a\\0&1\end{bmatrix}$ map $(E_D,s)\mapsto(P,s)$.
Its inverse is $E_D = G_0P + E_is$, provided $AG_0=I$ and $AE_i + a = 0$. Both hold by
construction: the field $M^{-1}(fs+\omega^2R_D^\top P)$ has design part $G_0P+E_is$ and
satisfies the background equations. Under $w=Tw'$:
- $u_j\cdot w' = P_j$;
- $v_j\cdot w' = K_jw$;
- $r\cdot w' = g\cdot P$;
- the ε term becomes $\varepsilon\,w'^H(U^HU + e_se_s^\top)w'$.

So $S_f(y) = T^HS_d(y)T$ for every y. Since $T$ is invertible, $S_f\succ0\iff S_d\succ0$,
and the objectives agree. It is the same SDP, the same y certifies both, and
$X_f = T^{-1}X_dT^{-H}$. [D, re-derived. V-ind: `ldos_field.py --dense-spec` checks
$\|AG-I\|_{\max}$ = 1.9e-15 / 1.7e-14 / 1.9e-14, $\|AE_i+a\|/\|a\|$ ≤ 1.5e-14, and
$\|r_DG-g\|/\|g\|$ ≤ 7.7e-15 at 0.5λ, 1λ and 2λ. Both certifier modes give bit-identical bounds
wherever a G file exists (docs/sparse-ldos-ipm.md).]

Princeton's App. A.2 uses $p' = G_0P$. Since $P = Ap'$, $p' = E_D - E_is$, so their form
is this one shifted by the incident field. Their "0.2% dense at 4λ" matches the 13-point
stencil plus the boundary block (docs/sparse-ldos-ipm.md). [P + D]

### 3.3 Full-grid (Finsler) form used by `certify sparse-ldos`

The certifier keeps the scattered field $u$ on every grid point and enforces the physics
$Lz=0$, with $L=[M,\ -\omega^2\Pi,\ 0]$, through one multiplier $\nu$ on $L^HL$
(docs/sparse-certificate.md; `certifier/README.md`, "sparse-ldos mode"). On $\mathrm{null}(L)$
the local form equals the dense form with $G = \omega^2(M^{-1})_{DD}$.

The validity direction is the easy one. If $F_{\rm loc}(y)+\nu L^HL\succeq0$, then
$F_{\rm loc}$ is PSD on $\mathrm{null}(L)$, which is the dense $F(y)\succeq0$ up to
congruence. Finsler's lemma gives the converse for large enough ν. Tightness can therefore
only be lost, never invented.

The certifier rebuilds $M$ from the spec's $1/s$ arrays. It does not read the builder's LU.
So this mode bounds the relaxation "built on M instead of on a rounded G". $E_i$ and
$\rho_{\rm vac}$ still come from builder solves.

### 3.4 Mirror-symmetry reduction

**The setup.** The square, the grid and the PML are symmetric under the row mirror
$j\mapsto L_c-1-j$. The source is symmetric only when it lies on the middle row. That needs
odd $L_c$ (`ldos.source_row`; `builder/ldos_mirror.py`; `completion/mirror.py`;
docs/ml-systems-tricks.md, F2 and section 1). Even-$L_c$ instances move $E_i$ and $g$ by
about 10% under the mirror, and their certified duals are 26–54% asymmetric.

**Why a symmetric SDP has a symmetric optimum** [D, standard; re-derived]. Let $\Pi$ be the
pixel permutation, acting on $P$ and fixing $s$. Suppose $\Pi G_0\Pi = G_0$, $\Pi E_i = E_i$
and $\Pi g = g$. Then:
- $\Pi^\top F_{C_j}\Pi = F_{C_{p(j)}}$ for both Re and Im rows;
- $F_\nu$ is invariant, because it is a sum over all pixels;
- $F_0$ is invariant, and $c$ is invariant ($c_j=0$, $c_\nu=\kappa$).

For any dual-feasible $y$, the mirrored $y\circ p$ is feasible with
$F(y\circ p)=\Pi^\top F(y)\Pi$. By convexity of the PSD cone,
$\bar y = \tfrac12(y+y\circ p)$ is feasible with the same objective. The same holds for the
primal, with $\bar X = \tfrac12(X+\Pi X\Pi)$. So an optimal invariant pair exists.

An invariant $X$ commutes with $\Pi$, so it is block-diagonal in the even/odd basis:
- even: $(e_j+e_{p(j)})/\sqrt2$ over pairs, $e_j$ on the axis, and $s$;
- odd: $(e_j-e_{p(j)})/\sqrt2$ over pairs.

For $L_c=41$ that gives 820 + 41 + 1 = 862 even and 820 odd, which matches the logged
"1,682 (862 + 820)". One multiplier per orbit remains. A pair maps back as
$y_j = y_{p(j)} = \hat y/2$.

**Validation.** The reduction is exact.
- The reduced and full solvers iterate-match to 1e-11–1e-13.
- Mirror and full certify the same values: 4.2121299642 (41 cells), 12.898994810 (81) and
  20.868937293 (121).
- The certificate is always checked on the full instance. [V-ind]

**The averaged instance.** `builder/ldos_mirror.py` writes an averaged copy for the dense
mirror solver:

$$
G_s = \tfrac12(G+\Pi G\Pi),\quad G_s\leftarrow\tfrac12(G_s+G_s^\top),\quad
E_s = \tfrac12(E+\Pi E),\quad g_s=\tfrac12(g+\Pi g).
$$

Dense-mode mirror certificates are certificates for this averaged instance. They are not
certificates for the FDFD model itself. `completion/mirror.py` averages $U$ and $r$ inside
the solver only. Its expanded y is certified by `sparse-ldos` against the unaveraged spec.
The two routes agree to about 1e-11 at 41 cells (4.2121299641604 vs 4.2121299642).

**Correction to a repo claim [Mine].** docs/ml-systems-tricks.md (F2) and
`ldos_mirror.py` attribute the residual asymmetry ($G_0$ 8e-10, $E_i$ 2–3e-9) to "LU
roundoff". It is structural.
- `ldos._deriv` builds a forward difference whose last row is $-1/h$ (Dirichlet ghost
  $u_n=0$) and a backward difference whose first row is $+1/h$ (no $u_{-1}$ term).
- So $D_bD_f$ has row 0 equal to $[-1,\ 1]/h^2$. That is a Neumann-type end.
- Row $n-1$ is $[1,\ -2]/h^2$. That is a Dirichlet end.

I ran a 21-cell check with `builder/ldos.py` (script: `audit/mirror_boundary_check.py`, run with `pod/py.sh`). It gives
$\max|M-\Pi M\Pi| = 11.55$ (with $\max|M| = 6360$), confined to $i_y = 0$ and
$i_y = n_y-1$. The resulting asymmetry is 7.99e-10 in $G_0$ and 3.35e-9 in $E_i$. Those
numbers reproduce the logged ones.

The certifier encodes the same boundary on purpose: "c-_0 = 0 … with f_n = 0 and no q_{-1}
term" (`certifier/README.md`, sparse-ldos inputs). So builder and certifier agree. The
physical effect sits in the outermost PML cell and is negligible. But the explanation in
the docs is wrong, and the averaged instance differs from the model by a structural
1e-9 term, which is larger than rounding.

**Mode converter mirror.** The waveguide is on the axis, mode 1 is even and mode 2 is odd.
Purity $|c^HWz_t|^2$ is invariant under $c\mapsto-c$, so the relaxation is invariant. It is
symmetric to 1e-15 at 1,560 px and 2e-14 at 3,660 px (`research/modeconv/mirror_check.py`).
It does not apply to the 400 px G1 square, which is not centered on the grid
(docs/modeconv-frontier.md, "Solver").

---

## 4. The Stanford mode converter (arXiv 2204.05243; PhysicalBounds.jl)

### 4.1 The problem

- Domain: 1 × 1.6 λ. h = 1/60 gives 61 × 97 grid points; the paper says 60 × 96.
- Waveguide: a slab of contrast 10 ($\varepsilon=11$), width 1/4, on the horizontal midline,
  running the full length.
- Source: a mode-1 line source at x = 0.
- Design: a square of side 1/3 centered in the domain. It has 20 × 20 = 400 pixels with
  contrast $\theta_i\cdot10$, $\theta_i\in[0,1]$. Grayscale is allowed.
- Target: purity into mode 2 on the last grid column, x = 1.6.

Source: `builder/modeconv.py:paper_mode_converter`; `build.g1_meta`.

**Physics** (WaveOperators.jl at 2a5c2f4, ported line by line). This is an open
integral equation with no PML. The update is $u + k^2\,\mathcal G\,\mathrm{diag}(\chi)\,u = u_{\rm inc}$.

The kernel is $-\tfrac i4H_0^{(1)}(kr)\,h^2$ off the diagonal. The self term is
$-\tfrac{ih}{k}H_1^{(1)}(kh/2) + \tfrac4{\pi k^2}$ (`modeconv.kernel2d`).

[Mine] The self term is the integral of $-\tfrac i4H_0$ over a disc of radius $h/2$,
$-\tfrac{i\pi h}{4k}H_1^{(1)}(kh/2) + 1/k^2$, times the area ratio $h^2/(\pi h^2/4) = 4/\pi$.
That matches "disc-averaged self term rescaled to the cell area" (docs/correctness-audit.md).

The waveguide pixels are eliminated by Schur complement (`generate_G`, `schur_complement_full`).
That leaves

$$
z = \alpha\,b_d - G_d\,y\ \ \text{(design)},\qquad z_t = \alpha\,b_t + G_t\,y\ \ \text{(output; } G_t \text{ carries the Schur sign)},
$$

with $y = \theta\odot z$ the design polarization and α the Charnes–Cooper excitation scale.

**The Python port.** It matches the Julia $G_d, G_t, b_d, b_t$ to 6e-14 relative. The
output-mode vector agrees to overlap $1-10^{-16}$. The original Julia, rerun with SCS 3.3.1
at eps 1e-4, gives 0.981499 primal and 0.981513 dual, matching the paper's 0.981. The Julia
L-BFGS design scores 0.965906 (docs/g1-formulation-questions.md). [V-ext]

### 4.2 The output metric: weighted, against the paper's text

The objective is

$$
\text{purity} = \frac{|c^HWz_t|^2}{\|Wz_t\|^2},\qquad W = \mathrm{diag}\!\left(\sqrt{1+\chi_{\rm col}}\right).
$$

$W$ is $\sqrt{11}$ on the 15 waveguide rows of the output column and 1 elsewhere. $c$ is the
mode-2 eigenvector times $W$, normalized (`paper_mode_converter`, lines `w = sqrt(1 +
contrast[:, -1])`, `c = vecs * w`, `b_target *= w`, `G_target = w * G_target`).

- The paper's Sec. 4.2 writes the objective with a plain selector R [P]. The code applies
  the √(1+contrast) weight.
- Under the weight the waveguide modes are no longer orthogonal. Modes 2 and 4 overlap
  0.44 weighted, against 0.015 unweighted.
- The Julia design scores 0.9659 weighted and 0.8600 unweighted (`audit/g1_forward.py`).

So every G1 number, the paper's 0.981 included, bounds the weighted metric. It is not a
bound on the power fraction in mode 2. [V-ind for the numbers. No unweighted bound was
computed. The audit's falsifier, "an unweighted bound within 0.01", was not run.]

The likely intent is an energy-density weighting. That is my speculation; the repo does
not say.

Homogenization: $x^\top Qx = \|Wz_t\|^2 = 1$ and $x^\top Px = |c^HWz_t|^2$. The file check
confirms both with α = 1/256 (docs/correctness-audit.md). $0\preceq P\preceq Q$ because $\|c\|=1$.

`b_scale` (256, or 512 at 1,600 px) multiplies $b_d$ and $b_t$. It only rescales α and leaves
the SDP value unchanged. R does depend on it (`g1_trace_bounds.json` comment).

### 4.3 The factor-of-2 finding in `construct_sdp.jl`

Physical constraint, per real coordinate $r$ (θ is real, so $y_r = \theta z_r$):

$$
y_r(z_r - y_r) = \theta(1-\theta)z_r^2 \ge 0
\iff y_r^2 + y_r(G_dy)_r - b_r\,y_r\,\alpha \le 0 .
$$

The coefficient of $b_ry_r\alpha$ is 1.

PhysicalBounds.jl `construct_matrices` writes $A_i$ with these entries:
- $+1$ at $(i,i)$;
- $\tfrac12 g_i$ in row $i$ and in column $i$, which gives $y_i(Gy)_i$;
- $-b_i$ at both $(i,\text{end})$ and $(\text{end},i)$.

So $x^\top A_ix = y_i^2 + y_i(G_dy)_i - 2b_iy_i\alpha$. The G term is halved and the b term
is not (`modeconv.construct_matrices`, `b_factor`; I re-derived the expansion from the
Python port).

The evidence that coefficient 1 is the physics:

- **Direct test** [V-ind]. The Julia design (purity 0.9659) satisfies all 800
  coefficient-1 rows, with a largest value of 4e-18. It violates 196 of the 800
  coefficient-2 rows, up to 3.5e-3. Every other design tried violates 222–397 rows
  (`builder/design_check.py`; docs/correctness-audit.md, claim (a), confidence 0.97).
- **Forward model** [V-ind]. An independent forward model reproduces every corrected row as
  $-\theta(1-\theta)z_r^2$ to 3e-14 on six designs.
- **No rescaling rescues it.** A rescaling of $b$ that made the coded rows physical would
  need different factors in the design and target regions.
- **Not reported anywhere.** The repo found no issue or erratum (cvxgrp/PhysicalBounds.jl
  has no commits since 2023-05-25; arXiv v2 2023-06). The journal version, ACS Photonics
  10(8):2521, was not reachable.

Numbers (docs/g1-formulation-questions.md):

| Formulation | Value |
|---|---:|
| Paper, SCS | 0.981 |
| As coded (`-pbjl`), CSDP converged | 0.979037 primal, certified 0.979039 |
| Corrected (`g1-modeconv-60x96`), CSDP | certified 0.978645 |
| Corrected, IPM | 0.97864405135 (R-free) |
| Corrected plus phase equality | 0.9770677 |
| Best design | 0.965906 |

The paper's 0.981 is also an under-converged solve of its own SDP. SCS at eps 1e-4 stops
about 0.0025 above the converged 0.9790.

### 4.4 The per-pixel phase constraint

A pixel has one real θ, so $\bar y_iz_i = \theta_i|z_i|^2$ is real. That gives

$$
\mathrm{Im}\left(\overline{y_i}\,z_i\right) = 0 .
$$

The paper's relaxation gives Re and Im coordinates separate θ′ in $[0,1]^{2n}$. That
admits a complex susceptibility, gain included. Adding the equality tightens G1 from
0.97864405 to 0.9770677.

- The rows vanish to 2e-15 on binary, gray and random designs, and are 8% off the physical
  set. verify2 re-proves 0.977067725989005 bit for bit (docs/correctness-audit.md, claim (b),
  confidence 0.95). [V-ind]
- It is a known constraint. Dalklint et al. 2410.20375, Gertler et al. 2303.17691 SM and the
  Miller–Monticone tutorial 2605.24738 all have it [P].
- **Validity requires real contrast.** A lossy design material would break it. The mode
  converter's contrast 10 is real. The LDOS problem needs no analog, because its pixel
  constraint is already a complex equality.

### 4.5 The trace bound R for G1, and the larger squares

G1 adds a redundant constraint $\mathrm{tr}X + w\sum_is_i\le R$, with
$s_i = -\mathrm{tr}(A_iX)\ge0$. Its multiplier $\mu\ge0$ has $F_\mu = I$ on the SDP block and
$w\,I$ on the LP block, which makes it the identity direction (`build.g1_modeconv`).

R comes from the auxiliary SDP $\max\mathrm{tr}(MX)$ with $M = I - w\sum_iA_i$, under the
same constraints (`builder/trace_bound.py`). Take any dual point with $\lambda_i\ge0$ and
$S = \lambda_QQ+\sum_i\lambda_iA_i-M\succeq-\epsilon I$. Then

$$
\mathrm{tr}(MX)\le\lambda_Q/(1-\epsilon)\quad\text{for every feasible } X .
$$

That gives R = 2300 at 400 px (λ_Q = 2277.907, rounded up) and R = 3100 at 1,600 px. [D,
re-derived. The ε comes from float64 `eigvalsh` with a 1e-9 relative margin and is **not**
proven by a certifier (docs/correctness-audit.md, issue 6). That matters only for
certificates with $y_\mu>0$. The headline 0.97864405 and 0.9747946 have $y_\mu=0$.]

The weighted-identity idea, a small $w$ on the LP block, failed its falsifier. The aux
optimum has $\mathrm{tr}X = 2277.9$, made of $\alpha^2 = 1769.6$ and a field part of 508, with
slack sum 3e-7. So $R_w = R$ (docs/g1-weighted-identity.md).

**Larger squares (2/3 λ: 1,560 px; 1 λ: 3,660 px).** The purity relaxation has recession
directions $D\succeq0$ with $\mathrm{tr}(QD)=0$ and $\mathrm{tr}(A_iD)\le0$.

The repo's claim is that every dual-feasible $F$ is then singular. Proof: $0\preceq P\preceq Q$
gives $\mathrm{tr}(PD)=0$, so $\mathrm{tr}(FD) = \sum\lambda_i\mathrm{tr}(A_iD)\le0$, hence
$FD=0$ (docs/modeconv-frontier.md, "Why the purity relaxation has no trace bound"). [D;
re-derived and correct.] With $FD = 0$ there is no finite R and no strictly feasible dual.

Two families of recession directions occur:
- **Near-blockers** (α ≠ 0, $z_t\to0$). Blocker designs force $R\ge1.0\times10^5$ at 1,560 px.
- **Gain directions** (α = 0). These come from the per-coordinate θ′.

Two constraints close them:
- **Phase equality.** Removes the gain directions.
- **Transmission floor** $\alpha^2\le K = 1/(\tau P_{\rm ref})$. $P_{\rm ref}$ is the straight
  waveguide's $\|Wz_t\|^2$. The floor holds for every design with $T\ge\tau$.

**The stored-energy cap (1 λ only).** A third family survives the phase equality and the
floor: unexcited, with no output, and lossless on aggregate. These are high-Q resonances.
Real designs reach $S = \|y\|^2/\|z_t\|^2 = 94{,}765$ and still rising at T ≥ 0.1, against 43
at 2/3 λ (`research/modeconv/stored_energy.py`). The repo adds

$$
\|y\|^2\le M\|z_t\|^2\quad(\text{the linear row }\mathrm{tr}(E_yX)\le M),
$$

which defines a design class. The 1 λ ceilings therefore read "for designs with $T\ge\tau$
and $S\le M$". Examples: 0.99957198 at λ/20, τ = 0.1, M = 1000; 0.99955531 at λ/60 with
3,660 px. The ceiling rises with M: 0.99965 at 1e4, and 0.99994 at 1e5. The best designs
have S = 5–117 (docs/modeconv-frontier.md). A broadband objective was tested as a physical
replacement for the cap. It cannot work, because a single-frequency recession direction
placed in one diagonal block satisfies every cross-frequency row.

**Decision, 2026-11-04.** The mode converter is parked, and the project pushes the emitter.
The stated reasons (docs/modeconv-frontier.md, "Where this stands"):
- purity has no zero-free denominator;
- the capped ceilings are conditional on a design class a reviewer can call arbitrary;
- purity is a weak engineering metric;
- the LDOS problem needs no design-class conditions, is larger, and has a published,
  checkable competitor.

The recommended restart is a bound on converted power, which has no zero denominator. The
doc rates the no-ceiling result at about 85% and the conditional ceilings at about 60%.

---

## 5. Physical-model caveats an auditor should weigh

1. **2D, not 3D.** Both problems are 2D scalar.
   - LDOS is the TM line-source LDOS: an infinitely long line current along z in a
     z-invariant structure. Real emitters are 3D point dipoles. Their LDOS, Purcell scaling
     with size, and radiation loss differ.
   - The mode converter is a 2D slab model with a free-space Hankel kernel.
   - No 3D instance exists. The 3D slab is listed as future work (HANDOFF.md, "Direction";
     docs/sparse-ldos-ipm.md, "3D thin slab (estimate)").
2. **The material is not silicon.** χ = 5 means ε = 6, index about 2.45 (close to TiO₂ or
   diamond). Silicon near 1.55 µm has ε ≈ 12.1, χ ≈ 11.1. The bound and the design ladder
   both scale strongly with contrast. At 1λ, Re χ = 4 gives 3.1317 against 4.5733 at Re χ = 5
   (docs/correctness-audit.md, knob table). docs/design-floors.md mislabels χ = 5 as silicon.
   The mode converter uses contrast 10 (ε = 11), which is close to silicon.
3. **Single frequency, idealized loss.**
   - Each LDOS bound is at one ω with a fixed small Im χ. At Im χ 1e-4 the bound grows to 205
     (2λ) and 687 (3λ), driven by loss-limited resonances. Real designs at 2λ and 3λ reach
     only 24.4 and 75.0. The gap is about 9× (docs/design-floors.md).
   - Real emitters have finite linewidth. Princeton's earlier work (2209.08668) uses source
     bandwidth for this reason. A single-frequency bound at Im χ 1e-4 says little about a
     broadband device.
   - No dispersion and no fabrication constraints (minimum feature size) are modeled. The
     bounds hold for every pixel pattern, so they are valid but can be loose for
     manufacturable sets.
4. **Grid resolution changes the physics at the percent level, and the certificates are
   precise to 1e-7.** Concrete numbers:
   - LDOS, one fixed design, λ/40 → λ/80 → λ/160 → λ/320: 1.6272, 1.6001, 1.5886, 1.5832.
     That is first-order convergence. The continuum limit is about 1.578, 3% below λ/40.
   - LDOS bound, 1λ, Im χ 1e-4: about 5.9 on a λ/20 grid (not converged) against 4.5733 at λ/40.
   - The rmath coarse-grid instances (1λ at λ/20, 2λ at λ/10) "change the physics". The
     repo says so and keeps them out of comparisons (docs/r-reduction.md).
   - λ/40 resolves the in-material wavelength $\lambda/\sqrt6\approx0.41\lambda$ with about
     16 cells. λ/60 resolves the mode converter's $\lambda/\sqrt{11}\approx0.30\lambda$ with 18.
   - Mode converter, one design, λ/60 → λ/120 → λ/180 → λ/240: 0.9659, 0.9042, 0.9335,
     0.9352. The purity bound moved from 0.97864 (λ/60) to 0.97479 (λ/120).
   - That 400 → 1,600 px comparison also widens the waveguide by 3.3%. The inclusive
     sampling $|y-0.5|\le0.125$ keeps 15 rows at n = 60 and 31 at n = 120. So the shift mixes
     refinement with a geometry change (docs/correctness-audit.md, issues 2 and 3).
   - The floor-constrained ceilings are steadier: 5e-4 to 1e-3 under 2× refinement, and
     within 4.4e-5 across λ/20–λ/60 for the capped 1λ case (docs/modeconv-frontier.md).
   - Every certified number bounds the discrete model at its grid. No bound-versus-h
     study with Richardson extrapolation exists for LDOS.
5. **What a bound says about a real device.**
   - A certified η is an upper bound on the LDOS enhancement of every binary χ ∈ {0, 5+iImχ}
     pattern on that exact λ/40 square grid, with that source cell, PML and margin, in 2D.
   - It is not a bound on grayscale LDOS designs. It does not bound 3D devices, other
     materials, other grids, or bandwidth-averaged LDOS.
   - Transferring it to a continuum device needs a discretization-error bound that the
     repo does not have. The fixed-design drift is 3–6%.
   - The certified IPM values are the relaxation optimum to about 1e-9 at Im χ 1e-2. How
     close the relaxation is to the true binary optimum is measured only by design floors:
     82–93% of the ceiling at Im χ 1e-2, and 11% at 2λ–3λ, Im χ 1e-4.
6. **Normalization choices that move numbers** (docs/correctness-audit.md, "Choices that
   move the numbers"):
   - the source convention: about 4% per cell at 0.5λ, 15% at 1λ;
   - the source row parity: 10.6% at 1λ;
   - the PML: about 1e-6;
   - the vacuum LDOS on the same grid, which is sound because it converges to ω/8;
   - for G1: the √(1+χ) weight, the output plane at the slab's abrupt end (so the output
     includes the end reflection), the open boundary, and the disc self term.

---

## Audit flags: physics/formulation

1. **The certifier is independent of the builder in code only. It does not check the
   physics.** It reads builder/ldos.py as its spec. So a sign, factor or normalization
   error in the formulation passes certification unchanged.
   - The only independent physics checks are `audit/ldos_forward.py`,
     `audit/g1_forward.py`, `audit/ldos_L1_check.py`, the dolphindes cross-runs and the
     design sandwiches.
   - Re-derive the LDOS QCQP term by term against `ldos.sdp_data` and `sdp_data_sparse`:
     the sign of $-\tfrac12\mathrm{Re}(g\cdot P)$, $g$ unconjugated, the $-E_{i,j}s$ column,
     and the Re/Im alternation.
   - Check the certifier's entry table against it: `certifier/README.md`, "dense-ldos mode",
     the (P_j, P_j), (P_j, u), (s, P_j) and (s, s) entries, and $\phi = -1/(4\rho_{\rm vac})$.
2. **The `scale` and `offset` convention.** η = 1 + scale·cᵀy, with scale ≈ 0.9155 at 0.5λ.
   - The first build got this wrong. A forward solve caught it.
   - HANDOFF.md ("Instance contract notes") and builder/README.md ("SDPA conventions") still
     say scale 1 and offset 0 for every instance.
   - Confirm that every reported LDOS number used `sense` from the instance it certified.
     Some runs used run-local metadata that differs at 1e-16 (correctness-audit issue 10).
   - Confirm that the GCD multiplier map's $\texttt{scale}^3$ and $W=h^2$ factors match.
     They are validated only by the 9-digit reproduction at 1λ (`gcd/make_spec_and_y.py`).
3. **The source-distance convention.** "d = 0.2λ" is implemented as 8 cells to the nearest
   pixel center. The design edge is at 0.1875λ. η moves about 4% per cell at 0.5λ and 15%
   at 1λ. The match to Princeton rests on dolphindes' notebook `int(d/dl)`, not on the
   paper's text (`ldos.build_problem`; docs/g4-ldos-anchor.md, question 1).
4. **Two instance families.** The `offset` family (even $L_c$) and the `axis` family (odd
   $L_c$) differ by 10.6% at 1λ. The tight 7λ run, `field-sym-L281`, is in the axis family.
   The GCD ladder (50.855664 at 7λ) and every Princeton comparison are in the offset family.
   Make sure no claim compares across families (builder/README.md, "Size and source row";
   docs/week-results.md).
5. **The Princeton Fig. 2a 1λ point.** The figure reads about 4.37. Our certified value is
   4.5733, and dolphindes gives 4.5955. The repo concludes that the figure is wrong for the
   stated setup, with confidence 0.9. That conclusion stands on a raster reading
   (`audit/fig2a_*`) and on the public code postdating the figure. An independent reading
   of the figure, or contact with the authors, is the falsifier. Above 1λ the paper's
   values sit 14% above ours, which is consistent.
6. **Mirror reduction.**
   - (a) The residual asymmetry is attributed to LU roundoff. It comes from the asymmetric
     boundary rows of `ldos._deriv` (Neumann-type at index 0, Dirichlet-type at n−1). The
     certifier copies that boundary on purpose. My check reproduces 7.99e-10 in G and
     3.35e-9 in E_i.
   - (b) Dense-mode mirror certificates (`ldos_mirror.py` → `symavg-*`) bound the averaged
     instance. That instance differs from the FDFD model by about 1e-9. The sparse-ldos
     route certifies the unaveraged model.
   - (c) Check that every headline mirror value names which instance it certifies
     (docs/ml-systems-tricks.md, F2; docs/overnight-2026-11-03.md).
7. **The rounded data versus the exact discrete model.** The certificate covers the
   floating-point $G_0$, $E_i$, $\rho_{\rm vac}$ (dense) or $M$, $E_i$, $\rho_{\rm vac}$
   (sparse). Nothing propagates the solve error in $E_i$ (or $G_0$) into the bound. At
   Im χ 1e-4, with $\mathrm{tr}X^\star$ around 1e10 and ε around 1e-12, the sensitivity
   $\|\sum y_i\Delta F_i\|$ could approach the margin. Estimate $\|y\|$ against the
   spot-check error of 9e-15 for the 2λ and 3λ low-loss certificates (205.11629 and
   687.16316).
8. **The normalization row.** Equivalence to $X_{ss}=1$ needs $\sum_j\mathrm{Re}C_j(X) =
   \sum_j\mathrm{Im}C_j(X) = 0$ on the SDP feasible set. That holds because each $C_j$ is an
   equality row. The κ and θ choice affects only R. The certifier proves
   $\lambda_{\min}(F_\nu)$ itself. Verify that `remap_kappa.py` and the GCD converter leave
   $F(y)$ invariant (`build_g4.best_direction`, `ldos_g.kappa_rule`,
   `ipm/remap_kappa.py`).
9. **ε-shift accounting.** Every strict certificate solves $F_0+\varepsilon I$. That is
   valid, but the reported number is the relaxation value plus about $\varepsilon\,\mathrm{tr}X^\star$.
   - 2λ, Im χ 1e-2: 0.054 in η at ε = 1e-8.
   - 3λ, Im χ 1e-4: the run stalled in the primal (pinf 0.28), so the distance to the
     relaxation is unknown.

   Check that "ceiling", "tight" and "relaxation value" are not used interchangeably for
   these rows (docs/l1-ldos-route.md, "Certifying without R"; HANDOFF.md, 2026-11-02
   low-loss line).
10. **The binary-only scope of the LDOS bound.** The pixel equality excludes grayscale
    designs. Confirm that every design floor and sandwich design is strictly binary.
    `ldos_topopt.py` thresholds continuous designs (docs/design-floors.md, "Method").
    The grey designs quoted there, 27 at 2λ and 110 at 3λ, are not covered by the bound.
11. **The G1 factor of 2.** The physics derivation is clean, and a real design violates the
    coded rows. Still, an auditor should rule out a different variable convention in
    PhysicalBounds.jl.
    - Possible conventions: x = (y, α/2), a different sign of G, or the paper's
      θ ∈ [−1, 1] "differential form".
    - Read `construct_sdp.jl` and the paper's App. A next to `modeconv.construct_matrices`.
    - Re-run `builder/design_check.py`.
    - The journal version (ACS Photonics 10(8):2521) was not checked.
12. **The G1 metric is weighted.** Every G1 number bounds the √(1+contrast)-weighted purity,
    under which the modes are not orthogonal. It is not a bound on the mode-2 power
    fraction. No unweighted bound was computed. Any claim of "bound on mode conversion
    efficiency" needs that qualifier (`modeconv.paper_mode_converter`;
    docs/correctness-audit.md, issue 1).
13. **G1 trace bound R.** It rests on float64 `eigvalsh` with a 1e-9 margin and 1% rounding
    headroom. No certified proof backs it. It matters for any certificate with $y_\mu>0$:
    the 0.97864463 row has 5.75e-7 of its value from $R\,y_\mu$. The `-timing` files carry
    a placeholder R = 1e4 (`builder/trace_bound.py`; `g1_trace_bounds.json`; correctness-audit
    claim (d) and issue 6).
14. **The "no purity ceiling below 1" claim is stronger than its proof.** The proof shows
    that recession directions make every dual-feasible $F$ singular. So no strictly
    feasible certificate and no finite R exist. It does not show that the SDP value equals 1.
    The uncertified relaxation value at 1,560 px is about 0.998. A singular exact dual with
    value below 1 can exist and could be proved in exact arithmetic. The accurate statement
    is "not certifiable by either floating-point route" (docs/modeconv-frontier.md, "Where
    this stands" and "Why the purity relaxation has no trace bound"; HANDOFF.md G5a "purity
    alone has only the trivial ceiling 1").
15. **The mode-converter floor and cap ceilings are conditional.**
    - The floor (T ≥ τ) is easy to defend.
    - The cap (S ≤ M) is a modeling choice. The ceiling rises monotonically with M, from
      0.99951 at M = 100 to 0.99994 at 1e5.
    - Any headline number must carry τ and M.
    - The 3,660 px row's trace bound was "not proven at this size". Its R-free certificate
      still stands (docs/modeconv-frontier.md).
16. **Resolution.**
    - Fixed-design drift is 3% for LDOS (λ/40 → λ/320) and up to 6% for G1. That is far
      larger than certificate precision.
    - The G1 400 → 1,600 px step changes the waveguide width by 3.3%.
    - No LDOS bound exists at λ/80 with the same physical geometry.
    - Treat every comparison across grids (λ/20 rmath cases, λ/30–λ/60 mode converter) as
      a comparison between different models (docs/correctness-audit.md, issues 2–3 and
      "Grid and modeling grounding").
17. **The "silicon" labelling and 2D scope.** χ = 5 is not silicon, and the problems are 2D.
    Outward-facing text says otherwise in several places:
    - docs/design-floors.md calls χ = 5 + i Im χ "silicon".
    - site/frontier.html says of the G1 bound: "no pattern of silicon and glass in that
      square can score above it".
    - site/showcase.html and site/frontier.html call the mode-converter pixels "silicon" and
      the gaps "glass".

    The model behind all of these is contrast 10 in a vacuum background (ε = 1, not glass),
    2D, scored by weighted purity, at λ/60. An auditor should check every outward page
    (site/, dash/, docs/friend-note-draft.md) for device-level or material claims that the
    model does not support.

---

# Part 2. The certification math: why a reported number is a proof

Repo: `.`, read at HEAD `1921f31` (2026-11-04).
All paths below are relative to that directory. Code was read, not run; numbers quoted from docs are
marked with their source.

## 0. Summary

- Every reported bound is `certified_physical_bound` from `certifier/` (Rust). The certifier receives an
  instance (SDPA file, dense-LDOS spec + Green's matrix, or sparse field-form spec) and a dual vector y.
  It trusts neither the solver nor the builder. It proves feasibility of a binary64 dual y' (y with one
  coordinate raised) in exact arithmetic, then reports c·y' rounded outward.
- The proof is weak duality. Feasibility is proven from an untrusted factorization (the "witness") plus a
  verified residual bound and Weyl's inequality. Three modes use three witnesses: `file` (real LLᵀ),
  `dense-ldos` (complex LLᴴ), `sparse-ldos` (double-double LDLᴴ of a saddle-point matrix, plus an
  inertia count).
- What the certificate does **not** prove: that the SDP is a valid relaxation of the physical design
  problem, that `sense.scale`/`sense.offset` map the SDP value to the physical figure of merit, that the
  binary64 instance (G, E_inc, ρ_vac, PML arrays, χ) matches the intended physics, or anything about
  discretization error. Those are inputs. Part 1 of the dossier covers them.
- A second checker, `verify2/` (Python), re-proves SDPA certificates and uncorrected sparse-ldos
  certificates through a different argument and different arithmetic. It cannot check corrected
  sparse-ldos certificates. The current 10λ headline 56.40 is corrected, unbundled and single-checker
  (flag 1).

---

## 1. The statement each certificate proves

### 1.1 Common frame

Primal–dual pair (`certifier/README.md`, "Problem form"; HANDOFF "Instance contract notes"):

    (P)  maximize  tr(F_0 X)  subject to  tr(F_i X) = c_i (i = 1..m),  X ⪰ 0
    (D)  minimize  cᵀy        subject to  F(y) = Σ_{i=1..m} y_i F_i − F_0 ⪰ 0

Weak duality: for X feasible in (P) and y with F(y) ⪰ 0,

    tr(F_0 X) = Σ y_i tr(F_i X) − tr(F(y) X) = cᵀy − tr(F(y) X) ≤ cᵀy.

So p* := sup (P) ≤ cᵀy. The physical claim is `physical = scale · cᵀy' + offset`, rounded up when
scale > 0 (upper bound) and down when scale < 0 (`certify.rs::run`, `inputs.rs::Meta::direction`).

The chain from the physical optimum to the printed number is:

    design optimum  ≤  p*(relaxation)  ≤  cᵀy'  ⇒  FOM ≤ scale·cᵀy' + offset ≤ printed decimal

Only the second and last inequalities are proven by the certifier. The first is the Shor-relaxation
argument (rank-one X from any feasible design) and the sense mapping. The certifier takes both as given.

### 1.2 Theorem (file mode, SDPA)

**Inputs.** `X.dat-s`, `X.json` with `identity_direction_index` ν, `sense`, `sdpa_sha256`, and y (text,
.npy float32/64, or .mat v5). Optional trace dual z.

**Checked.** File hash equals `sdpa_sha256`. y finite, length m. 1 ≤ ν ≤ m. c_ν ≥ 0. For every block k:
λ_min(F_ν,k) ≥ d_k > 0 (proven, `certify.rs::run`, "d: verify the identity-direction claim"). Every
matrix value is a strict decimal literal of magnitude 0 or ≥ 2⁻¹⁰²² (`exact.rs::below_normal_range`).

**Conclusion** (`certifier/README.md`, "Guarantee"). Let y' be y with y_ν replaced by
`y_nu_corrected` (binary64). Let F_i be the exact rationals denoted by the decimal text. Then F(y') ⪰ 0
in exact real arithmetic, hence p* ≤ cᵀy'. `certified_objective` = cᵀy' computed in `BigRational`
from the decimal c and the binary64 y', rounded up (`exact.rs::round_up`). `certified_physical_bound`
= scale·cᵀy' + offset with scale and offset read exactly from their decimal text, rounded outward and
printed as a decimal on the safe side that parses back to the same binary64 (`exact.rs::json_directed`).

**Two independent parts, both required** (`certify.rs::run`):

1. Weyl. Prove λ_min(F_k(y)) ≥ l_k and λ_min(F_ν,k) ≥ d_k > 0. Choose t; then, exactly in rationals,
   `λ_min(F_k(y + t e_ν)) ≥ l_k + t d_k ≥ 0` must hold for every k (code refuses "Weyl bound negative").
2. Direct re-check. Re-assemble F(y') at the rounded y' and prove `lower ≥ 0` on every block with the
   same machinery. If it fails after 4 margin boosts (×16 each), refuse.

If every block of F(y) is already proven ≥ 0, y' = y and `correction.applied = false`.

### 1.3 How the correction and R enter the certified objective (exact arithmetic)

File mode (`certify.rs::run`), per attempt with boost = 16^a, a = 0..3:

    τ_k        = boost · (8 · slack_k + 2⁻³⁰ · max|F_k(y)|)          (certify.rs::tau)
    t_need     = max_k (τ_k − l_k) / d_k                              (BigRational)
    y'_ν       = round_up(y_ν + t_need)                               (binary64)
    t_exact    = y'_ν − y_ν  ≥ t_need                                 (BigRational; refused otherwise)
    certified  = Σ_i c_i y_i + c_ν · t_exact                          (BigRational), must be ≥ raw

So the objective increase is exactly `c_ν · t_exact ≈ c_ν (δ + τ)/d` with δ = max(0, −min_k l_k).
`R := c_ν / d` is the "identity-direction cost" the docs talk about (docs/archive/certification-cost.md:
"raises the bound by R * delta"; G1 has F_ν = I on both blocks and c_ν = R = 2300, HANDOFF "Instance
contract notes"). For LDOS, c_ν = κ and d = λ_min(F_ν), so R = κ/λ_min(F_ν), measured 2.6e6 to 1e11
(docs/g6a-dense-certifier.md, E2). The default margin's 2⁻³⁰·max|F| term dominates at large R; that is why
verify2's smaller margin prints lower corrected bounds (docs/correctness-audit.md, "Second certifier":
15.83 vs 5.985 on the same dual) and why dense-ldos has `--margin tight`:
`τ = boost · (4 · slack + 2⁻⁵² · max|F|)` (`dense_certify.rs::tau`).

Dense-ldos uses the same formulas with one block and c = (0, …, 0, κ) (`dense_certify.rs::run`). Its
direct re-check above n = 2048 is a fixed-shift witness at half the proven Weyl bound
(`dense_bound.rs::lower_at_fixed_shift`, called with `round_down(weyl)/2`).

Sparse-ldos (`sparse_certify.rs::run`) has no d and no Weyl step. It searches t directly:

    base   = max(|y_ν|, 1/κ, 2⁻¹⁰²²)
    t_i    = base · 2^(−30 + 4i), i = 0..15, until prove(y_ν' = round_up(y_ν + t_i)) succeeds
    then 6 log-scale bisections between the last failing and the first passing t
    certified = κ y_ν + κ (y'_ν − y_ν) = κ y'_ν        (BigRational, rounded up)

Every accepted y' is proven directly; the search only chooses where to look. Example (10λ ε 1e-7,
docs/certifier-sharpening.md, second review): `c_ν y_ν' = 1e11 × 6.052001746270043e-10 =
60.520017462700431`, physical 1 + 0.9154558311783518 × 60.52… = 56.40340288924479, y_ν raised 1.01 %.

### 1.4 Trace bound and the R-dependence of file-mode bounds

When row ν is a redundant trace row tr(F_ν X) ≤ c_ν = R added by the builder (G1 mode converter), the
file-mode theorem bounds the file's SDP, which includes that row. It bounds the physics SDP (row ν
deleted) only if R really bounds tr(F_ν X) there. `--trace-dual z` proves it
(`certify.rs::prove_trace_bound`, README "Trace bound and R dependence"):

1. Delete diagonal positions where F_ν > 0 and every other F_i (F_0 included) is zero
   (`without_row_nu_slacks`).
2. On what remains, prove λ_min(G_k) ≥ l_k for G = Σ_{i≠ν} z_i F_i − F_ν and λ_min(F_ν,k) ≥ d_k > 0.
3. ρ = max_k max(0, −l_k/d_k) < 1 gives Σ_{i≠ν} z_i F_i ⪰ (1 − ρ) F_ν, hence for every X feasible
   without row ν: `tr(F_ν X) ≤ r_proven = Σ_{i≠ν} c_i z_i / (1 − ρ)` (exact rationals).
4. If r_proven ≤ c_ν and y'_ν ≥ 0: `tr(F_0 X) ≤ Σ_{i≠ν} c_i y'_i + y'_ν tr(F_ν X) ≤ cᵀy'`.

`r_dependence` reports `c_nu_y_nu`, `r_free` (true iff c_ν y'_ν = 0 or metadata declares role
`"constraint"`) and `trace_bound.status`. In dense-ldos and sparse-ldos, row ν is hard-wired as
`"constraint"`: with c = (0,…,0,κ) and pixel rows that are equalities with c_i = 0, tr(F_ν X) = κ reduces
to κ|s|² = κ, the normalization of the problem itself. So those bounds have no R in them.

### 1.5 Theorem (dense-ldos)

**Inputs.** `S.json` (`dense-ldos-v1`), `G.bin` (N×N complex128, sha256 must equal `g_sha256`), y with
m = 2N + 1. Every spec number denotes its nearest binary64; G holds binary64; `sense` is read exactly
(README "dense-ldos mode", "Inputs").

**The instance.** With a_r = y_{2r+1} − y_m w_re, b_r = y_{2r+2} − y_m w_im, γ_r = a_r − i b_r,
φ = −1/(4ρ_vac), the lower triangle of the (N+1)×(N+1) Hermitian F(y) is (README table;
`dense_assemble.rs::Coefs::entry`):

    (r,r):  a_r Re(χ⁻¹ − G_rr) + b_r Im(χ⁻¹ − G_rr)
    (r,c):  −(γ_r G_rc + conj(γ_c G_cr)) / 2
    (s,c):  −conj(γ_c E_c)/2 − φ g_c
    (s,s):  y_m κ

The complex form is equivalent to the real SDPA embedding R(H) used in the G4 files: the map is linear and
injective, R(H) ⪰ 0 ⇔ H ⪰ 0, and λ_min(R(H)) = λ_min(H) by Cauchy interlacing (README, "Complex PSD
equals PSD of the SDPA embedding"). `tests/dense_g4_extract.rs` (ignored) rebuilds every F_0…F_801 of
the G4 SDPA files: pixel matrices bit for bit, F_0 to 2e-19, F_ν to 1.7e-18.

**Conclusion.** F(y'), defined exactly by the binary64 inputs, is PSD; p* ≤ c·y' = κ y'_m, rounded
up; physical bound as in file mode. `r_free` is true.

### 1.6 Theorem (sparse-ldos)

**Inputs.** `S.json` (`sparse-ldos-v1`): the dense spec without G plus the grid (nx, ny, inv_h2, ω²,
1/s PML arrays at integer and half points), design square, source cell. y in dense order, m = 2N + 1.

**The instance.** z = (u, P, s): field on all N_g grid points, polarization on N design pixels,
normalization s. L = ℓ[M, −ω²Π, 0] with M the binary64 Helmholtz matrix computed by the fixed operation
order in `sparse_input.rs::helmholtz` (README "Inputs"), Π the pixel placement, ℓ a power of two. F(y)
has only local entries (README "sparse-ldos mode"; `sparse_bound.rs::assemble`):

    (P_j,P_j): a_j Re χ⁻¹ + b_j Im χ⁻¹      (P_j, u_pix(j)): −γ_j/2
    (s,P_j):  −conj(γ_j E_j)/2               (s, u_src): −φ = 1/(4ρ_vac)        (s,s): y_m κ

On null(L), u = ω² M⁻¹ Π P, and zᴴF(y)z equals the dense form at G = ω²(M⁻¹)[design, design] (I
checked this term by term: the self-term γ_j G_jj |P_j|² of the dense diagonal comes from the Hermitian
part of the (P_j, u_pix(j)) entry).

**Conclusion** (README "Guarantee"; `sparse_certify.rs::run`). F(y') is positive **definite on
null(L)** in exact arithmetic on the binary64 instance. Every X feasible for the field-form SDP has
X ⪰ 0 and L X = 0, so X = Z W Zᴴ with W ⪰ 0 and Z a basis of null(L); then
`tr(F_0 X) = c·y' − tr(Zᴴ F(y') Z W) ≤ c·y' = κ y'_m`. F(y') itself may be indefinite off null(L).
No d, no Weyl; the proof at y' is direct. `r_free` is true.

---

## 2. The three proof engines

### 2.1 File mode: λ_min lower bound of one block (`assemble.rs`, `bound.rs`)

**Assembly** (`assemble.rs::assemble`). A~ = fl(Σ coef_i f_i) entry by entry in fixed order. For an
entry with K nonzero terms:

    |A~_rc − A_rc| ≤ gamma_bound(K+2) · Σ|fl(coef_i f_i)| + (K + 2) · 2⁻¹⁰⁷⁴,   gamma_bound(k) = 2ku

This covers the decimal parse (relative, because sub-2⁻¹⁰²² values are refused), the product, K−1
additions and product underflow. ‖A~ − A‖₂ ≤ `SymNormAcc` = 2·min(Frobenius, max row sum) of the entry
bounds, each square padded by 2⁻¹⁰²² (`exact.rs::SymNormAcc`).

**Diagonal (LP) blocks.** `lower = min_i (a~_ii − err_i)` in rationals (`bound.rs::diagonal`).

**Matrix blocks.** Shift s below an estimate; H~ = fl(A~ − sI); faer LLᵀ of P H~ Pᵀ (dense LLT for
n ≤ 1000 with faer eigensolver estimate; AMD + supernodal sparse LLT with bisection above). Residual
D = LLᵀ − P H~ Pᵀ recomputed in a fixed order (`bound.rs::residual_bound`), with per-entry bound
`gamma_bound(K+2)·(|h_ij| + Σ|l_ik l_jk|) + (K+2)·2⁻¹⁰⁷⁴`, and ‖D‖ ≤ SymNormAcc(|fl D|) +
SymNormAcc(err). Since LLᵀ ⪰ 0, λ_min(H~) ≥ −‖D‖₂. Then (`bound.rs::bound_from_witness`):

    λ_min(A) ≥ s − ‖A~ − A‖₂ − e_shift − ‖D‖₂,      e_shift = 2u·max|h~_jj| + 2⁻¹⁰⁷⁴

evaluated in BigRational and rounded down. faer's factor and eigensolver are untrusted: a wrong factor
only inflates ‖D‖ (test `wrong_witness_never_overstates`).

### 2.2 Dense-ldos (`dense_assemble.rs`, `dense_bound.rs`, `dense_certify.rs`)

**Assembly error model** (`dense_assemble.rs` header and `Coefs::new/entry`). Every input is binary64.
Computed quantities carry bounds: a_r, b_r get `γ₂(|y| + |y_m w|) + 2⁻¹⁰⁷⁴`; χ⁻¹ gets relative
`γ₄ + 4·2⁻¹⁰⁷⁴/|χ|²` with |χ|² forced into [2⁻⁵⁰⁰, 2⁵⁰⁰]; φ gets `γ₁|φ| + 2⁻¹⁰⁷⁴`. A sum of k products
has error `γ_k Σ|x~ z~| + Σ(|x~| e_z + |z~| e_x + e_x e_z) + k·2⁻¹⁰⁷⁴`. ‖A~ − A‖ is the Frobenius norm of
the entry bounds via `frob_bound` (padded, doubled).

**Witness.** faer dense complex LLT of fl(A~ − sI), in place, `Par::rayon`. Untrusted.

**Residual** (`dense_bound.rs::residual`). D = LLᴴ − H~ with H~ regenerated entry by entry from G,
64-term blocks, products rounded once and accumulated with TwoSum into a separate error accumulator.
Rounding of the computed residual is bounded by (README "Residual"):

    ‖fl(D) − D‖₂ ≤ [2u(1 + η) ρ(B) + ‖(2u(|a|₁ + |r|₁))_ij‖_F + n·4n·2⁻¹⁰⁷⁴] · (1 + 8u),
    B = |L||L|ᵀ,   η = 2u + γ_m m u,   m = 4n + 4

ρ(B) ≤ max_i (Bw)_i/w_i for any w > 0 (Collatz–Wielandt), with w from untrusted power iteration and
each pass raised by `1 + gamma_bound(n+2)` plus `n·2⁻¹⁰²²` (`abs_gram_rho`). Bound:
`λ_min(A) ≥ s − ‖A~ − A‖ − e_shift − (‖fl D‖_F + rounding)` in rationals (`bound_at`).

**Shift.** n ≤ 2048: faer eigensolver estimate, gap scale·2⁻⁴⁰ growing ×4. n > 2048: block Krylov
estimate on (LLᴴ)⁻¹, then a walk and up to 48 bisection steps to the Cholesky threshold
(README "Shift and estimate"). The estimate never enters the proof.

### 2.3 Sparse-ldos: the full argument (`sparse_bound.rs`, `sparse_certify.rs`, `dd_ldl.rs`)

**Step 1. Saddle matrix and congruence** (`sparse_bound.rs` module doc). Let E be the selection z ↦ u
(N_g × n) and β a power of two. Define

    K = [[F(y) + β(EᴴL + LᴴE), Lᴴ], [L, 0]]  =  Tᴴ [[F, Lᴴ], [L, 0]] T,   T = [[I, 0], [βE, I]].

(I verified the product: [[F,Lᴴ],[L,0]]T = [[F+βLᴴE, Lᴴ],[L,0]]; Tᴴ· that = [[F+βLᴴE+βEᴴL, Lᴴ],[L,0]].)
T is nonsingular, so K has the inertia of the bordered matrix. Haynsworth/KKT inertia:
`In([[F,Lᴴ],[L,0]]) = In(ZᴴFZ) + (r, r, m_c − r)`, r = rank L, m_c = rows of L = N_g, Z a basis of
null(L). Hence **if K has at least n = N_g + N + 1 positive eigenvalues, ZᴴF(y)Z ≻ 0.** This needs no
assumption on rank L or on M being nonsingular. verify2 proves the needed direction directly
(verify2/README.md, "Lemma", Courant–Fischer on the (m_c + 1)-dimensional subspace {(αz₀, λ)}).
The β term places 2β Re(ℓ M_kk) on each u diagonal, which the unpivoted factorization needs.

Note: if M is singular, (u₀, 0, 0) with M u₀ = 0 lies in null(L) and zᴴFz = 0 (F has no u–u block),
so the count fails and the certificate refuses. A singular operator cannot produce a wrong bound.

**Step 2. Scaling.** ℓ = largest power of two ≤ 1/max_k Σ_j |M_kj|₁ (`row_scale`). Then a diagonal
power-of-two congruence S K S with s_i = 2^−round(½ log₂ max_j|K_ij|) (`equilibrate`, `congruence`).
Each entry and its error bound scale exactly; any entry or bound leaving the normal range is refused
("equilibration left the normal range"). Inertia is preserved (Sylvester).

**Step 3. Assembly** (`sparse_bound.rs::assemble`). K~ in binary64. F entries use dense-ldos's
coefficient error model (`Coefs`). β and L terms are treated as exact (powers of two times binary64);
L-block entries (λ rows) carry zero error. An entry summing k terms adds
`gamma_bound(2k + 4) · Σ|term|₁ + 4k · 2⁻¹⁰⁷⁴`. `err_norm` = SymNormAcc of the per-entry bounds, recomputed
after equilibration. Measured `err_norm`: 2.42e-13 (7λ), 3.50e-13 (10λ) (docs/certifier-sharpening.md).

**Step 4. Shift.** H = fl(K~ − σI), diagonal only (`shifted`). Shift rounding
`e_shift = 2u · max_j |h_jj| + 2⁻¹⁰⁷⁴` (each diagonal subtraction errs ≤ u|fl(·)|).

**Step 5. Witness.** Unpivoted supernodal LDLᴴ of H in double-double (`dd_ldl.rs::factor`), on faer's
symbolic structure for a node ordering: AMD on the grid graph, each grid point's u_k, then P_j, then
λ_k consecutive; s last (`Factorizer::new`). X unit lower, D = d_h + d_l real, X entries pairs
x_h + x_l. Neither faer nor `dd_ldl.rs` is trusted.

**Step 6. Inertia.** X D Xᴴ has the inertia of D (Sylvester; X unit lower, implicit unit diagonal).
`WitnessDd::negatives` counts k with fl(d_kh + d_kl) < 0 or NaN. Under round-to-nearest with gradual
underflow, fl(a + b) has the sign of a + b and is 0 only if a + b = 0. Accept requires
`negatives ≤ m_c`, so X D Xᴴ has ≥ n nonnegative eigenvalues.

**Step 7. Residual** (`residual_entries_dd`, `residual_bound_dd`). R = X D Xᴴ − P H Pᵀ over the filled
pattern plus every stored H entry; any (i, j) not visited is exactly 0 (completeness argument,
docs/certifier-sharpening.md). Per term, with q_a = d_h conj(x_jh) exact by TwoProduct and
b = fl(d_h conj(x_jl) + d_l conj(x_jh)):

    x_i d conj(x_j) = x_ih q_a + x_ih b + x_il q_ah + [x_ih δ + x_il (q_al + b + δ)]

The bracket is omitted and bounded by `ER_term = |x_ih|₁ rest + |x_il|₁(|q_al|₁ + |b|₁ + rest)`,
`rest = 4u(|d_h||x_jl|₁ + |d_l||x_jh|₁) + |d_l||x_jl|₁`. The charged per-entry error is

    err = 2u|v|₁ + 2·( gamma_bound(6N + 16)·((2N + 8) u M + 2 PM) + 2u PM + 2 ER + 32 (N + 1) 2⁻¹⁰⁷⁴ )

with N terms, M = Σ|x_ih|₁|q_a|₁ + |h_ij|₁, PM the moduli of the once-rounded dd products. Code:
`low_err = g·((2N+8)·U·mag + 2·pm) + 2·U·pm + 2·er`, `under = 32(N+1)·TINY`, `e = 2U·r + 2(low_err + under)`
(N counted as `cnt + 1`). Inputs must be finite and below 1e280 in modulus, or refused. Then

    ‖R‖₂ ≤ min( SymNormAcc(|R~|₁) + SymNormAcc(err),  CW bound on ρ(|R~|₁ + err) )

where `spectral_bound` raises each (Aw)_i by `1 + gamma_bound(k+2)` and each quotient by (1 + 4u). Valid
because ‖R‖₂ = ρ(R) ≤ ρ(|R|) ≤ ρ(|R~| + err) for Hermitian R and entrywise |R| ≤ |R~| + err.

**Step 8. Weyl and acceptance** (`attempt(.., true)`):

    total_err = (err_norm + e_shift + ‖R‖_bound) · (1 + 4u);    proven ⇔ negatives ≤ m_c ∧ total_err < σ

Since K − σI = Pᵀ X D Xᴴ P + Δ with ‖Δ‖ ≤ total_err,
`λ_i(K) ≥ λ_i(Pᵀ X D Xᴴ P) + σ − ‖Δ‖ > λ_i(XDXᴴ) ≥ 0` for the top n indices. So K has ≥ n positive
eigenvalues, and step 1 gives ZᴴF(y')Z ≻ 0.

**What this proves, exactly.** It does **not** prove λ_min(F(y)) ≥ −σ, and it gives no quantitative
lower bound on λ_min(ZᴴFZ). σ is the gap that makes the inertia count robust to ‖Δ‖. The JSON's
`shift` and `proof_error_bound` are that gap and that error. The only conclusion is the qualitative
ZᴴF(y')Z ≻ 0, which is all weak duality needs. If F has a negative eigenvalue on null(L), K has m_c + 1
eigenvalues below every σ > 0, so the count fails at every σ and every β (β congruence preserves
inertia), and only the y_ν correction can help.

**Error budget at 10λ** (docs/certifier-sharpening.md, "Where the proof error came from" and "What
dominates now"; saddle size 628,481, factor nnz 62.7M):

| Term | binary64 witness (before 11-03) | double-double witness |
|---|---:|---:|
| σ (uncorrected 10λ duals) | 1.891e-8 / 1.396e-8 | same |
| assembly ‖K~ − K‖ | 3.50e-13 | 3.50e-13 |
| shift rounding | 2.5e-16 | ~same |
| residual evaluation rounding (γ_{6N+16}(2N+8)uM term) | 2.1e-13 | 3.1e-13 |
| factorization backward error ρ(\|R~\|) | 3.085e-8 | ~3e-22 |
| total | 3.085e-8 (margin 0.61) | 6.6e-13 (margin 28,577) |

For the corrected 56.40 certificate: σ 4.5565400183619957e-10, proof error 6.902444596797531e-13,
margin 660 (second review, "Re-certification").

---

## 3. The 2026-11-03/04 changes

### 3.1 Double-double witness (commits 500b11c, e4ce655, 62bffd2; docs/certifier-sharpening.md)

- **Why.** Unpivoted LDLᴴ of K − σI has element growth max_i(|X||D||Xᴴ|)_ii of 4.8e7 (7λ) and 1.5e8
  (10λ), roughly 1/σ. A binary64 witness then has backward error ≈ 3u × growth = 1.56e-8 / 3.085e-8,
  the size of σ itself. The margin scales as σ²/(cu). Mechanism: large u pivot next to small λ pivot at
  separators inside the design region; halving σ raised growth 4.8e7 → 1.8e8. Tried and dropped:
  sign-aware Weyl (λ_max(R) only 2.2× and 1.17× below ρ(|R|)), witness-driven row rescaling, faer's
  cx128 (panics in faer 0.24 generic matmul).
- **What.** `dd_ldl.rs`: left-looking supernodal LDLᴴ, every value hi + lo, Dot2-style accumulation
  (`Acc::mac`), level-scheduled parallelism with fixed per-entry operation order. faer binary64 still
  counts inertia for the shift search.
- **Residual covering low parts.** `residual_entries_dd` and its derivation (section 2.3, step 7).
  Checked by `tests/sparse_dd_residual.rs`: exact-rational recomputation of every entry for 48 random
  witnesses (normalized, adversarial |x_l| up to |x_h|/2, zero low parts; H near or far from XDXᴴ).
  Mutations "err × 1e-3" and "drop ER" fail it.
- **Results.** 13 earlier certificates re-certify to the same printed bound; margins rise (0.5λ
  375 → 10,562; 7λ fast GCD 1.57 → 80,419). New: 7λ ε 1e-5 43.68692110280283 with no correction (was
  4,913,211.9 through a correction); 10λ 67.316660354035563 and 59.632339585071165, 58 s each, 10 GB.

### 3.2 Shift-selection fix (commits 1aedecf, 8374289; docs/certifier-sharpening.md "Shift selection at 10λ")

- **Diagnosis.** The sharper 10λ duals (ε 1e-7 it 25, GCD 55.842; ε 1e-5 warm it 7) were infeasible on
  null(L). `examples/shift_probe.rs`: binary64 and dd counts agree at every probed shift; every shift
  from 3.8e-10 down to −1e-8 shows m_c + 1 negative pivots, −1e-7 shows m_c. So K has exactly one extra
  eigenvalue in [−1e-7, −1e-8), and F(y) one negative eigenvalue on null(L). Raising y_ν by 1 % removes
  it; raising every b_j does not, so the negative direction runs through s. The old correction did
  finish in principle but cost 5 β × 17 factorizations per failed attempt (190 s desktop, 515 s pod).
- **Change** (`sparse_certify.rs::prove`):
  1. Early stop. Before the sweep at each β, count at σ_min = scale·2⁻⁵² in binary64; if that exceeds
     m_c, count again in double-double (`negatives_dd`). A dd excess ends the search for this y'
     (`break` out of the β loop) and is recorded as `proof.inertia_excess`.
  2. `shift_dd`. If binary64 fails at σ_min but dd passes, choose σ by dd counts: the largest grid
     shift scale·2⁻²⁰ if it passes, else 5 log-bisections toward σ_min. Otherwise `shift_b64` (17 grid
     shifts scale·2^(−20−2j), then 5 bisections).
  3. Skip σ ≤ `err_norm`: `if sigma <= sad.err_norm { break; }` before each dd attempt (up to
     `DD_RETRIES = 2` drops by 16).
- **Why soundness is unchanged.** Counts and `shift_dd` return only numbers that choose σ or end a
  search. Acceptance is still `attempt(&sad, f, σ, true)`, which re-factors fl(K~ − σI), recounts and
  recomputes the residual at the very coefficient vector being certified. A wrong stop costs a larger
  correction or a refusal. Completeness argument for the stop: the count of eigenvalues below σ is
  monotone in σ; K(β) is congruent across β; an excess at σ_min could only be a positive eigenvalue
  below σ_min ≈ 2.2e-16·scale, which no proof can certify anyway because every proven σ exceeds the
  assembly error (~1e-13).
- **Cost.** Failed attempt 11 s (one binary64 + one dd factorization) instead of 190 s; successful
  attempt 66 s. 10λ ε 1e-7 certifies **56.40340288924479** (13 attempts, 321 s); ε 1e-5 warm it 7
  certifies 56.55681726246573.

### 3.3 First independent review (2026-11-03, of 500b11c/e4ce655/62bffd2)

Verdict "sound with caveats". The two 10λ certificates reproduce bit for bit from `git archive` of
62bffd2 (source hash 5ef66954…). Findings:

1. (Low) Per-entry bound charges underflow as 2⁻¹⁰⁷⁴ per product but misses underflow inside a factor
   that is multiplied again (q = d conj(x) underflows, then × x_ik up to 1e280; same for b and d_l x_l in
   `rest`). Test `dd_residual_underflow_gap_stays_far_below_any_shift`: entry exceeds its bound by
   6.9e-44. Bound on the gap: ≲ n² × 5e-43 = 2e-31 at n = 628,481, far below σ > 1e-13. **Not fixed**;
   suggested fixes: refuse witness values below ~2⁻⁴⁷⁰, or charge c·2⁻¹⁰⁷⁴(1 + |x_ih|₁ + |x_il|₁) per term.
2. (Low) Log line prints the bisection shift, not the proven one. JSON correct.
3. (Info) `residual_entries_dd` does not validate that `inv_perm` is a permutation; a repeated index
   would fold two H rows into one entry and prove a false inequality. Only `factor_dd` builds a
   `WitnessDd`, via the validated `perms()`. **Not fixed** (I confirmed: no check in the function).
4. (Info) Gradual underflow assumed (TwoSum exactness, sign of fl(d_h + d_l)). No dependency sets
   FTZ/DAZ (grep of faer, gemm, pulp, rayon). **No runtime check** (I confirmed: no
   `MIN_POSITIVE / 2.0` assertion in src/).

Explicitly not reviewed: the GCD-iterate → y.npy conversion, **the F(y) entry error model in
`assemble`**, faer's symbolic analysis (only its supernode layout is checked by `factor_dd`).

### 3.4 Second independent review (2026-11-04, of 1aedecf/8374289)

Verdict "sound with caveats"; 56.40340288924479 reproduces bit for bit (source f4f4a005…, JSON equal
apart from timing). Checked: early stop, the σ_min edge case (assembly error exceeds σ_min in every
case: 3.2e-13 vs 3.65e-16 at 10λ and all 18 saddles of the test), `shift_dd` trust boundary, skip rule
(`total_err` already needs σ > err_norm; NaN err_norm skips nothing), the unchanged correction
arithmetic, refusals. Findings:

1. (Low) The early stop trusts the dd count at σ_min, where growth can be ~1e8 larger than at σ ≈ 1e-8,
   so the count has no exactness guarantee there. Completeness only; can enlarge the correction.
2. (Low) Before the review, pipeline tests did not exercise acceptance apart from selection: planting
   `negatives > sad.m_c + 1` in `attempt` passed the existing tests. The new
   `no_shift_or_beta_proves_an_infeasible_dual` catches that mutation.
3. (Info) A β whose chosen σ is ≤ err_norm ends with no log line or `shifts` entry.
4. (Info) y_ν ≤ 0 or 5e-324 refused by equilibration before correction (sound, predates change).
5. (Info) Attempt counts in the doc fit one run only.

New tests (`tests/sparse_tests.rs`): `no_shift_or_beta_proves_an_infeasible_dual` (15 (rel, β) pairs
with an eigenvalue below −1e-11·scale; 31 grid shifts plus σ_min, σ_min/16, err_norm and |λ_extra|;
never proven; no σ found where binary64 and dd counts disagree, so the dd-only path is covered only by
the trust boundary), `early_stop_count_matches_dense_inertia` (8 clear excesses, 6 clear passes),
`extreme_y_nu_through_the_early_stop`.

---

## 4. The second checker, verify2 (`verify2/`)

Written "from the certificate math alone, before anyone on the audit read certifier/ source"
(verify2/README.md). Python + numpy/LAPACK/BLAS + numba.

### 4.1 SDPA mode (`verify2.py`)

- LP blocks: exact `Fraction` from the decimal text.
- Dense blocks: assembly bound `γ_{2K+8} Σ|y_i f~_i| + (K+2)2⁻¹⁰⁷⁴ + 2Σ|y_i|2⁻¹⁰⁷⁴` (covers sub-normal
  decimals, so it accepts what certifier/ refuses); LAPACK Cholesky witness of fl(A~ − sI); residual
  D = LLᵀ − H~ computed **exactly up to a tiny remainder** by Ozaki slicing (4 slices with
  n·2^(2w) ≤ 2⁵³ so every slice product is exact under any dgemm summation order) and Sum2; remainder
  bounded by Cauchy–Schwarz. Bound in `Fraction` with Frobenius norms.
- Correction: t = max_k(−l_k/d_k)(1 + 1e-7), ×16 per retry, then a direct proof of F(y').
- Trusted: IEEE RN in numpy, dgemm computes each output as some ordering of exact products and rounded
  additions (no Strassen; OpenBLAS), Python `Fraction`/`float()` parsing within 2u.

**Agreement** (docs/correctness-audit.md "Second certifier"; HANDOFF audit-fix line): 257 certificates
loaded; every uncorrected one prints the same cᵀy (38/38; later 19/19 headline); corrected ones are lower
under verify2 in 208/219 (smaller margin), higher in 11 badly infeasible duals. 286 file-mode
certificates at n = 801: 256 certify, 29 inputs gone, 1 dense; none refused. verify2 also re-proved
R_proven on the G1 aux SDP (2277.90741 vs certifier 2277.90732; 3014.72951 vs 3014.72692).
Planted: 114 G0 duals, none below the optimum (`test_planted.py`).

### 4.2 Sparse mode (`sparse_ldos.py`, `sparse_kernels.py`; landed 11-03, commits a38710d, 3c3ad05)

Different at every step from certifier/:

- F entries computed exactly in `Fraction`, rounded to double-double (error ≤ u|lo| + 2⁻¹⁰⁷⁴).
- Positivity on null(L) via its own lemma (Courant–Fischer), not Haynsworth.
- Scaling: F balanced alone, λ rows of L to max ~1, u ×2⁻², λ ×2⁶; optional β congruence (default 0).
- Witness: 2×2-node block LDLᴴ in double-double, recursive-bisection nested dissection, with **delayed
  pivots** (nodes whose pivot block has an eigenvalue below 1e-5 moved before s, up to 4 rounds).
- Inertia: exact sign of each 2×2 block determinant, falling back to `Fraction` when |det| is within
  64u of cancellation.
- Residual: every entry summed in double-double with per-entry bound
  `|R~ − R|₁ ≤ 2u²(43W + 3.01P)(1 + 2⁻³⁰)(1 + 4u) + T·2⁻¹⁰⁶⁰`, T < 2²⁰ checked; ‖R‖₂ ≤ max row sum ×
  (1 + 2⁻²⁶). σ from shift-invert Lanczos (SuperLU, untrusted) × 1/2. Final comparison
  `Fraction(σ) > assembly + resid`.
- **No correction.** A y it cannot prove is refused.

**Agreement** (verify2/README.md "Results"; `verify2/results/sparse_gate.jsonl`): all 10 uncorrected
sparse certificates from 0.5λ to 10λ accepted with the same binary64 bound. verify2 margins: 0.5λ 6.3e13,
2λ 6.8e5, 4λ 4.8e4, 5λ 5.3e3, 7λ 137–4.2e3, **10λ ε 3e-4 (67.32) margin 8.12** (σ 6.0e-8, error 7.4e-9),
10λ ε 1e-4 (59.63) margin 109. Planted (`test_sparse_planted.py`): 12/12; the six duals certifier/
certified only through a correction, the negated dual and y_m scaled by 0.5, 0.999, 1 − 1e-6, 0 are
refused by exact count; the two certifier/ certified unchanged certify to the same value.

### 4.3 Where verify2 could not be run or does not apply

- Dense-ldos mode: no verify2 counterpart. Bundles ldos-L3-imchi2-tight (20.694913),
  ldos-L2-imchi4-lowloss (205.1163), ldos-L3-imchi4-lowloss (687.16) are certifier-only.
- Sparse bundles ldos-L1-imchi4-princeton and ldos-L2p5-imchi2-sparse-ipm: never run (bundles/README.md
  "Open work"). The L1 one is also certified in dense mode by certifier/ only.
- Corrected sparse certificates: 10λ 56.40340288924479 and 56.55681726246573. Not run; verify2 needs
  800–1,200 s and its 10λ error bound (5e-10 to 7.4e-9) is at or above σ = 4.6e-10
  (docs/certifier-sharpening.md, "Sharper 10λ results").
- verify2 sparse is not a check inside any bundle; its results live in `results/sparse_gate.jsonl`.

### 4.4 What the agreement does and does not show

For an uncorrected certificate, both checkers print c·y = κ y_m, a function of y alone. "Same binary64
bound" is automatic once both accept. The evidence is that two independent feasibility proofs accept,
and that both refuse the planted infeasible duals. Likewise "sparse = dense bit for bit" (README
conformance table) shows both modes accepted the same y on two slightly different instances (dense uses
the builder's rounded G; sparse uses exact M⁻¹).

---

## 5. Test evidence and bundles

### 5.1 certifier/ tests (`certifier/tests/`, `cargo test --release`; counts from docs/certifier-sharpening.md gates)

- `certify_tests.rs` (13): known answers on Hadamard-conjugated dyadic instances (8×8 max-eig;
  8+4+LP(3); LP with optimum 3/10, not binary64; 2000×2000 sparse); **166 planted bad duals** (below
  optimum by 1e-3, 1e-9, 1e-14, 10, 1e6, one ulp, negated, 1e300, 30 random at 1e-15…1); each certifies at
  or above the exact optimum or refuses; refusals (NaN/±Inf in text/npy/mat, wrong length, bogus ν,
  indefinite F_ν, c_ν < 0, hash, malformed SDPA); `wrong_witness_never_overstates`.
- `audit_fixes.rs` (6): the five audit issues (subnormal decimal certified −1e-24 → now refused; short
  c → refused; printed bound on the safe side; 4ρ_vac overflow refused; R reporting with a miniature G1
  layout, verified trace dual, 60 planted bad trace duals never proving < 2, c_ν below the true trace
  bound refused).
- `cli_tests.rs` (4): byte-identical CLI output across runs; sandwich exit 3; 20,022-row sparse block.
- `dense_tests.rs` (7): dyadic synthetic instances (binary64 exact, checked in rationals); 60 planted
  (57 certify, 3 refuse) + 24 tight-margin; agreement with file mode on the SDPA embedding (1.2e-9 rel);
  determinism across 1/3/8 threads.
- `sparse_dd_residual.rs` (9): exact-rational residual entries (section 3.1), low parts larger than high
  parts, extreme normal scales (1e130 × 1e-150), refusal of NaN/Inf/1e280, product overflow,
  `dd_residual_bound_sees_a_witness_for_a_different_matrix` (H perturbed by 2⁻⁴⁵…2⁻¹⁰, bound within
  [ε, 4ε]), exact pivot signs, underflow gap pinned below 1e-40.
- `sparse_tests.rs` (12): 34×34 grid, 4×4 design; sparse vs dense agreement on strict duals; **30
  planted** (y_m × 0.5, 0.1, 1e-3, 0, −1; 24 random 1e-15…1; negated): an infeasible dual never certifies
  unchanged and every corrected y' is proven by dense-ldos with no correction; thread determinism;
  refusals; `threshold_duals_just_inside_and_outside` (y_m = t*(1 ± 10⁻ᵏ), k = 2..13; outside duals down
  to λ_min = −8e-16 all corrected); `dd_residual_sees_a_shifted_matrix` (residual bound 1.65δ for
  δ = 1e-13…1e-6; dd witness bit-identical on 1 and 4 threads); `badly_scaled_and_extreme_duals_...`
  (14 duals; 9 certified, 5 refused); the three shift-selection tests (section 3.4).
- Ignored: `faer_determinism.rs` (LLT bits vs threads, n = 2000/6000), `dense_g4_extract.rs`,
  `real_l0p5_operator_matches_dense_g` (operator reproduces G4 G to 1e-13), `dense_slack.rs`,
  `dense_experiments.rs`.

### 5.2 Run-level evidence

- 8 planted 0.5λ duals (runs/20261102T200000Z-desktop-sparse-cert/planted): same status, correction and
  value after each change; eigvalsh puts every corrected y' at λ_min ≥ 4.2e-13.
- Re-certification sets: 13 earlier certificates give identical printed bounds after the dd change and
  again after the shift fix (runs/20261104T0550Z-desktop-shift-selection/recert/summary.tsv); 261
  file-mode certificates bit-identical after the audit fixes (HANDOFF 2026-11-02 audit-fix line).
- `check.sh` (11/11 in ~67 s): tight, completion and fast-GCD duals at 0.5λ/1λ solved and certified
  (dense-ldos and sparse-ldos), the stored 1λ dual re-certified in both modes (3.810093995839194), mode
  converter floor case certified R-free with `--trace-dual`. IPM duals must certify with no correction
  within 1e-8 of the reference (check.sh header).

### 5.3 Proof bundles (`bundles/README.md`, `bundles/verify.sh`, `bundles/make_bundle.sh`)

- 21 bundles. Each holds the exact hashed inputs (small in git, large as `<sha256>.<ext>` blobs in a
  tarball), the checker outputs, and `manifest.json`. `verify.sh` re-hashes inputs, re-runs certifier/
  (and verify2 SDPA where listed), compares `{status, certified_physical_bound, certified_objective,
  correction.applied}` exactly, and checks that the certifier's `inputs.*_sha256` are all bundle files.
  `make_bundle.sh` refuses any input whose hash is not one the source certificate recorded; inputs are
  never rebuilt.
- verify2 SDPA checks are inside the 5 SDPA bundles. verify2 sparse checks are external runs.
- Not bundleable (hashed input deleted, rebuild differs): 3λ fast GCD 20.68942204331695 and 4λ fast
  GCD 27.703615913011568 (spec rebuilt on another CPU differs in the 15th digit of `scale`, from sparse
  LU); 4λ tight dense on one H200 27.601783938664042 (10.5 GB G not kept). All three appear in the README
  results table.
- **Not bundled at all:** the current 10λ headline 56.40340288924479 (site/showcase.html,
  docs/week-results.md) and 56.55681726246573. Bundles exist only for 59.63 and 67.32.

---

## 6. Floating-point model and assumptions

| Assumption | Where relied on | Enforced? |
|---|---|---|
| IEEE 754 binary64, round to nearest, for + − × ÷ √ | every bound (`RIGOR` string in certify.rs; README "Trusted base") | Rust semantics; not runtime-checked |
| No FMA contraction or reassociation in trusted code | TwoSum/TwoProduct exactness (`sparse_bound.rs` uses Dekker always), all a priori bounds | Rust never contracts; `dd_ldl.rs::two_prod` uses `mul_add` only under `cfg!(target_feature = "fma")` (witness, untrusted). verify2 numba kernels: `@njit` without `fastmath`; no-contraction not checked |
| Gradual underflow (no FTZ/DAZ) | TwoSum exactness, sign of fl(d_h + d_l), "subtraction exact on underflow" | **Not checked** (review 1, finding 4) |
| Correct decimal parsing (`str::parse::<f64>`) | file-mode parse model | trusted |
| num-bigint / num-rational correct | all final comparisons | trusted |
| Subnormals | SDPA decimals in (0, 2⁻¹⁰²²) refused (`below_normal_range`); dense/sparse spec values define the instance as binary64, product underflow charged with 2⁻¹⁰⁷⁴ terms; equilibration refuses results outside the normal range; dd residual refuses values ≥ 1e280 | Partly; dd underflow-propagation gap (review 1, finding 1) open |
| NaN / Inf | y non-finite refused (`inputs.rs::parse_dual`); spec numbers must be finite (`parse_f64_strict`); overflow in assembly, shift, residual, norm → refused; NaN pivot counted negative; non-finite faer factor → no witness; panics caught → "refused: internal panic" | Yes |
| γ constants | `gamma_bound(k) = 2ku` ≥ γ_k = ku/(1−ku) while ku ≤ 0.01, refused beyond; SymNormAcc ×2 (valid far past 1e9 terms); final sums ×(1 + 4u); CW passes ×(1 + γ(k+2)) and ×(1 + 4u) | Yes |
| faer | 0.24.4 pinned by Cargo.lock, rustc 1.99.0 and nixpkgs d357a2b5 by flake.lock; untrusted (witness, estimates, AMD, symbolic structure) | — |
| Thread determinism | `par.rs::par_map` stores by task index; sparse faer `Par::Seq`; dd_ldl fixed per-entry order (tested 1 vs 4 threads); dense faer LLT `Par::rayon` bit-identical 2–16 threads (ignored test) | Mostly tested; cross-CPU SIMD may change bits (README "Output") |
| Source pinning | `certifier.source_sha256` over `certify.rs::SOURCES` | **`src/dd_ldl.rs` is not in SOURCES** (flag 2) |

---

## Audit flags: certification

Ordered by how much a reported number depends on them.

1. **The 10λ headline 56.40 rests on one checker, through a correction, and has no bundle.**
   site/showcase.html shows 56.40 as "now proven". It is certified only by certifier/ through a 1.01 %
   y_ν correction with early stops. verify2 sparse never corrects and was not run on y'; its 10λ error
   bound (5e-10 to 7.4e-9) is at or above σ = 4.56e-10. No bundle exists (bundles/ has 59.63 and
   67.32 only). *Test:* write y' (y with `y_nu_corrected` from runs/20261104T0550Z-desktop-shift-selection/
   e7-it25/cert.json) to .npy; run `verify2/sparse_ldos.py` on it with a larger `--delay-tol` and
   `--sigma-fraction`; expect acceptance with error < σ. Build a bundle with `make_bundle.sh`.

2. **`certifier.source_sha256` does not cover `src/dd_ldl.rs`.** `certify.rs::SOURCES` lists 18 files;
   `lib.rs` declares 19 modules. A change to the double-double factorization leaves the pinned hash
   unchanged. Soundness is unaffected (the witness is untrusted), but "same source hash ⇒ same
   certificate" and the reviews' bit-for-bit reproduction claims are weaker than stated. *Test:* edit a
   comment in dd_ldl.rs, rebuild, compare `source_sha256`.

3. **The F(y) and K~ assembly error models were never re-derived by a reviewer and have no exact-rational
   test on non-dyadic data.** `dense_assemble.rs::Coefs::{new, entry}` and `sparse_bound.rs::assemble`
   are trusted. Review 1 lists them as "not reviewed". dense_tests uses dyadic instances, where every error
   is zero, so the bounds are never stressed. At 10λ the assembly error is about half the proof error
   (3.5e-13 of 6.6e-13). Margins of 660–80,000 mean only a gross omission would flip a certificate.
   Sub-items: (a) `ell * re` and `beta * re` are assumed exact (powers of two) but not checked for
   subnormal results before equilibration; L entries carry zero error by assumption. (b) the λ-row and
   β terms are tagged kind 0/1 and get no error of their own. *Test:* port the `sparse_dd_residual.rs`
   method: random non-dyadic spec and y, every K~ entry recomputed in BigRational, assert
   |K~ − K| ≤ `entry_err`. Do the same for `Coefs::entry`.

4. **Underflow-propagation gap in the dd residual is open** (review 1, finding 1). The per-entry bound
   misses underflow inside q or b that is multiplied again by x up to 1e280. Bounded at ≲ 2e-31 in ‖R‖
   at 10λ, so it cannot flip a certificate today; it is a proof gap in principle. Neither suggested fix
   was applied. *Look at:* `sparse_bound.rs::{QDd::new, add_term_dd}`; test
   `dd_residual_underflow_gap_stays_far_below_any_shift`.

5. **Gradual underflow is assumed, not checked** (review 1, finding 4). TwoSum exactness and the pivot
   sign test fail under FTZ/DAZ. *Test:* add `assert!(f64::MIN_POSITIVE / 2.0 != 0.0)` at startup; run
   the test suite in a process with MXCSR FTZ|DAZ set (e.g. a small C shim via LD_PRELOAD) and confirm
   whether any planted dual then certifies.

6. **`residual_entries_dd` does not validate `inv_perm`** (review 1, finding 3). It is `pub`. A
   repeated index folds two rows of H and can prove a false inequality. Today only `factor_dd` builds a
   `WitnessDd`, through the validated `perms()`. *Test:* construct a `WitnessDd` with a repeated index
   and a mismatched H; check that the bound comes out below the true residual.

7. **Small unbounded underflow terms in norm bounds.** `sparse_bound.rs::spectral_bound` charges no
   underflow for `a * w[j]` (w ≥ 1e-6). `dense_bound.rs::modulus_up` uses √(re² + im²)(1 + 4u), which
   is not an upper bound when re² + im² underflows (|z| below ~1e-154). Magnitudes are ~n·2⁻¹⁰⁷⁴·1e6.
   *Test:* synthetic residual with subnormal-product entries; compare against exact.

8. **Cross-checker and cross-mode agreement on the printed value is automatic.** For uncorrected
   certificates the printed bound is κ y_m in every mode and in verify2. "Bit for bit" agreement shows
   only that both accepted. Weight the accept/refuse agreement and the planted-dual refusals. Dense and
   sparse also prove slightly different instances (rounded G vs exact M⁻¹).

9. **Common-mode inputs and semantics.** verify2 sparse was written from certifier/README.md's entry
   table and reads the same spec. Both trust `sense`, E_inc, ρ_vac, χ, κ and the PML arrays. For the GCD
   route the spec is written by `gcd/make_spec_and_y.py`, the same script that converts the solver's
   multipliers into y. It sets `sense.scale = 1/max|E_inc[pix]|` and `rho_vac = scale²·P_vac` from a
   scipy sparse solve. No checker verifies that `sense` matches E_inc and ρ_vac. The G4 history (scale
   0.915456 bug found by an FDFD check, HANDOFF 2026-11-02 CORRECTION) shows the impact of a wrong
   `sense`. *Test:* recompute E_inc, ρ_vac and scale from the grid description with an independent
   solver at 0.5λ–10λ and compare with every bundled spec. Dump M from `sparse_input.rs::helmholtz` and
   verify2 `operator_m` on the same spec and compare bitwise.

10. **R-dependence is not attested inside the SDPA bundles.** modeconv-60x96, -phase and
    -published-code certificates print `r_free: false`, `row_nu_role: "undeclared"`,
    `trace_bound: "not checked"`, with c_ν y'_ν = 1.4e-10, 1.9e-10 and 5.6e-7. R = 2300 was proven
    (r_proven 2277.90732) by `--trace-dual` in runs/20261102T185043Z-desktop-certifier-audit-fixes, but
    the bundles do not carry the trace dual. ldos-L0p5-imchi4-lowloss prints `r_free: false` with
    c_ν y_ν = 0.71, although ν is the G4 normalization row; the instance JSON lacks
    `identity_direction_role: "constraint"`. *Test:* add the aux trace dual as a bundle input and
    `--trace-dual {z}` to the check; add the role to the G4 metadata and re-record.

11. **File-mode `r_free` trusts the metadata role.** `identity_direction_role: "constraint"` sets
    `r_free: true` with no check that row ν is a constraint of the physics. A builder that declares a
    trace row as "constraint" gets an R-free label. *Look at:* `certify.rs::r_dependence`.

12. **Early stop and `shift_dd` rely on dd counts at σ_min with no exactness guarantee** (review 2,
    finding 1). This affects only completeness, but the 56.40 run logged 11 early stops (the failed
    first proof plus 10 failed correction attempts, review 2 finding 5), so its 1.01 % may be larger
    than needed. *Test:* re-run the last failing t of the bisection with the
    full five-β binary64 sweep (no early stop) and confirm it still fails.

13. **Stale documentation.** certifier/README.md "Shift and weight" describes the pre-1aedecf search
    (no early stop, no `shift_dd`, no σ ≤ err_norm skip). Its sparse trusted-base list names
    `sparse_bound.rs::residual_bound`, which no longer exists (now `residual_bound_dd`,
    `residual_entries_dd`, `WitnessDd::negatives`). An auditor should read `sparse_certify.rs::prove` and
    `sparse_bound.rs::attempt`, not the README.

14. **Bundle coverage gaps.** `verify.sh` records but never compares `tool_source_sha256`. verify2 sparse
    is not a bundle check. Two sparse bundles (ldos-L1-imchi4-princeton, ldos-L2p5-imchi2-sparse-ipm) have
    no verify2 run. Three README-table numbers cannot be re-checked at all (3λ and 4λ fast GCD, 4λ H200
    dense). The dense-ldos bundles (L3 tight, L2/L3 low loss) have no second checker. The 3λ dense
    tarballs are not built.

15. **Thin independent margin at 67.32.** verify2 proves 10λ ε 3e-4 with margin 8.12 (σ 6.0e-8, error
    7.4e-9). certifier/ has 28,577. A modest under-count in verify2's double-double residual model would
    turn this into a single-checker claim. *Look at:* `verify2/sparse_kernels.py::residual_rowsums` and
    the constants 43 and 3.01.

16. **verify2 kernel arithmetic assumptions are unchecked.** TwoSum and Dekker TwoProduct in
    `sparse_kernels.py` are exact only without FMA contraction and reassociation. numba is used without
    `fastmath` and targets the host CPU (which has FMA). The SDPA mode trusts OpenBLAS dgemm to use no
    Strassen-type algorithm. *Test:* `two_prod.inspect_asm()` / `inspect_llvm()` for `vfmadd` or
    `contract` flags; check two_prod against `Fraction` on 1e6 random inputs from inside an njit loop.

17. **verify2 prints bounds as shortest round-trip floats.** `frac_up`/`frac_down` return binary64 and
    json prints `repr`. The decimal text can sit below the proven binary64 bound by under one ulp. This is
    audit issue 8, fixed in certifier/ only. Matters only if someone reads verify2's decimal as exact.

18. **Cross-CPU reproducibility of printed values.** faer may select different SIMD kernels on another
    CPU (README "Output"). Corrected certificates (modeconv-60x96-published-code) can then print a
    different, equally valid bound, and `verify.sh` would report FAIL. The faer thread-determinism test is
    `#[ignore]`. *Test:* run every bundle on an Intel host and on the AWS pod CPUs.

19. **Scope boundary for Part 1.** Every certificate is a statement about the binary64 discrete instance.
    Model resolution error is 3–6 % (docs/correctness-audit.md issue 2), far above certificate precision
    (1e-7 to 1e-15). The G1 figure of merit is a weighted, non-orthogonal metric (issue 1). The certifier
    cannot detect either.

---

# Part 3: Solvers and algorithms

Repo: `.` (HEAD 1921f31 at the time of writing).
Paths below are relative to that directory. "Measured" means a run directory or trace exists.
"Projected" means a model or extrapolation. Each number is labeled where the source doc labels it.

## 0. Trust model and what a solver can still bias

The solvers produce a dual vector `y` (SDPA convention). The independent fp64 certifier
(`certifier/`, Rust) proves the bound that `y` implies, and `verify2/` re-proves many of them.
Nothing a solver does can make an invalid bound pass. A solver bug can only make a bound looser,
make a run fail, or distort the cost and tightness story told around a certified number.

So this part audits three things the certifier cannot see:

1. **Tightness.** How far a certified number sits above the true relaxation value. Early stops,
   the strict shift ε, the GCD subspace, stale ε choices and mismatched reference values all move
   this.
2. **Comparisons.** "GCD is within x% of tight" and "within x% of Princeton" claims. These depend on
   whether the two numbers bound the same instance, and on what the "tight" number really is.
3. **Cost.** Iteration counts, seconds per iteration, scaling exponents and dollar figures, and
   whether each one was measured.

Solver map:

| Route | Files | Formulation it solves | Status |
|---|---|---|---|
| Tight dense IPM | `ipm/ldos_ipm.py` (CPU reference, 317 lines), `ipm/ldos_ipm_gpu.py` (CuPy or NumPy, 1,624 lines) | Dense LDOS Shor SDP, complex Hermitian, n = N + 1 | active |
| Same method on SDPA files | `ipm/sdpa_ipm.py`, `ipm/block_ipm.py` | G1 mode converter (one SDP block plus LP block; mirror two-block) | active, mode converter parked |
| Completion IPM | `completion/cipm.py`, `chordal.py`, `amap.py`, `devops.py`, `field.py`, `mirror.py`, `ooc_cholesky.py` | Same SDP in design-field coordinates, X stored on a chordal extension | active |
| Fast GCD | `gcd/fast.py`, `gcd/fast_gpu.py`, `gcd/fast_setup.py`, `gcd/make_spec_and_y.py` | Princeton's few-constraint dual (restricted pixel multipliers) | active |
| Stock GCD calibration | `gcd/calib_run.py`, `gcd/gcd_run.py`, `gcd/variants.py`, `gcd/calib_*.sh` | dolphindes 759ef85 as published | reference |
| Design floors | `builder/ldos_topopt.py`, `builder/ldos_score.py`, `builder/design_floors.py` | Binary designs scored by FDFD (lower bounds on the true optimum) | active |
| Archived | `archive/solver-rs/`, `archive/culorads/`, `archive/sparse-ipm/`, `archive/g5a/` | Low-rank Burer–Monteiro ALM, cuLoRADS/cuHALLaR, dense-X field IPM, dual scaling | archived (`archive/README.md`) |

## 1. The problem each solver sees

### 1.1 Dense form (ipm/)

`ipm/ldos_ipm.py` docstring and `Problem`. Variables w = (P, s), n = N + 1, N = (40L)² pixels at λ/40.
K = [χ⁻¹I − G, −E] is N × n, with G the dense design Green's matrix and E the incident field.

- Primal: max ⟨F₀, X⟩ s.t. (K X)_jj = 0 (Re and Im for every pixel j), X_ss = 1, X ⪰ 0.
- Dual: min t s.t. S = Herm(diag(γ) K) + t e_s e_sᵀ − F₀ ⪰ 0, with γ = a − i b.
- m = 2N + 1 constraints. Each pixel constraint is Herm(α e_j q_jᴴ) with q_j = K_jᴴ, a rank-2
  matrix living in one row and one column.
- F₀ has only the s row and column: F₀[s, :N] = −g/(4ρ_vac).
- Output conversion (`sdpa_y`): y_{2j−1} = a_j + y_m w_re, y_{2j} = b_j + y_m w_im, y_m = t/κ.
  κ and w come from the spec's normalization block (the identity direction F_ν). κ only
  re-expresses y; `ipm/remap_kappa.py` maps y to another κ without changing F(y).

### 1.2 Strict shift ε (all three solvers)

The IPMs replace F₀ by C = F₀ + εI (`Problem.__init__`, `C[diag] += eps`; GPU `sub_C`).
The dual iterate then satisfies S = A*(y) − F₀ − εI ⪰ 0, so F(y) = A*(y) − F₀ ⪰ εI.

- The certifier proves λ_min(F(y)) > 0 directly and applies no identity correction, so R never
  enters (docs/l1-ldos-route.md, "Certifying without R").
- The price: p_ε* = ⟨F₀, X_ε⟩ + ε tr X_ε ≤ p₀* + ε tr X_ε*. So the certified number sits at most
  ε·tr X* above the unshifted relaxation. The bracket [⟨F₀, X_ε⟩, p_ε*] is what the docs call
  "the relaxation lies in [primal, dual]". That bracket is valid only when X_ε is primal feasible
  (see Audit flags).
- ε must exceed the certifier's proof slack. When the tight runs were made, that slack was
  8e-13 (0.5λ), 3.5e-12 dense / 6e-11 file (1λ) and 3.4e-9 (2λ). That is why the Im χ 1e-2 runs at
  2λ, 3λ and 4λ used ε = 1e-8, 1e-8 and 2e-8. The certifier was sharpened on 2026-11-02 (commit
  with source 6478382b, HANDOFF log line "certifier dense-ldos slack"). Its slack is now about 1e-12
  dense and about 2.6e-13 sparse at 4λ (docs/week-results.md). The low-loss runs were re-solved at
  ε = 1e-12 and 3e-12. The Im χ 1e-2 runs were not re-solved.
- In field form the same shift is ε(UᴴU + e_s e_sᵀ), which equals ε(‖P‖² + s²). It is the same SDP
  (docs/sparse-ldos-ipm.md, "Equivalence with the dense form").
- GCD uses a different shift: the objective gains ε W‖P‖² (dolphindes A0 = −εI in the P basis).
  Every dual point then has Z ⪰ εW·I (docs/gcd-certified-ldos.md). Its cost is ε W‖P*‖².

Measured tr X* and ε cost at Im χ 1e-2 (result.json of each headline run):

| Size | ε | tr X* (internal units) | Certified η | η of X_ε with ε removed (estimate) | Estimated gap, not a proved bracket | Final pinf |
|---|---:|---:|---:|---:|---:|---:|
| 1λ | 1e-10 | about 1.8e5 | 3.8100940 | meets the dual to 1.5e-10 | negligible | 9e-10 |
| 2λ | 1e-8 | 5.9e6 | 12.693391 | 12.639449 | 0.43% | (docs) |
| 3λ | 1e-8 | 1.19e7 | 20.694913 | 20.586207 | 0.53% | 9.8e-6 |
| 4λ | 2e-8 | 1.71e7 | 27.601784 | 27.288633 | 1.15% | 4.8e-5 |

Runs: `runs/20261102T190104Z-H100SXM-l1route-L3-imchi2-eps1e-8-ipm-gpu`,
`runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu`. Low-loss tr X* is 1.05e10 (2λ) and
2.1e10 (3λ), which is why low loss needs ε ≈ 1e-12.

### 1.3 Field form (completion/)

docs/sparse-ldos-ipm.md, "Design-field form". Variables w′ = (E_D, s). The exterior is eliminated
exactly: P = A E_D + a s, with A the 5-point stencil over ω² plus one dense |Q| × |Q| block on the
boundary ring Q (4L − 4 cells). With U = [A a] and v_j = u_j/χ − e_j, the pixel constraint is
conj(u_j·w′)(v_j·w′) = 0.

- Dual slack: S_f(y) = Herm(Uᴴ diag(a − ib) V) + t e_s e_sᵀ − C_f. Its pattern is the 13-point
  stencil plus one dense block on Q ∪ Q₂ ∪ {s} (about 2,240 square at 7λ).
- With T = [[A, a], [0, 1]], S_f(y) = Tᴴ S_d(y) T for the same y. The dense and field SDPs therefore
  have the same feasible y and the same t.
- Checked against the dense instances: max ‖AG − I‖ = 1.9e-14 at 2λ (`builder/ldos_field.py
  --dense-spec`). The IPM duals certify bit-identically in `dense-ldos` and `sparse-ldos` modes
  (HANDOFF 2026-11-02, certifier sparse-ldos line).

### 1.4 GCD form (gcd/)

`gcd/fast.py`, classes `Problem` and `Dual`. dolphindes writes the LDOS QCQP with
A(d) = A0 + Sym(A1 diag(d) A2), A1 = w(c̄Gᴴ − I), A2 = G, where d = Pλ is the pixel multiplier field
and P (n × k) holds the k generalized constraints.

- Dual value: D(λ) = c0 + Re⟨x, S(d)⟩ with x = A(d)⁻¹S(d). It is finite only when A(d) ≻ 0.
  Feasibility is tested by a Cholesky (CPU: CHOLMOD supernodal, which raises on indefinite input;
  GPU: cuDSS LDLᴴ with an inertia count).
- Gradient: ∂D/∂λ = Re(y ∘ conj(2s1 − u)) P with y = A2 x, u = A1ᴴ x. Hessian: 2 Re(F̃ᴴ A⁻¹ F̃).
- Penalty vectors v (minimum eigenvectors of A) add vᴴA⁻¹v, a barrier near the PSD wall.
  dolphindes reports this penalized value. fast.py reports and certifies D(λ) itself.
- Conversion to a certifiable y (`gcd/make_spec_and_y.py`; docs/gcd-certified-ldos.md):
  a_j = W Re d_j/(vac·scale³), b_j = W Im d_j/(vac·scale³), y_m = (η_D − 1)/(scale·κ)·(1 + margin),
  κ = 1e11. The margin (1e-6, later 1e-4 via `MARGIN=1e-4`) inflates the bound by margin·(η_D − 1).
  At 1λ the certificate reproduces the GCD value to 9 digits with no correction.
- Every restricted dual is a full-problem dual (docs/constraint-selection-survey.md, item 1):
  restricting y = Bz is the dual of aggregating the primal constraints. So any z with A(Bz) ≻ 0 is
  a valid bound, and adding columns lowers it monotonically toward the tight value.

## 2. Tight dense IPM (ipm/ldos_ipm.py, ipm/ldos_ipm_gpu.py)

First commit e455ef6 (CPU, 1λ/2λ certified), GPU port d77a4fb, 4λ and waste audit 5c12c64.
Method doc: docs/l1-ldos-route.md. API: ipm/README.md.

### 2.1 Direction: HKM with Mehrotra predictor–corrector

From `solve()` in `ipm/ldos_ipm.py` (the GPU path is algebraically the same):

- Residuals: Rp = b − A(X), Rd = A*(y) − S − C, μ = ⟨X, S⟩/n.
- Schur system: M dy = σμ A(W) − b − A(Herm(X Rd W)) [− A(Hc) in the corrector], with W = S⁻¹ and
  M_ij = Re tr(F_i X F_j W).
- Then dS = A*(dy) + Rd and dX = σμW − X − Herm(X dS W) [− Hc].
- Predictor: σ = 0, no corrector term. Corrector: Hc = Herm(dXa dSa W) (the GPU forms it as
  Herm(dXa Ua) with Ua = dSa W).
- Updates: X ← X + ap dX, S ← S + ad dS, y ← y + ad dy. The step lengths are separate.

### 2.2 Schur complement from the row/column structure

Each pixel constraint lives in one row and one column, so every Schur entry is a sum of four
Hadamard products (`Problem.schur`):

- P1 = K X, P2 = K W, P3 = P1 Kᴴ, P4 = P2 Kᴴ.
- T1 = P1[:, :N] ∘ P2[:, :N]ᵀ, T2 = P3 ∘ W_ppᵀ, T3 = X_pp ∘ P4ᵀ, T4 = T1ᴴ.
- Real blocks (GPU form): RR = Re(T1 + T1ᵀ + T2 + T3)/4, RI = Im(T1 + T1ᵀ − T2 + T3)/4,
  IR = Im(T1 + T1ᵀ + T2 − T3)/4, II = Re(−T1 − T1ᵀ + T2 + T3)/4. The s row and column come from
  u = W[s, :N] ∘ P1[:, s] and v = conj(P2[:, s]) ∘ X[:N, s].
- Cost: four K products and some Hadamard products, about a dozen n³ operations per iteration,
  independent of m = 2N + 1. CSDP took about 8 minutes per iteration at 1λ for comparison
  (docs/l1-ldos-route.md, "Why the interior-point method works").
- This is the DSDP rank-structured Schur idea (Benson–Ye–Zhang 2000; HDSDP). `ipm/tests/` checks
  every operator against brute-force traces.
- The Schur matrix is real, (2N + 1)², about 2 matrix units: 21 GB at 4λ, 197 GB at 7λ.
- Factorization: Cholesky, with a fallback regularization reg ∈ {0, 1e-15, 1e-13, 1e-11}·max|diag M|.
  On the GPU it is an in-place cuSOLVER dpotrf on a row-padded buffer, and a failure rebuilds M and
  tries the regularized copies. `schur_reg` is recorded per iteration. It never fired in the 0.5λ,
  1λ and 4λ completion runs (docs/ooc-schur.md, "Facts this rests on").

### 2.3 Step lengths

- `max_step`: the largest a with X + a D ⪰ 0 is −1/λ_min(L⁻¹ D L⁻ᴴ), with L the Cholesky factor.
- n < 2,500 on the CPU: explicit eigvalsh. Larger or on the GPU: Lanczos on the implicit operator
  (two triangular solves and a GEMV per step, no n × n temporary).
  - CPU: scipy `eigsh`, tol 1e-6.
  - GPU (`Backend._lanczos_own`, round 3, commit 6815629): own Lanczos with full
    reorthogonalization, cuBLAS ztrsm, stop at Ritz residual ≤ 1e-6|θ|, warm start from the last Ritz
    vector for the same factor. 9–26 matvecs per call instead of 33.
  - Both return λ − 1e-6|λ| as a safety margin.
- Then a step fraction times the boundary step, and a Cholesky backoff (×0.7, up to 8 tries) if the
  new X or S is not positive definite.
- The Lanczos is approximate. On 41 cells the full solver's warm-started Lanczos missed the extreme
  eigenvalue of the other parity (−8.59 against −10.08 exact) and leaned on the backoff
  (docs/overnight-2026-11-03.md, 07:00Z). This changes the path: 76 iterations (full) against 198
  (mirror, which found it) and 190 (full with exact steps). The certified values agree to 5e-12.

### 2.4 Step rule (SDPT3 port, commit b10b393, 2026-11-04)

`centering()` and `step_fraction()` in `ipm/ldos_ipm.py`, imported by the GPU path and by
`completion/cipm.py`. The mode-converter solvers got the same rule earlier (a22e363).

- σ = min(1, (μ_aff/μ)^e). e = 1 if min(ap, ad) < 1/√3, else max(1, 3 min(ap, ad)²). Once μ ≤ 1e-6,
  e = max(1, min(3, 3 min(ap, ad)²)). The old rule fixed e = 3.
- Step fraction: 0.9 + 0.09 min(ap, ad) of the previous iteration. The old rule fixed 0.95.
- Iterations, old against new (docs/l1-ldos-route.md, "Step rule"): 0.5λ Im χ 1e-2 62 → 39;
  1λ 91 → 52 (CPU reference), 87 → 58 (GPU code on CPU); completion 58 → 40 and 63 → 49;
  0.5λ low loss 75 → 38; 1λ low loss 68 → 71 at strict tol (it hovers at the tol/ptol boundary),
  59 → 51 with `--dstall 1e-8`; 2λ low loss 83 → 79 with `--dstall`.
- Certified values moved ≤ 6e-11 relative at 0.5λ and 1λ. At 2λ low loss the new 205.1162945 is
  1.1e-8 below the old dstall run's 205.1162967.
- Not measured on a GPU at 3λ/4λ low loss. **Every headline certificate at 3λ, 4λ and 7λ GCD was
  produced before b10b393**, and the 7λ completion timing used pre-b10b393 code too
  (docs/week-results.md).

### 2.5 Start points

- Default X₀ = S₀ = 1000·I on the GPU path (`--x0`, `--s0`); 1·I in the CPU reference. y₀ = 0.
  This is an infeasible start.
- Low loss: X₀ = 1e5·I, S₀ = 1e3·I. tr X* at low loss is about 1e10 at 2λ, because only material
  loss penalizes non-radiating patterns. From X₀ = 1000·I the iterates must grow six orders and lose
  centrality: 3λ low loss stalled with steps near 1e-3, and 2λ sat at gap 0.04 after 150 iterations
  for both ε = 1e-10 and 1.5e-8 (docs/l1-ldos-route.md, "Low loss: the stall and its fix").
- The fix is not robust. With X₀ = 1e5·I, 3λ low loss reached gap 6.5e-5 at iteration 105 and then
  stalled in the primal at 120. The same start with ε = 3e-9 stalled at gap 0.04.
- Start variants measured in the waste audit (H100 NVL, 2λ/3λ Im χ 1e-2): SDPT3 infeaspt 74 vs 76
  iterations; centering floor σ ≥ 0.3 69 vs 76 and 97 vs 100; dual-feasible S₀ = c F_ν − C stalls at
  iteration 7 (F_ν spans 2.6e-4 to about 3,000); dual-feasible centered start stalls at 4. All were
  removed in commit 8562029 under the flag rule.
- Warm starts from a smaller L: not tried. The doc argues the central paths of different instances
  are not close.

### 2.6 Residual handling and exactness

GPU path, `solve()` in `ipm/ldos_ipm_gpu.py` (round 1, commit b82eb17):

- The dual residual is held at θ·R0, with R0 = A*(y0) − S0 − C = ra·I + rb·F₀ (diagonal plus the s
  row/column). θ ← θ(1 − ad) at every step. Each new S is built from y as A*(y) − C − θ·R0, never
  accumulated.
- Once a full dual step (ad = 1) sets θ = 0, S = A*(y) − C exactly, and **every later iterate is a
  dual-feasible point with F(y) ⪰ εI up to rounding**. At 1λ iteration 42 already certifies 3.92.
- A first version updated S ← S + ad·dS. After θ reached 0, roundoff accumulated and dinf grew to
  1e-10 at 2λ, raising the 2λ dual by 1.5e-8 relative. It was caught and fixed before any claim
  (docs/l1-ldos-route.md, "Claims checked on the way").
- Rp, A(X) and A*(y) use the stored dense K (`Problem.A`, `Problem.At`; `pr.K` is kept). Only
  Newton-system products go through the FFT operator. In mirror mode, A and A* use dense
  R_b = K[orbits]Q_b blocks.
- W = S⁻¹ comes from cuSOLVER zpotri on a row-padded copy of the factor (round 2, cb85f18; 0.64 →
  0.38 s at 3λ). CPU: `cho_solve` against I.
- `--refine k` (default 0 on the GPU IPM) adds iterative refinement of dy against the exact
  operator.

### 2.7 FFT / Toeplitz plus low-rank K products (`ToeplitzK`, commit b82eb17)

- G = T + U Vᴴ. T is the symmetric block-Toeplitz part, one kernel value per pixel displacement taken
  from the pair nearest the region center and symmetrized for reciprocity. It is applied by
  zero-padded 2D FFTs of size 2L × 2L.
- U Vᴴ = G − T comes from PML reflections, smooth over the region, so it is low rank. It is found at
  startup by a randomized range finder against the dense K, with tail < `--lr-tol` (1e-14)·‖G‖_F.
  Measured rank: 69 (1λ), 104 (2λ), 167 (4λ).
- Startup check (`ToeplitzK.check`) on a random 64-column block: kmul and khmul against GEMM, 2e-15
  (1λ), 4e-15 (2λ), 1.1e-14 (4λ). It caught a conjugation bug (8e-7) on its first run.
- Departure of G from exact Toeplitz: 1.05e-6, 9.0e-7, 8.1e-7 of max|G| at 1λ, 2λ, 3λ
  (`ipm/toeplitz_check.py`).
- The products are equal to the GEMM to roundoff, so FFT does not perturb the Newton system beyond
  1e-14. The certifier uses the exact G regardless.
- The 3λ round-1 timing ran on a partly written G with the remainder rank capped at 128
  (`bench_worker.py --lr-rank-cap`). It was re-timed on the real G (ae819eac) in round 2.

### 2.8 Mixed precision (`--mp-gap g`, rounds 2–4)

- While the relative gap > g (0.99 in use), the three direction GEMMs run in complex64 on TF32
  tensor cores, and the K-product FFTs in complex64 (`mm_tf32`, `ToeplitzK.low`). The low-rank term
  stays fp64. The TF32 CGEMM has relative error 3e-4.
- TF32 for the whole solve stalls with a pinf floor near 3 (2λ, iteration 67). It is only safe far
  from optimal. Iterations above gap 0.99: 60% at 2λ Im χ 1e-2, 40% at 1λ, 10% at 2λ low loss.
- Iteration counts with TF32 swing by a few per code change (1λ: 81, 59, 88). One run is not a trend
  (docs/l1-ldos-route.md, round 4 gates).
- **A name-collision bug** (`low` reused as a triangle flag) silently forced complex64 direction
  GEMMs on every run. Every 2λ solve then stalled at iteration 67. The 6-iteration 1λ iterate-match
  could not catch it. A full 2λ solve did (round 2, "A bug the full solves caught").

### 2.9 Memory modes

- Default: keeps X, S factors between predictor and corrector, K·W, and the Schur factor on the GPU.
- `--lowmem`: recomputes the X and S Cholesky factors (four extra potrf per iteration) and K·W. The
  Schur factor stays on the GPU. Costs about 18% at 3λ (4.31 vs 3.60 s) and leaves 9 GB of margin at
  4λ on the H200 (134.6 GB peak).
- `--schur-host`: the Schur factor in host RAM, two host potrs per iteration. At 2λ under pod CPU
  contention it ran 16 s per iteration against 1.14 s uncontended.
- CUDA managed memory at 1.2× oversubscription (4λ on the H200) ran 2.2× slower. Removed.
- One complex n × n matrix is 16n² bytes: 10.5 GB at 4λ, 98.3 GB at 7λ. The measured 4λ peak is
  about 13 matrix units; the floor with in-place work is about 10 units, so 1.0–1.3 TB at 7λ.

### 2.10 Mirror symmetry (`--mirror`, commit 3ebd2ac)

- Valid only for odd cell counts with the source on the middle row (`--source-row axis`) and a
  mirror-averaged instance (`builder/ldos_mirror.py` writes the exact average of G, E, g). The
  averaged instance is a slightly different problem from the raw FDFD one: the raw asymmetry is
  roundoff, about 2e-10 in field form (completion/README.md). The `axis` and `offset` families are
  different problems and their values are not comparable (builder README; HANDOFF 2026-11-03 line).
- X = Q_e X_e Q_eᵀ + Q_o X_o Q_oᵀ in the even/odd basis. One constraint per orbit. The Schur matrix
  is the sum over the two blocks. Full y: y_j = y_p(j) = ŷ_o/2 for pairs, ŷ_o on the axis
  (`MirrorProblem.full_y`). The constructor asserts the objective is mirror invariant to 1e-12.
- Iterate-match with exact steps: 1e-11 (21 cells, CPU), steps to 1e-12 / y to 2e-13 (41 cells,
  H100), 2e-13 (81 cells). `ipm/mirror_match.py` runs in check.sh and now ignores residual
  differences below 1e-11 and σ below 1e-12.
- Measured gain at 3λ on one H100: 2.04 s against 3.86 s per iteration (1.9×; the prediction was
  ≥ 3×, falsified). The Schur build and Lanczos did not shrink. Pool peak 31.0 vs 55.5 GB.
- `--mirror` supports only the default options (asserts no `--lowmem`, `--schur-host`, `--mp-gap`).

### 2.11 Stopping rules (both IPMs)

- `converged`: gap < tol (1e-9) and dinf < tol and pinf < ptol (1e-8).
- `dual_converged` (`--dstall d`): dinf < tol and the dual objective moved < d relative over 3
  iterations. Used for low loss and for the 3λ/4λ Im χ 1e-2 headline runs (both stopped this way).
  At 2λ low loss `--dstall 1e-8` stops at 83 instead of 97 and raises the bound by 9e-9 relative.
- `stalled`: min(ap, ad) < 1e-3 for 4 consecutive iterations.
- `lost_definiteness`, `schur_not_pd`, `time_limit`.
- Output: `y.npy` is the last iterate. `y_last.npy` is saved every iteration; `--keep-from N` keeps
  every iterate from N on. There is no best-iterate selection in the dense IPM.

### 2.12 Measured iteration counts and per-iteration cost

Iterations (old fixed rule unless noted; docs/l1-ldos-route.md):

| Case | Iterations | Stop |
|---|---:|---|
| 0.5λ Im χ 1e-2 | 62 (39 with SDPT3 rule) | converged |
| 1λ Im χ 1e-2 | 85–87 (52–58 SDPT3) | converged |
| 1λ Im χ 1e-4 | 61–75 | converged |
| 2λ Im χ 1e-2 | 70–76 | converged |
| 2λ Im χ 1e-4, ε 1e-12, X₀ 1e5 | 92–110; 83 with dstall; 79 SDPT3+dstall | dual_converged, final pinf 0.016 |
| 3λ Im χ 1e-2 | 99–100 | dual_converged, pinf 9.8e-6 |
| 3λ Im χ 1e-4, ε 3e-12 | 121 | **stalled**, pinf 0.28, gap 0.37 |
| 4λ Im χ 1e-2 | 95 | dual_converged, pinf 4.8e-5 |
| G1 400 px (sdpa_ipm) | 117 | converged |
| Mode converter 400 px λ/60 | 207 → 61 after the SDPT3 rule (a22e363) | |

Seconds per iteration, all measured:

| Size | n | Hardware | s/iter | Source |
|---|---:|---|---:|---|
| 1λ | 1,601 | CPU 16 threads | 2.2 | l1-ldos-route, cost table |
| 1λ | 1,601 | H100 SXM | 0.17 | same |
| 2λ | 6,401 | CPU 46 threads | 24 | same |
| 2λ | 6,401 | H100 SXM | 1.46 → 0.97 | same, after the Fortran-order fix |
| 3λ | 14,401 | H100 SXM | 11.9 → 9.4 → 9.05 → 4.62 → 4.21 → 3.90 → 3.60 fp64; 2.35 TF32 phase | rounds 0–4 |
| 4λ | 25,601 | H200 `--lowmem` | 83 (the certified run) → 20.3 → 18.5 fp64; 12.15 TF32 phase | rounds 3–4 |
| 4λ | 25,601 | H200 full memory | 17.4 → 15.6 fp64; 9.3 TF32 | round 4 |

The 83 s → 18.5 s drop at 4λ is code change (FFT, potri, in-place Schur, alignment). The certified
4λ run (27.601784) ran the old 83 s code.

## 3. Completion IPM (completion/)

Commits ef6c3c1 (first, CPU), 7c7e166 (device backend, primal guard), 8f69750 and 1adf52d (maps,
device factors), b9a81ca (`leaf` rule), 170e92b (mirror, batched solves, in-place Schur), f67ad3e
(low loss, batched factors, device Lanczos), e62a281 (positions fix), cba9ca9 and b1eceb0 (OOC Schur).
Docs: completion/README.md, docs/overnight-2026-11-03.md, docs/ml-systems-tricks.md, docs/ooc-schur.md.

### 3.1 Method

`completion/cipm.py` docstring. Same HKM + Mehrotra iteration and the same SDPT3 step rule, in
design-field coordinates, after Fukuda–Kojima–Murota–Nakata / SDPA-C:

- **Chordal extension.** One symbolic analysis of the design-field pattern E (13-point stencil plus
  the boundary block) gives a METIS order, postorder and supernodes; E′ is the Cholesky fill of E,
  optionally widened by relaxed amalgamation (`completion/chordal.py`, `Supernodal`). Measured
  extension: about 164–170 entries per row; 1.70× the synthetic factor at 4λ with `leaf`.
- **X stored only on E′.** Wherever the step needs full X, it uses the maximum-determinant
  completion X̂. X̂⁻¹ = L D Lᴴ has the pattern of E′; each supernode's columns of L come from its own
  clique block (`Supernodal.inverse_factor`). Products with X̂ are block triangular solves.
- **S on E.** Factored supernodally on the same structure (`Supernodal.cholesky`).
- Per iteration: one supernodal factor of S, one inverse factor of X̂, a Schur build from 4 solves
  per pixel column, about 10n further solves (right side, predictor, corrector, direction on E′).
  Nothing n × n is formed. The dense objects are the Schur matrix (2N + 1)² and column blocks of
  `--block` right-hand sides.
- Step lengths: primal by clique-block Cholesky/eigvalsh (`max_step_cliques`), dual by CPU Lanczos
  with CHOLMOD (`--device-lanczos` uses the device factor instead; off by default).
- The completion iterates are not the dense iterates (X̂ differs from the dense X). Counts differ:
  0.5λ 58 vs 60, 1λ 63 vs 87, 2λ 58 vs 71, 4λ 68 vs 95 (old rule).

### 3.2 Supernode relaxation rules (`chordal.RELAX`)

| Rule | Merge thresholds (max merged width, allowed explicit-zero share) | 4λ supernodes | Behavior |
|---|---|---:|---|
| `cholmod` | (4, 1.0), (16, 0.8), (48, 0.1), (∞, 0.05) | 3,092 | CPU default; reproduces the CPU path to 9 digits on the GPU |
| `leaf` | (8, 1.0), (32, 0.3), (∞, −1) | 1,724 | merges only small supernodes; GPU default |
| `wide` | (16, 1.0), (64, 0.5), (256, 0.2), (∞, 0.05) | 414 | merges into large cliques; **crawls** |

The wide crawl: at 4λ the wide extension became dual feasible at iteration 46, then from gap 0.025
on its steps fell to 0.01–0.05 with σ near 0.8 (the dense run took 0.37–0.7 at the same gap). It was
stopped at 87 and that dual certifies 27.702512, 0.36% above 27.601784. At 2λ wide crawled to gap
0.06 at 108 iterations, while `cholmod` stopped at 58 and `leaf` at 63. At 1λ wide converged but its
Schur system degraded one iteration after the dual converged (defect 93). Cause attributed to the
merged large cliques (confidence 0.85); why is open (docs/overnight-2026-11-03.md, 09:45Z).

### 3.3 Primal drift, iterative refinement and the primal guard

- The next primal residual is (1 − ap)Rp plus the Newton-solve defect A(dX) − Rp. Unrefined at 0.5λ
  the defect grows from 1e-7 (iteration 50) to 0.5 (58) and pinf follows.
- `--refine 3` (default): while the defect exceeds max(1e-3·pinf, 3e-11), up to 3 steps refine dy
  against the exact operator (one extra pass of solves each). This holds pinf near 1e-10.
- `--pinf-guard 100` (default): once gap < 1e-6, a 100× rise in pinf over its minimum stops the run.
- Every run saves `y_best.npy`, the lowest dual objective among iterates with dinf < 1e-12. If the
  run ends on a guard (any stop other than converged, dual_converged or time_limit), `y.npy` is the
  best iterate.
- At low loss the defect outgrows refinement once the gap is below about 1e-5, and runs end on the
  dual-convergence stop.
- The 4λ completion certificate (27.601783903) stopped on the primal guard at iteration 67, final
  pinf 5.5e-3 (`runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf/result.json`).
- A guard stop writes no `state.npz`, so `--resume` works only after a time-limit stop.

### 3.4 Mirror, batching, in-place Schur

- `--mirror` (completion/mirror.py): even/odd blocks of an odd-cell field instance, U and r
  mirror-averaged first (2e-10 asymmetric). One shared y and Schur matrix with 2N_orbits + 1 rows.
  On by default exactly for `axis` instances.
- `--batch-solves`: small supernodes of each elimination-tree level go through padded batched
  products with inverses of their diagonal blocks plus one sparse scatter. 4λ: 57 steps per sweep
  instead of 1,716. Results move about 1e-15 per solve. It trades flops for launches: on an A10G at
  2λ mirror it ran 12.8 s against 9.0 plain; on the H100 at 4λ solves ran 2.8× faster.
- `--batch-factors`, `--device-lanczos`: reproduce the default to roundoff; lost on the A10G; never
  timed on an H100; off by default.
- `--inplace-schur`: cuSOLVER dpotrf/dpotrs on the Schur matrix with no copy. Needed at 7λ mirror
  (49.5 GB Schur). A failed factorization stops the run (no copy to retry on).
- 4λ on one H100, iterations 1–3, s per iteration: full 39.9, full batched 22.9, mirror 23.2, mirror
  batched 13.9, all modes 11.1 (HANDOFF 2026-11-03 completion line).

### 3.5 Out-of-core Schur Cholesky (`--schur-ooc`, completion/ooc_cholesky.py, docs/ooc-schur.md)

- The lower triangle of M lives in pinned host tile-column panels (105 GB at 10λ mirror, m = 161,203).
- Left-looking factorization by super-panels as wide as the device budget allows: stream each
  factored panel to the left through two buffers (SYRK on the head, GEMM below), then factor the
  super-panel in core (POTRF, TRSM, SYRK, GEMM per tile column). The last super-panel stays on the
  device for the solves. Intensity about W/4 flop per byte; at W ≈ 45,000 that is 7× the H100 link
  balance.
- Solves: forward and backward sweeps; non-resident panels stream (`--ooc-solve device`) or the host
  BLAS applies them (`hybrid`).
- Correctness: 23 CPU checks pass (`completion/check_ooc.py`); the tiled build equals the in-core
  build bit for bit on the CPU. 0.5λ certifies 1.6465721695557 and 1λ 3.8100939958460 with tiny
  tiles on the CPU. On an L4: 23/23 after a stream bug fix (b1eceb0: CuPy rebinds the cuBLAS/cuSOLVER
  handle to its current stream on every call, so library calls ran unordered against the copy
  streams; the first GPU check reported a false "not positive definite").
- **Never run at H100 sizes.** The 10λ numbers are a model (Section 6).

### 3.6 Measured iteration counts and per-iteration cost

| Case | Iterations | s/iter | Hardware | Certified |
|---|---:|---:|---|---|
| 0.5λ | 58 (40 SDPT3) | 0.19 | desktop 4 threads | 1.6465721696 |
| 1λ | 63 (49 SDPT3) | 3.0 | desktop 4 threads | 3.8100939959 |
| 2λ | 58 | 40 | c8a.16xlarge, 8 threads | 12.693390764 |
| 4λ (offset, 160 cells) | 68 | 43.1 mean | H100, `leaf`, no mirror | 27.601783903 (dense: 27.601783939) |
| 4.025λ mirror (161 cells) | 78 | 13.2 (gate) | H100, all modes | 27.747845524 (different instance) |
| 1λ low loss ε 1e-12 | 60 | | CPU | 4.5732850007 (dense at ε 2e-11: 4.5733051352) |
| 2λ low loss ε 1e-12 | 90 | 49 min total | 6 threads | 205.11629419 |
| 2.025λ mirror low loss | 75 | 20 min total | | 217.95470913 (different instance) |
| 4.025λ mirror low loss ε 1e-12 | 72, stopped `schur_not_pd` | about 110 | A10G | **not certified** (assembly error 5.4e-12 > ε) |
| 7λ mirror (281 cells) | 57 (SDPT3), stopped `primal_guard` | 70.6 | H100, `--block 1536`, 72.3 GB peak | **43.623002736** (axis instance; not comparable with GCD's 43.69 on 280 offset cells) |

CPU ladder, c8a.16xlarge 16 threads (docs/overnight-2026-11-03.md, 08:40Z): completion 3.4 / 12.6 /
40 / 93 / 198 s at 1 / 1.5 / 2 / 2.5 / 3λ; memory 0.82–19.1 GB. Fit 1.5λ–3λ: time N^1.99, memory
N^1.49. The dense-X field IPM on the same pod: N^2.33 time, N^1.96 memory. On the CPU the completion
iteration is 94% block solves; the Schur Cholesky is 4.9 of 198 s at 3λ.

7λ phase split (docs/week-results.md): pass_predictor 14.1, schur_build 13.4, backoff 10.7, CPU
Lanczos dual step 6.7, pass_corrector 6.2, pass_rhs 5.6, chol_schur 4.4, step_X 3.4 s. GPU
utilization 66% mean, 28% of seconds under 20%.

## 4. Fast GCD (gcd/)

Commits b5d6b7d (stock dolphindes certified to 7λ), 1d70083 (calibration), 01b1b43 (fast GCD).
Docs: docs/gcd-certified-ldos.md, docs/gcd-calibration.md, docs/gcd-fast.md, docs/week-results.md.

### 4.1 What came from dolphindes

`gcd/DOLPHINDES_LICENSE` (MIT, Copyright (c) 2025 DolphinDes contributors; git
759ef85ab2a29c628a4481619f7b52aff583a50f, dolphindes 0.2.2) lists the adapted code:

- `gcd/gcd_run.py`, `gcd/calib_run.py`, `gcd/fast_setup.py`: `_GaaInv_perimeter`, adapted from
  `maxwell_fdfd.py get_GaaInv`, plus the problem setup from `examples/limits/LDOS_gcd.ipynb`. The
  adaptation solves A⁻¹B only for design columns next to the background; same matrix to 1.6e-14
  (`gcd/test_gaainv.py`); 7λ setup to 19 s.
- `gcd/fast.py`, `gcd/variants.py`: the `run_gcd` loop and its inner solve, from `cvxopt/gcd.py`,
  `cvxopt/optimization.py`, `cvxopt/_base_qcqp.py`. `AltNewtonGD` keeps dolphindes' inner settings
  (opttol 1e-2, min_inner 5, max_restart 1, penalty_ratio 1e-2, penalty_reduction 0.1,
  break_iter_period 20).
- `audit/dolphindes_pixel_dual.py`, `audit/princeton_gcd_psd.py`.

### 4.2 The GCD algorithm (stock)

- Working variables: k multipliers λ on generalized constraints P (n × k); pixel field d = Pλ.
- Each GCD iteration adds two constraints: the max-violation field and the min-eigenvector field
  (PSD penalty direction). Past the cap k, the oldest constraints are merged.
- Inner solve: alternating Newton and gradient steps on D(λ), with penalty vectors at the PSD wall.
- Line search: shrink 0.7× per Cholesky until A(d) ≻ 0 (feasibility), then keep shrinking while the
  value falls. The Newton direction is normalized to unit length. 80 to 300 factorizations per GCD
  iteration; 240 of 301 s inside `_line_search` at 2λ.
- Stop: 5 iterations without improvement. GCD is not monotone, so one uptick ends a run.
- dolphindes draws its starting multipliers at random. The calibration seeds numpy
  (`SEED` env, default 0, in `fast.py main`).

### 4.3 What fast.py changes (docs/gcd-fast.md, "What changed")

1. Assembly: A(d) from one fixed sparse map plus one GEMM on the dense perimeter block of G⁻¹, cost
   independent of k. A_k v, gradient and Hessian columns from two sparse × (n × k) products. With
   `--ls stock --inner alt --batch 0` it reproduces dolphindes to 12 digits at iteration 1 and within
   0.3% at iteration 8 on 1λ, which matches stock's drift against itself.
2. Reports the true dual D(λ), not dolphindes' penalized value. On the same trajectory this alone
   moves 3λ from +1.16% to +0.89% at 70 iterations.
3. `--ls fast`: keeps the feasibility backtracking, replaces the descent backtracking by one cubic
   Hermite fit on the feasible segment (`_fit`). Factorizations per iteration 178 → 70–80.
4. `--inner newton`: Newton every inner step. Inner steps about 38 → 25–30 per GCD iteration.
5. `--batch 15 --batch-mode modes`: 15 extra constraints per iteration, the violation field times
   cos(πa x) cos(πb y) for (a, b) ∈ {0..3}² \ (0, 0).
6. `--gpu` (`gcd/fast_gpu.py`): CuPy arrays; cuDSS factorization through nvmath-python low-level
   bindings, two cached factorization slots.

New constraints are HS-orthonormalized by block classical Gram-Schmidt run twice.

### 4.4 cuDSS backend and its numerical pitfalls

- cuDSS HPD Cholesky hangs on some indefinite matrices at 7λ (a line-search trial point with 6
  negative eigenvalues; `gcd/cudss_hang.py` reproduces). `fast_gpu.py` uses Hermitian LDLᴴ and calls
  A positive definite when the inertia shows n positive eigenvalues, INFO = 0 and NPIVOTS = 0.
- After any failed factorization INFO must be reset to 0, else the next factorization is skipped and
  its solves return NaN.
- Min-eigenvector search: ARPACK on A⁻¹ capped at about 400 single-vector solves, warm-started, then a
  16-column block subspace iteration with Rayleigh–Ritz when the smallest eigenvalues cluster.
- CPU: scikit-sparse 0.4 does not refuse indefinite matrices by default (it can pick simplicial LDLᵀ).
  fast.py analyzes in supernodal mode, which raises.
- Feasibility by inertia count in binary64 is a solver-side decision only. The certifier re-proves.

### 4.5 Nondeterminism

- Stock GCD drifts against itself by about 0.3% at iteration 8 (eigensolver start vectors,
  Gram-Schmidt order; docs/gcd-fast.md).
- Time-limited runs depend on machine load. The 2λ k = 300 run reached 54 iterations (+1.89%) on a
  loaded pod and 109 iterations (+0.29%) on a quiet one. Oversubscription (three BLAS/OpenMP pools)
  made "8-thread" jobs run 23 threads; one 4λ factorization took 0.44–0.48 s against 0.086 s alone.
- The GPU paths (cuDSS, CuPy reductions, random ARPACK/subspace starts) are not documented as
  bit-reproducible. No repeat study of fast GCD on the GPU was found.

### 4.6 ε and margin settings

| Size | Raw dual certifies? | ε used | Notes |
|---|---|---:|---|
| 1λ, 2λ | yes | 0 | 1λ margin 62,000×, 2λ 2.2× (stock) |
| 3λ | yes (fast GCD) | 0 | margin 2.9× at k = 1000 |
| 4λ | no (shift 3–5e-9 vs proof error 8e-9..3e-7, early certifier) | 1e-5; later 1e-7 | ε 1e-7 certifies 27.614351 in 240 s |
| 5λ | no | 1e-5 | |
| 6.5λ, 7λ | no | 1e-4 | 7λ fast: 46.332069, margin 1.57× |
| 7λ | ε 1e-5 GCD value 43.682653 | | certifies only through a correction that overshoots to 4,913,212 |
| 10λ | ε 1e-4 GCD 59.626; ε 3e-4 margin 0.61 | | later certified 59.632 after certifier work; ε 1e-7 and 1e-5 duals at 56.403 / 56.557 certify only through a faster correction search pending review (docs/week-results.md, docs/certifier-sharpening.md) |
| 2λ, Im χ 1e-4 | no at ε 0, 1e-6 | 1e-5 | certifies 389.67 vs tight 205.12 (+90%) |
| 3λ, Im χ 1e-4 | no at ε 0, 1e-6, 1e-5 | | not certifiable |

ε cost measured at 2λ: +4.4% for ε = 1e-4, +51% for ε = 1e-3. 4λ ε sweep (docs/week-results.md):
ε 1e-5 → 27.807655 (+0.75%), 1e-6 → 27.688991 (+0.32%), 1e-7 → 27.614351 (+0.046%), each 240 s,
margin 1e-4, κ 1e11, no correction. The certifier's shift shrinks about 2.5× per decade of ε at 4λ.

Margin: `MARGIN=1e-4` in `gcd/calib_cert.sh` costs 1e-4 relative but avoids most corrections; with
the default 1e-6 one 3λ correction overshot to 89.99. The calibration table used 1e-6; the fast-GCD
and week-results tables used 1e-4.

### 4.7 Calibration against the tight IPM (docs/gcd-calibration.md, docs/gcd-fast.md)

Stock GCD, best certified gap per (L, k) among 79 runs (65 certified), against the tight
certificates 3.8100940, 12.693391, 20.694913, 27.601784 (Im χ 1e-2) and 4.5733051, 205.11629,
687.16316 (Im χ 1e-4). None certified below its reference.

| L | k = 10 | k = 30 | k = 100 | k = 300 | k = 1000 |
|---|---:|---:|---:|---:|---:|
| 1λ | +6.02% | +3.20% | +0.74% | +0.68% | +0.64% |
| 2λ | +12.58% | +7.31% | +1.94% | +0.29% | +2.23% |
| 3λ | +4.61% | +3.66% | +1.96% | +1.16% | not run |
| 4λ ε 1e-5 | +5.15% | +2.96% | +1.88% | +2.08% | not run |
| 1λ Im χ 1e-4 | +43.0% | +22.4% | +1.35% | +1.32% | +0.98% |

- GCD adds 2 constraints per iteration, so a cap k matters only after k/2 iterations. The 2λ k = 1000
  run held 102 constraints at 53 iterations and behaved as k = 100. **The table mixes cap and run
  length.**
- The time column of the source table is "estimated unloaded GCD time": each run's wall time rescaled
  by the unloaded factorization cost over the in-run cost. It is an estimate, not a measurement.
- Cost model: c·I² seconds on 2 threads for I iterations below the cap; c = 0.169, 0.371, 0.916 s at
  2, 3, 4λ (quiet k = 300 runs).
- Variants that lost (each certified): warm-start chain, spatial tiles, damped Newton (6× fewer
  factorizations but stalls), adaptive spatial refinement, diagA (memory only).

Fast GCD (one H100), certified:

| L | Fast GCD | Tight IPM certificate | IPM primal estimate (ε removed) | Above certificate | Above primal estimate |
|---|---:|---:|---:|---:|---:|
| 3λ k = 1000 | 20.689422 | 20.694913 | 20.586207 | −0.027% | +0.50% |
| 4λ ε 1e-5 | 27.703616 | 27.601784 | 27.288633 | +0.37% | +1.52% |
| 4λ ε 1e-7 | 27.614351 | 27.601784 | 27.288633 | +0.046% | +1.19% |
| 7λ ε 1e-4 | 46.332069 | none on this instance | | | |

The restricted interior point on GCD's own basis (research/cgen/rip.py) lands only 0.1–0.3% below
GCD at 1–2λ, so the subspace, not GCD's inner solver, sets most of the gap (confidence 0.8, docs
/constraint-selection-survey.md).

### 4.8 Measured cost

| L | H100 factorization | s/iter | Factorizations/iter | Source |
|---|---:|---:|---:|---|
| 3λ | 0.020 s | 3.6 (k 600), 4.7 (k 1000) | 77–82 | measured |
| 4λ | 0.031 s | 5.8 | 81 | measured |
| 7λ | 0.23–0.26 s | 37 (14 at it 1, 55 at k 600) | 95 | measured |
| 10λ | 0.64 s | 76 mean over 26 it (k ≤ 427) | 92 | measured; 97 at k 600 projected |

CPU unloaded factorization: 0.0036–0.32 s from 1λ to 7λ on 8 threads, about n^1.15; threads do not
speed it up (4λ: 0.10 / 0.086 / 0.088 s on 4 / 8 / 16). 85–94% of stock GCD time is in CHOLMOD.
The 10λ GCD keeps the GPU at 99% utilization at 223 W of 700 (latency-bound cuDSS).

## 5. Design-floor optimizer (builder/ldos_topopt.py, builder/ldos_score.py)

Commit 4feb6cb; doc docs/design-floors.md. Floors are lower bounds on the true design optimum; they
never enter a certificate. They serve as a sanity check (no design may exceed its ceiling) and as a
gap measure.

- Topology optimization on the full FDFD grid. η(ρ) = Im x_s / Im x0_s with x = A(ρ)⁻¹ e_s,
  A = M − ω²χ diag(ρ). One sparse LU per evaluation; adjoint gradient
  dx_s/dρ_j = ω²χ λ_j x_j with λ = A⁻ᵀ e_s.
- Conic density filter (radius 0–3 px), tanh projection at threshold 0.5, β doubling 1 → 1024, one
  L-BFGS-B stage per β; threshold at 0.5; then a pixel-flip polish that keeps a flip only if a fresh
  solve improves η. Starts: uniform 0.5, uniform random, 0.5 plus 10% noise.
- Gradient matches central differences to 1e-7; η matches `ldos.forward_ldos` to 1e-15 on 12 × 12.
- Independent re-scoring (`ldos_score.py`): a fresh sparse FDFD solve, and a dense solve
  E = (I − GD)⁻¹E_i with the certifier's own G, E_i, g files and the spec's scale and ρ_vac. They
  agree to 1e-13 at 1λ and 2λ. The 3λ G was not on the desktop, so 3λ designs are FDFD-scored only.
  The two scorers share `ldos.vacuum_operator`. The scorer exits non-zero if a design exceeds its
  ceiling.
- Results: floor/ceiling 0.93 (1λ), 0.83 (2λ), 0.82 (3λ) at Im χ 1e-2; 0.84, 0.11, 0.11 at Im χ 1e-4.
  At low loss 2λ/3λ the continuous designs reach only 27 and 110, so the factor-9 gap is unattributed
  between optimizer and bound (confidence 0.5 it is mostly optimizer).
- Loss continuation and a grey penalty did worse. Round 2 (β to 1024 and 150 iterations per stage)
  raised the 3λ low-loss floor from 54 to 75, with the two changes not separated.

## 6. Dead ends, with evidence

### 6.1 Low-rank Burer–Monteiro (solver-rs) and cuLoRADS/cuHALLaR

Archived in a6ea37e. Docs: docs/inner-solve-prior-art.md, docs/archive/solver-rs-*.md,
docs/archive/solver-design.md, archive/culorads/CONVENTIONS.md.

- solver-rs: Rust BM-ALM (LoRADS-style) with native complex blocks, f32/f64, CPU and GPU. It
  certified G0, G1 and LDOS 0.5λ (G1 R-free 0.9786440519 via dual recovery plus null-space polish).
  It stalled at LDOS 1λ and at the 1560 px mode converter: every inner L-BFGS solve hit its 4,000-step
  cap, the median grad_rel per 1,000-step block stayed between 1.6 and 57 with no trend, best
  certified at 1λ 152 against the true 3.81.
- Mechanism (docs/inner-solve-prior-art.md, confidence 0.8): a nearly degenerate optimum. At the
  certified IPM duals the first eigenvalue of S(y*) above the rank-X* zeros, relative to λ_max, is
  2.8e-6 (G1 400 px) and 3.7e-6 (LDOS 0.5λ), where solver-rs converges; 1.1e-7 (1λ), 8.6e-10 (2λ,
  floor 7.8e-10), and 4.9e-11 (1560 px, 2,130 of 3,121 below 1e-8) where it stalls. These are the
  inner problem's curvatures along non-radiating directions, so the inner condition number passes
  1e7 at 1λ. Extrapolation to 7λ: 1e-12 to 1e-13 (confidence 0.6).
- Rank is not the blocker: rank 14 converges like 41 at 0.5λ; rank 17 vs 65 made no difference at
  1λ; the stalled 1560 px factor is numerically rank about 27 of 53.
- Other fixes tried and refuted: PrecGD (docs/archive/solver-rs-precgd.md), LoRADS penalty schedule,
  coarse-to-fine starts, adaptive inner caps, LOBPCG for λ_min (157 iterations, 20 s at n 3201).
- cuLoRADS: needs `--phase2Tol 1e-10` and a per-run 1000× dual rescale; defaults certified 83.85 on
  G1 (true 0.9786); it prints "Problem Solved" on hitting its time limit and once at a false objective
  (0.3967, certified 0.99157); all three G5b 1λ runs ended in "Numerical Error"; at 1λ its primal
  crawled 0.31 → 1.89 in 3 hours (optimum 3.81). cuHALLaR crashes on multi-block SDPA and its README
  restricts free use to academic work.
- What replaced them: a Newton step by direct factorization, i.e. the structured IPM, whose iteration
  count does not depend on that gap.

### 6.2 Dense-X sparse field IPM and dual scaling (archive/sparse-ipm, docs/sparse-ldos-ipm.md)

- Dual scaling (DSDP style, `archive/sparse-ipm/proto_ds.py`) was falsified at 0.5λ: from the dense
  optimum pushed 1e-2 into the interior, the gap went 0.86 → 0.015 in 150 iterations (short-step
  rates); potential reduction stalled with the Newton decrement near √3; the DSDP primal bound gave a
  "lower bound" of 17.8 against 0.706 at Schur condition 1e17. Confidence 0.75 no tuning fixes it
  (tr X* = 5.6e3 at 0.5λ makes the dual feasible set very elongated).
- HKM with sparse S and dense X (`sparse_ipm.py`) follows the dense iterates exactly (HKM is
  equivariant under the congruence T) and certified 0.5λ–2.5λ (2.5λ 16.918909). It was archived
  because X and the Schur matrix stay dense: 2.1–229 s per iteration from 1λ to 3λ on 16 threads, 49 GB
  at 3λ, N^2.33 time, N^1.96 memory. The completion IPM takes the same kind of steps in 19 GB at 3λ.
- An open defect at archive time: the field-coordinate primal lost precision late (2λ pinf 1e-6 at
  iteration 50 → 0.96 at 69), and the final 2λ dual's proof margin was 1.06 against 13.1 for the
  dense dual. The completion IPM's refinement and guard address the same drift.

### 6.3 Low-rank IPMs (docs/ml-systems-tricks.md, "F1" and idea 3; commits 8216c7a, c130976)

- Along the 0.5λ dense path X needs ≥ 398 of 401 eigenpairs (1e-6 trace tail) through iteration 52
  (gap 7e-4); it drops to rank 3 only at gap 5e-8. X − μS⁻¹ is also full rank (≥ 386) through gap
  5e-3. At 1λ X needs ≥ 1,583 of 1,601 to gap 1.8e-3 and drops below n/10 only at gap 2.2e-7
  (`runs/20261103T2250Z-c8a.4xlarge-memory-pathspectra-L1`).
- Chiu–Zhang (2407.14013) assume strict complementarity and m ≥ n r* − r*(r*−1)/2, which with
  m ≈ 2n allows r* ≤ 2; the optimum here has rank 3–5 and weak complementarity. Loraine targets the
  opposite regime. Confidence 0.85 that a low-rank IPM cannot follow this path.

### 6.4 Matrix-free and compressed Schur steps (docs/schur-step-lab.md; commits 2365dd3, da4236c, 35eaddf, d3e271e, bfa3eb1)

Desktop only, saved Newton systems at 0.5–2λ.

- Matrix-free PCG on M·v: one M·v costs 0.14–0.25 of a full build on one CPU thread. Diagonal PCG
  needs 13–28 iterations at the first Newton step, 46–101 mid-run, and fails late (> 1,500 at 1λ).
  An oracle deflating the 200 smallest and largest eigenpairs needs 61 at 1λ final. Break-even is
  about 8 M·v per step on CPU and about 2 on the H100. End to end at 1λ: about 393 M·v per step.
  Verdict dead; an independent verifier upheld it.
- HODLR/HSS/H-matrix compression: off-diagonal ranks 10–56% of block size at 1e-6, 27–98% at 1e-10;
  late iterations (cond 1e13) need 1e-10 to 1e-12. A verifier found a projection bug (missing 2^level
  node count) that turned "5–9× smaller at 10λ" into 2.1–4.2× for the compressed bytes, and the
  factored Woodbury form is 3.33× dense at 1λ. Verdict after correction: not worth building.
- HODLR-preconditioned CG: 200–850× slower than direct on one CPU thread; 2,700–29,000× on an H100 by
  cost model. No verifier ran on this track.
- Schur conditioning along the path: 1e2 at iteration 1, 1e4–1e8 mid-run, 1e11–1e15 at the end.

### 6.5 Constraint generation (docs/constraint-selection-survey.md, research/cgen/; commit ee291bb)

- A dual log-barrier IPM on GCD's subspace lands 0.1–0.3% below GCD (1λ 3.8609564 vs 3.8730872;
  3.8403621 vs 3.8486833; 2λ 12.870–12.884 vs 12.895006).
- Column generation from the barrier gains at most 0.27–0.56% (certified 1λ 3.8386762, 3.8392721;
  2λ 12.877096) and is slower per second than stock GCD at k = 300.
- Generation at the end of the path fails: the iterate is on the PSD wall and the k × k Newton matrix
  passes condition 1e16.
- Double precision limits it at 2λ: λ_min(A)/λ_max = 1.4e-15 at GCD's point, ‖AR − I‖ = 4e-5; Newton
  stalls below μN/|D| ≈ 1e-3. Barrier duals near the wall certify only through overshooting
  corrections (1125.34 at 1λ; 28.93 and 33.76 at 2λ).
- Recommendation recorded: keep fast GCD, raise its cap to 1,000–2,000.

### 6.6 Other removed variants (flag rule, commit 8562029 and later)

`--start sdpt3`, `--start dualfeas`, `--sigma-floor`, `--managed`, `--winv potrs`, GPU `eigsh`,
`--schur-copy`, the fixed centering exponent 3 and fraction 0.95, `--tau`. Each has a one-line
reason in docs/l1-ldos-route.md "Solver options".

## 7. Performance numbers that underpin claims

### 7.1 Measured

| Quantity | Value | Source |
|---|---|---|
| ZGEMM throughput, first 3λ profile | 50 TFLOPS, 75% of 67 TFLOPS fp64 peak; 76% of GPU time; GPU busy about 95% | docs/l1-ldos-route.md, nsys profile |
| Direction GEMMs at n = 14,401 | 60% of peak with odd row length; 72% padded to 14,464; 74.5% at n = 14,400 | GEMM row alignment (6a653d0) |
| zpotri / Schur dpotrf / zpotrf at 3λ | 0.368 → 0.324 s / 0.226 → 0.203 s (m 28,801) / 0.106 → 0.099 s | round 4 (fb658dc) |
| One-column ztrsm (Lanczos matvec half) | 1.83 ms, latency-bound | round 4 |
| Lanczos matvec | about 5.4 ms; 9–26 matvecs per call | round 3 |
| Schur dpotrf at m = 79,243 (7λ mirror) | 4.36 s, 38 TFLOPS | docs/ooc-schur.md |
| Dense IPM 3λ → 4λ per-iteration growth | 4.5× against n³'s 5.6× | round 3 |
| Mirror dense IPM gain at 3λ | 1.9× | docs/overnight-2026-11-03.md |
| Completion CPU scaling (1.5–3λ) | time N^1.99, memory N^1.49 | same |
| Dense-X field IPM CPU scaling | time N^2.33, memory N^1.96 (N³ phases still fitting N^2.3–2.7) | docs/sparse-ldos-ipm.md |
| Completion GPU utilization | 48% mean at 4λ gate, 66% at 7λ | docs/week-results.md |
| Completion 4λ → 7λ growth (non-Schur phases) | exponent 1.43 in N | docs/ooc-schur.md |
| Fast GCD factorization growth on H100 | L^3.7 (4→7λ), L^2.7 (7→10λ) | docs/gcd-fast.md |
| Stock GCD cost growth | c·I² in iterations | docs/gcd-calibration.md |
| CPU CHOLMOD factorization | about n^1.15 | same |

### 7.2 Projected (not run)

| Projection | Value | Basis | Source |
|---|---|---|---|
| Dense IPM 7λ on 8 × H200 | $82–133 (round 3), earlier $125–205, $250–410 | n³ scaling from 3λ, 70% parallel efficiency, 80–130 iterations; distributed code does not exist | docs/l1-ldos-route.md |
| Dense IPM 5λ on 2 × H200 | about $17 | same | same |
| 4λ low-loss dense run on one H200 | about $4.5, 50 min | 18.5 s × 95–110 iterations | round 4; not run |
| Completion 7λ full run | 1.5–2.1 h, $10–19 (confidence 0.6 within 1.5×) | 3 timed iterations × 80–110 iterations (the 4λ mirror gate took 78) | docs/week-results.md |
| Earlier completion 7λ projections | about 6 s/iter (refuted, 30× off), then about 180 s/iter | operation counts, then 4λ phases | docs/ml-systems-tricks.md, docs/overnight-2026-11-03.md |
| OOC 10λ | factor 41 s (32 at 50 TFLOPS), solve 3.7–7.4 s, iteration 210–310 s, full run 4.1–9.5 h, $28–65 (confidence 0.5 within 1.5×) | time model; GPU OOC path only run at tiny sizes on an L4; PCIe Gen4 link assumed, not measured | docs/ooc-schur.md |
| Fast GCD 5λ, 6λ, 8λ, 9λ | 11–73 s/iter | interpolated on the factorization power law | docs/gcd-fast.md table |
| Fast GCD 10λ at k = 600 | 97 s/iter | projected from k ≤ 427 | same |
| Stock GCD 7λ, k = 200 | 4.5–9.2 h, $2–4 (confidence 0.6) | c·I² with c scaled by factorization cost | docs/gcd-calibration.md |
| First 3D slab by GCD | about 140 h (confidence 0.4 in the 10 s factorization) | estimated dense surface block | same |
| Mixed-precision Schur on cheap cards | "most iterations on a $1–2/h card" | condition-number profile at 0.5λ | docs/ml-systems-tricks.md |

## Audit flags: solvers

Each flag is a way a result could read tighter, cheaper or more comparable than it is, even though
every certified number is valid. Where to look follows each one.

1. **The "tight" Im χ 1e-2 references at 2λ–4λ carry a 0.4–1.15% ε cost.** The dense IPM solved
   2λ, 3λ and 4λ with ε = 1e-8, 1e-8 and 2e-8. With tr X* = 5.9e6, 1.19e7 and 1.71e7, the certified
   "tight" values sit up to 0.43%, 0.53% and 1.15% above the relaxation value. The completion 4λ
   certificate used the same ε. Those ε values were forced by the certifier's slack at the time
   (3.4e-9 at 2λ). The certifier slack is now about 1e-12, but the Im χ 1e-2 runs were never
   re-solved at small ε. Low loss was re-solved (ε 1e-12, 3e-12). Consequences:
   - "GCD lands within 0.3–2% of the tight ceiling" (HANDOFF "Direction", gcd/README.md,
     docs/gcd-calibration.md) is measured against the top of a bracket up to 1.15% wide. Measured
     against the bottom, fast GCD 4λ ε 1e-7 is +1.19%, not +0.046%. Fast GCD 3λ already certifies
     below the tight certificate (−0.027%), which shows the ε cost is real.
   - The planned tight 7λ run uses ε = 2e-8 (docs/week-results.md "Next"). If tr X* keeps growing,
     the "ruler" at 7λ may be loose by the same order as the GCD gap it is meant to measure.
   - Where: result.json `trace_X`, `eta_primal`, `eta_dual_raw` in
     `runs/20261102T190104Z-H100SXM-l1route-L3-imchi2-eps1e-8-ipm-gpu`,
     `runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu`,
     `runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf`; docs/l1-ldos-route.md
     "Certifying without R"; docs/week-results.md 4λ sweep (proof error 1.6e-13 at 4λ).

2. **"Relaxation lies in [primal, dual]" brackets use primal points that are not feasible.** The
   lower end is ⟨F₀, X_ε⟩, valid only if X_ε is feasible. Final pinf: 3λ 9.8e-6, 4λ 4.8e-5
   (dual_converged stops), completion 4λ 5.5e-3 (primal guard), 2λ low loss 0.016 (and 0.02 for the
   204.849 estimate behind "the gap is at most ~0.13%"), 3λ low loss 0.28 with gap 0.37 (its
   `eta_primal` 313.8 is meaningless). The 3λ low-loss "687.16" has no valid lower bracket at all;
   the docs say so, but the Princeton comparison ("13.8% above") and the GCD low-loss percentages use
   687.16 as if it were the relaxation value. Where: the same result.json files plus
   `runs/20261102T230423Z-H100SXM-l1route-L3-imchi4-eps3e-12-x1e5-ipm-gpu`,
   `runs/20261102T230016Z-H100SXM-l1route-L2-imchi4-eps1e-12-x1e5-ipm-gpu`.

3. **Solvers that stop early make bounds looser, and some headline numbers come from stopped runs.**
   - 3λ low loss stopped on `stalled` at iteration 120 (primal crawl; the X₀ fix "not yet robust at
     3λ"). Its distance to the true value is unknown; the lowest dual objective (iteration 112) is
     5e-4 lower in η and was not certified.
   - Dense IPM runs stop on `dual_converged` (`--dstall`); 2λ low loss gives up 9e-9 relative.
   - The completion IPM returns `y_best` after a guard stop; the 4λ completion run stopped on the
     guard.
   - The wide-extension crawl produced a certified 27.702512 (+0.36%) from a stopped run.
   - GCD time-limited runs on loaded pods stop at fewer iterations; dolphindes' own stop rule ends a
     run on one uptick.
   - Where: `final.stop` in each result.json; docs/l1-ldos-route.md "Low loss"; docs/overnight
     -2026-11-03.md 09:45Z; docs/gcd-calibration.md "Small k keeps creeping".

4. **Calibration comparisons across non-identical instances.**
   - `offset` (even cells) and `axis` (odd cells, mirror-averaged) families are different problems.
     4λ: 27.601784 (160 cells) vs 27.747845 (161 cells). 3λ: 20.694913 (120) vs 20.868937 (121).
     7λ: fast GCD's 46.332069 / 43.69 are on the 280-cell offset instance; the tight 7λ run certified 43.623
     on the 281-cell mirror instance (docs/week-results.md "Tight 7λ result"). No 7λ tightness
     claim exists yet; any future one must use the same instance.
   - Mirror instances are the exact average of G, E, g; the raw instance is asymmetric at about 2e-10.
     The certificate is for the averaged instance.
   - GCD certificates are against a spec built by `gcd/make_spec_and_y.py`'s own copy of the grid,
     PML and source. `builder/check_agree.py` ties it to the builder's spec, but check.sh runs it only
     at 0.5λ and 1λ. The 1λ dual was cross-certified in dense mode. At 2λ–10λ the agreement between
     the GCD spec and the IPM's instance is assumed, not checked. Where: check.sh lines 11 and 145.
   - Reference G files differ by machine: 2λ low loss a010951f (pod) vs a39a4b88 (desktop), 3λ low
     loss rebuilt as 82fd58a7 against ae819eac in one session; the field instance rebuild differs at
     9e-17 between environments. Values agree to about 1e-9, so this matters only for bit-level
     comparisons. Where: docs/l1-ldos-route.md FFT gates note; HANDOFF 2026-11-02 certslack and
     low-loss lines; HANDOFF 2026-11-03 builder source-row line.
   - The 1λ low-loss completion value (4.5732850007, ε 1e-12) and the dense value (4.5733051352,
     ε 2e-11) differ by the ε cost, not by method.

5. **The GCD calibration curve conflates constraint cap, run length and pod load.** Cells are the
   best certified run per (L, k), across runs of different lengths on pods with 4–8× thread
   oversubscription. The k = 1000 2λ cell (+2.23%) is worse than k = 300 (+0.29%) because it ran 53
   iterations. The time column is an estimated unloaded time. Margins differ (1e-6 in the calibration,
   1e-4 in fast GCD). Where: docs/gcd-calibration.md "The curve" and "Where the time goes";
   site/data/gcd-calibration.json (loaded wall times).

6. **Projections presented next to measurements.**
   - "7λ tight fits on one H100 at 65 s per iteration" is 3 iterations of pre-b10b393 code with a
     placeholder normalization. The "$10–19 full run" is a projection.
   - The 10λ OOC numbers are a model; the GPU OOC path has run only on an L4 at 0.5λ and 21 cells.
   - Dense 7λ dollar figures assume distributed dense algebra that does not exist.
   - The fast-GCD cost table interpolates 5λ, 6λ, 8λ, 9λ and projects 10λ at k = 600.
   - The memory-wall note's completion cost model was 30× off; its mirror speedup falsifier fired
     (1.9× against ≥ 3×). Both are recorded honestly, but older projections remain in place in
     several docs.
   - Iteration counts used in projections are trajectory-sensitive: a Lanczos miss changed 41-cell
     counts from 190 to 76; TF32 counts swing by tens of percent; BLAS thread count shifts 0.5λ from
     39 to 43.
   - Where: docs/week-results.md; docs/ooc-schur.md "Time model"; docs/l1-ldos-route.md
     "Projections" (three rounds); docs/gcd-fast.md "Projected cost"; docs/ml-systems-tricks.md
     scorecard.

7. **Stale numbers in derived tables.** docs/design-floors.md divides floors by the old low-loss
   ceilings 219.87 and 699.75. The current certified ceilings are 205.11629 and 687.16316. The ratios
   0.111 and 0.107 become about 0.119 and 0.109. site/data/design-floors.json carries the old
   values (checked: ceiling 219.87253, ratio 0.1108 at 2λ), and builder/design_ceilings.json, which
   the scorer's above-ceiling check reads, holds 219.87253 and 699.7473918972758. The scorer's guard
   therefore checks against the looser ceilings. The l1-ldos-route Result table still lists the 2λ low-loss row as 219.87253 and 3λ low
   loss as "not certified". Where: docs/design-floors.md table and the note under it;
   docs/l1-ldos-route.md "Result".

8. **Precision and approximation inside the Newton system can hide as looseness.** TF32 direction
   GEMMs (3e-4 error), complex64 FFTs, the regularized Schur fallback (up to 1e-11·max diag),
   approximate Lanczos step lengths (1e-6 tolerance, then Cholesky backoff), batched solves (1e-15)
   and the completion's max-determinant X̂ all change the path, not validity. They can cause stalls or
   early stops, which make bounds looser. The silent complex64 bug (round 2) is the proof that such a
   regression can pass short iterate-match checks. Where: `rec["mp"]`, `schur_reg`, `lanczos`,
   `defect` fields in each trace.jsonl; check.sh runs short CPU checks only.

9. **The step-rule change postdates every large certificate.** b10b393 changed iteration counts by
   up to 40% at small sizes and is untested on a GPU at 3λ/4λ low loss. The certified 3λ, 4λ, low-loss
   and 7λ-timing runs all used the old fixed rule. Any audit of iteration-count or cost claims should
   pair each number with its commit. Where: docs/l1-ldos-route.md "Step rule"; docs/week-results.md
   7λ timing note ("predates b10b393").

10. **GPU runs are not bit-reproducible.** The in-core GPU Schur build differs between repeats by
    1.2e-17 of max|M|; step lengths diverge by 1e-6 by about iteration 35; repeat y hashes differ.
    Certified values agree to about 1e-13 at small sizes. No repeat study exists for fast GCD on the
    GPU or for the large dense runs. A reported certified value is one sample from a distribution
    whose width is unmeasured at 3λ and above. (Earlier cuLoRADS G1 runs showed a 5e-5 run-to-run
    spread in certified value.) Where: docs/ooc-schur.md Progress 06:25Z; docs/g3-gpu-type.md.

11. **Princeton and literature comparisons rest on solver choices.** "Princeton's 235 and 782 are
    14.6% and 13.8% above" uses the ε 1e-12 / 3e-12 low-loss certificates; the 3λ one is from a
    stalled run (flag 3). "Fast GCD reports the true dual instead of the penalized value" improves
    numbers relative to stock dolphindes by 0.27 points at 3λ; comparisons with Princeton's published
    GCD values should say whether they used the penalized value. Where: HANDOFF 2026-11-02 low-loss
    re-solve line; docs/gcd-fast.md "What changed" item 2; docs/correctness-audit.md.

12. **Corrections and margins.** Some GCD certificates passed only through the certifier's correction
    (4λ k = 300 at 28.376 against GCD 28.155; 10λ 56.403 / 56.557 pending review). Those are valid if
    the certifier is, but their distance from the solver's value is set by the certifier's search, not
    the solver. The y_m margin (1e-6 or 1e-4) adds a fixed 1e-6–1e-4 relative inflation. Where:
    docs/gcd-calibration.md "4λ carries ε and the certifier's correction"; docs/week-results.md 10λ
    section; docs/certifier-sharpening.md.

---

# Part 4: Results ledger

Repo: `.` (git root is `~/research-notes`), HEAD `1921f31` (2026-11-04 10:26 −0500). All paths below are relative to the bounds directory. Every value was read from a certificate JSON (`certified_physical_bound`) unless marked "doc only". Prose values were checked against those JSONs.

## How to read the tables

- **Size.** The LDOS emitter uses λ/40 pixels: an Lλ square has 40L cells per side, (40L)² pixels, and n = pixels + 1 SDP unknowns. "Offset" instances have an even cell count, which is the Princeton/dolphindes convention. "Axis" (`field-sym-L<odd>`) instances are the mirror-symmetric family and are a different problem. Values across the two families are not comparable (HANDOFF log 2026-11-03, builder source-row).
- **Method.** "Tight dense IPM" is `ipm/ldos_ipm*.py`, one constraint per pixel, with a dense Green's matrix G. "Completion IPM" is `completion/cipm.py`, the same SDP stored on a chordal extension. "Sparse IPM" is the dense-X field IPM, now archived. "Stock GCD" is dolphindes 759ef85 run through `gcd/gcd_run.py` or `gcd/calib_run.py`. "Fast GCD" is `gcd/fast.py`, a rewrite with 15 batched smooth-mode constraints per iteration, a 600–1000 constraint cap, the true dual and a cubic line search. "Mirror" is the even/odd two-block solve on axis instances.
- **ε** is the solver's objective shift that makes the dual strictly feasible. The certificate always bounds the unshifted spec.
- **Certifier hashes** (`certifier.source_sha256`, first 8 hex characters), in time order: `1e3cb43e` (11-01, first build), `dd2c2508` (11-02, dense-ldos, G6a), `6ec1cb6c` (audit-fix build), `8bd3d616` (first sparse-ldos), `34835af0`/`1ee6964c` (GPU-era dense builds), `6478382b` (certslack, compensated dense residual; HANDOFF "Certifier" still names it canonical), `34b399d8` (uncommitted double-double build, 11-03 12:09Z), `5ef66954` (committed double-double, 62bffd2; used to make the bundles), `698317e5` (uncommitted shift-selection build), `f4f4a005` (committed shift selection, 1aedecf), and `8e8f46df` (the recert sweep in `runs/20261104T0550Z-desktop-shift-selection/recert/`). Two bundled certs were made with uncommitted builds (`34b399d8`), and the committed `5ef66954` re-proved them to the same binary64 value.
- **verify2** is the second, independently written checker. It has SDPA-file mode and sparse-ldos mode, and it has no dense-ldos mode. Sparse results are in `verify2/results/sparse_gate.jsonl` (10 cases). SDPA results are in the bundles and `verify2/results/headline.jsonl`.
- **Status values:** SHOWN means on `site/showcase.html` now. SUPERSEDED means replaced by a lower certified value. CONDITIONAL means it holds only under an extra assumption or design class. NOT BUNDLEABLE means an input the cert hashed is gone. CANDIDATE means certified but not claimed.

---

## Table A. LDOS emitter, Im χ = 1e-2 (arXiv 2504.10469 setup, χ = 5 + 0.01i, d = 0.2λ)

| Size | Value (certified physical bound) | Method, hardware | ε | Mode, cert hash (source → bundle recheck) | Corr. | Source run / cert | Bundle | First commit with value | Independent checks | Status |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5λ, 20 cells, 400 px, n 401 | 1.6465721695572666 | Tight dense IPM, CPU (desktop) | 1e-10 | dense-ldos dd2c2508; sparse-ldos 8bd3d616 (bundle source) → 5ef66954 | no | runs/20261102T165500Z-desktop-l1route-L0p5-imchi2-eps1e-10-ipm/cert.json; runs/20261102T200000Z-desktop-sparse-cert/L0p5-imchi2.json | ldos-L0p5-imchi2-tight | e455ef6 | verify2 sparse: same binary64. Completion IPM 1.6465721695588 agrees. IPM primal 1.6465716534 (result.json) | SHOWN "1.65" |
| 1λ, 40 cells, 1,600 px, n 1,601 | 3.810093995839194 | Tight dense IPM, c8a.16xlarge | 1e-10 | dense-ldos dd2c2508 → sparse and dense 5ef66954 (bundle source `.cache/check-full/stored-L1-sparse.json`, gitignored, copy in bundle `source/`) | no | runs/20261102T163626Z-c8a.16xlarge-l1route-L1-imchi2-eps1e-10-ipm | ldos-L1-imchi2-tight | e455ef6 | verify2 sparse: same. verify2 SDPA file mode 3.8100939958391926 (runs/20261102T223435Z-certslack/L1-imchi2-verify2.json). Completion 3.81009399585213 | SHOWN "3.81" |
| 2λ, 80 cells, 6,400 px, n 6,401 | 12.693390763829062 | Completion IPM, CPU c8a.16xlarge | 1e-8 | sparse-ldos 6478382b → 5ef66954 | no | runs/20261103T0751Z-c8a.16xlarge-completion-L2-solve/cert-sparse-y.json (**run dir untracked in git**; copy in bundle `source/`) | ldos-L2-imchi2-tight | 589f732 | verify2 sparse: same. Dense IPM 12.693390764531514 (dd2c2508, runs/20261102T163626Z-…-L2-imchi2-eps1e-8-ipm). Relaxation in [12.6394, 12.6934] (IPM primal 12.639449) | SHOWN "12.69" |
| 2.5λ, 100 cells, 10,000 px | 16.918908743836906 | Sparse (dense-X field) IPM, c8a.16xlarge | 3e-8 | sparse-ldos 6478382b → 5ef66954 | no | runs/20261102T213748Z-c8a.16xlarge-sparse-ipm-L2p5-imchi2-eps3e-8/cert-sparse-y.json | ldos-L2p5-imchi2-sparse-ipm | ac38666 | **None.** No verify2 run (bundles/README "Open work"). Only one solver at this size | SHOWN "16.92", single checker |
| 3λ, 120 cells, 14,400 px, n 14,401 | 20.694912963058635 | Tight dense GPU IPM, H100 NVL ("waste-sigfloor" variant) | (see run) | dense-ldos 8bd3d616 → 5ef66954 | no | runs/20261102T220000Z-H100NVL-l1route-waste-L3-sigfloor-ipm-gpu/cert.json | ldos-L3-imchi2-tight (3.3 GB tarball not built) | 5c12c64 | **None by verify2** (no dense mode; a field-L3 spec was added 11-04 but never run). Original cert 20.694912953915214 (34835af0, runs/20261102T190104Z-…-eps1e-8; spec gone). IPM primal 20.586207 | SHOWN "20.69", single checker |
| 3λ | 20.68942204331695 | Fast GCD, H100, k 1000 | (fast GCD, margin 1e-4) | sparse-ldos 6478382b | no | runs/20261103T0615Z-h100-gcdfast-L3-g-m15k1000/certs/best-m1e-4/cert.json | **NOT BUNDLEABLE**: spec b67c8e2e… deleted on the pod | 01b1b43 | none | README table only. It is 0.027% below the tight cert and +0.50% over the IPM primal, which is consistent (docs/gcd-fast.md "Tightness check") |
| 4λ, 160 cells, 25,600 px, n 25,601 | 27.60178390307106 | Completion IPM, 1× H100 SXM, `--relax leaf`, 68 it, 2,908 s | 2e-8 | sparse-ldos 6478382b → 5ef66954 | no | runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf/cert-sparse.json (**run dir untracked**; copy in bundle) | ldos-L4-imchi2-completion | 62bffd2 (docs/overnight first reported 27.601783903) | verify2 sparse: same, margin 4.8e4. Dense H200 cert 27.601783938664042 (1ee6964c, 1.3e-9 higher). IPM primal 27.288633 | SHOWN "27.60", "27.6×" |
| 4λ | 27.601783938664042 | Tight dense GPU IPM, H200 `--lowmem`, 2.16 h | 2e-8 | dense-ldos 1ee6964c | no | runs/20261102T205800Z-H200-l1route-L4-imchi2-eps2e-8-ipm-gpu/cert.json | **NOT BUNDLEABLE**: G b20bd852… (10.5 GB) not kept | 5c12c64 | completion agrees to 1.3e-9 | README table "(one H200)" |
| 4λ | 27.702512 (27.70251174052136) | Completion IPM, `--relax wide`, crawled, stopped at it 87 | 2e-8 | sparse-ldos 6478382b | no | runs/20261103T0855Z-H100SXM-completion-L4-imchi2-eps2e-8/cert-sparse-it87.json | — | — | — | SUPERSEDED by the leaf run |
| 4λ GCD | 28.868136 → 28.121718683 → 27.703615913011568 → **27.614351023886372** | Stock GCD k 100 ε 1e-5 → fast GCD k 600 ε 1e-5 → fast GCD ε 1e-7, H100, 240 s | 1e-5 / 1e-5 / 1e-7 | sparse-ldos 6478382b (first three) / 5ef66954 (last) | no | runs/20261103T0615Z-h100-gcdfast-L4-g-m15k600-eps1e-5/certs/best (27.7036; spec f2e10da7… gone); runs/20261104T0345Z-H100-gcdfast-L4-e7-k600/certs/best (27.6144) | 27.7036 NOT BUNDLEABLE; 27.6144 not bundled | 01b1b43 / 2a2d8aa | none | 27.7036 is in the README table and backs the showcase phrase "within 0.4% at 4λ". 27.6144 (+0.046%) is the latest calibration point, never claimed |
| 4.025λ (axis, 161 cells, 25,921 px) | 27.747845523957296 | Completion IPM mirror gate, H100 | 2e-8 | sparse-ldos 5ef66954 | no | runs/20261104T0345Z-H100-completion-L161m-gate/cert-y.json | — | — | 2026-11-03 run 27.747845524088217 agrees | Gate only. A different instance: never compare it with 27.6018 |
| 5λ, 200 cells, 40,000 px | 35.22764478035901 | Stock GCD CPU (gcd2 chain), it 21 | 1e-5 | sparse-ldos 8bd3d616 (recert 6478382b cert-head) → 5ef66954 | no | runs/20261102T204900Z-c8a.8xlarge-gcd2-ldos/gcd-L5-imchi1e-2-eps1e-5/certs/it0021/cert.json | ldos-L5-imchi2-gcd | b5d6b7d | verify2 sparse: same (margin 5,336) | SHOWN "35.23", labeled "first, slower runs" |
| 6.5λ, 260 cells, 67,600 px | 48.39282063667613 | Stock GCD CPU, it 9 | 1e-4 | sparse-ldos 8bd3d616 → 5ef66954 | no | runs/20261102T204900Z-c8a.8xlarge-gcd2-ldos/gcd-L6.5-imchi1e-2-eps1e-4/certs/it0009/cert.json | ldos-L6p5-imchi2-gcd | b5d6b7d | **None** (no verify2 sparse run) | SHOWN "48.39", single checker; it sits above 7λ by design |
| 7λ, 280 cells (offset), 78,400 px | 50.85566361276596 | Stock GCD CPU chain (k ≈ 10), 178 min, it 8 | 1e-4 | sparse-ldos 8bd3d616 → 5ef66954 | no | runs/20261102T204900Z-c8a.8xlarge-gcd-ldos/gcd-L7-imchi1e-2-eps1e-4/certs/it0008/cert.json | ldos-L7-imchi2-gcd-first | b5d6b7d | verify2 sparse: same | SUPERSEDED. The showcase history line says "from 50.86" |
| 7λ | 46.332068545096441 | Fast GCD, 1× H100, k 600, 24 min | 1e-4 | sparse-ldos 6478382b; bundle source 34b399d8 → 5ef66954 | no | runs/20261103T0745Z-h100-gcdfast-L7-g-m15k600-eps1e-4/certs/final/cert.json; bundle spec from runs/20261103T1209Z-desktop-certifier-sharpening/L7 (untracked) | ldos-L7-imchi2-gcd-eps1e-4 | 01b1b43 | verify2 sparse: same (margin 4,181) | SUPERSEDED. Still in the README results table |
| 7λ | **43.68692110280283** | Fast GCD, 1× H100, k 600, about 40 min | 1e-5 | sparse-ldos 34b399d8 (double-double witness) → 5ef66954; recert 8e8f46df same | no (the binary64 certifier needed a correction to 4,913,211.9) | spec runs/20261103T1209Z-desktop-certifier-sharpening/L7/spec.json + y runs/20261103T0725Z-h100-gcdfast-L7-g-m15k600-eps1e-5/certs/final/y.npy; cert …/L7-eps1e-5/cert.json (**sharpening dir untracked**; copy in bundle) | ldos-L7-imchi2-gcd-eps1e-5 | 62bffd2 | verify2 sparse: same, margin 137 | SHOWN "43.69" |
| 7λ axis, 281 cells, 78,961 px | 43.62300273604818 | Completion mirror IPM, 57 it, 4,032 s, 1× H100 SXM | 2e-8 | sparse-ldos 68afc945 | no | runs/20261104T2132Z-H100-completion-L281m-full | — | — | — | Its instance differs from the 43.69 instance; primal estimate invalid (pinf 0.059 at the last step) |
| 7λ axis, 281 cells, fast GCD | 43.425381803699864 | Fast GCD ε 1e-7, checkpoint 58 of a run that ran out of GPU memory at iteration 61 | 1e-7 | sparse-ldos 68afc945 | yes | runs/20261105T0008Z-H100-gcdfast-L281-e7-c1500-ckpt58/kappa1e11 | — | — | — | Committed spec with κ = 1e11; 0.45% below the completion IPM on the same instance |
| 7λ axis, 281 cells, 78,961 px | **43.083377448529426** | Completion mirror IPM, 58 it, 4,267 s, 1× H100 SXM | 1e-10 | sparse-ldos 4278f5f1 (`certifier-underflow` branch, not merged) | yes, +1.4e-4 | runs/20261105T0148Z-H100-completion-L281m-eps1e-10 | — | — | — | CANDIDATE: tightest on this instance, 0.79% below GCD. Margin 1.2 (σ 7.5e-13 against error 6.1e-13). Branch certifier only; primal estimate invalid (pinf 0.0088) |
| 10λ, 400 cells, 160,000 px | 67.316660354035563 | Fast GCD H100, warm continuation, it 11 | 3e-4 | sparse-ldos 34b399d8 → 5ef66954; recert 8e8f46df | no | runs/20261103T1209Z-desktop-certifier-sharpening/L10/cert.json (untracked; copy in bundle) | ldos-L10-imchi2-gcd-eps3e-4 | 62bffd2 | verify2 sparse: same, but **margin 8** (shift 6.0e-8 against error 7.4e-9) | SUPERSEDED, first 10λ proof |
| 10λ | 59.632339585071165 | Fast GCD H100, k 600, it 26 | 1e-4 | sparse-ldos 34b399d8 → 5ef66954; recert 8e8f46df | no | runs/20261103T1209Z-desktop-certifier-sharpening/L10-eps1e-4-it26/cert.json (untracked; copy in bundle); spec a95561e6 | ldos-L10-imchi2-gcd-eps1e-4 | 62bffd2 | verify2 sparse: same, margin 109 | SUPERSEDED on the showcase. Still marked "showcase: emitter ladder, 10λ" in bundles/claims.json, and still the "10λ claim" in the last HANDOFF log line (300) |
| 10λ | **56.40340288924479** | Fast GCD H100, k ≤ 1000, cold, it 25 (GCD value 55.842); converted on the desktop | 1e-7 | sparse-ldos f4f4a005 (committed 1aedecf); precommit build 698317e5 gives the same value | **YES**: y_ν raised 1.01% (t 6.07e-12), 13 attempts, objective +0.607 (about +0.556 physical) | runs/20261104T0550Z-desktop-shift-selection/e7-it25/cert.json (**untracked, no committed copy anywhere**); spec afd77959 (desktop rebuild; `scale` differs from a95561e6 in the 16th digit) | **none** | 8374289 (doc); showcase b6f3279 | **No verify2** ("Not run: verify2 on these y'", certifier-sharpening.md; its 10λ error bound 5e-10 to 7.4e-9 is at or above σ 4.56e-10). Reviewed by a second agent, which reproduced it bit for bit (certifier-sharpening.md "Independent review of shift selection") | SHOWN "56.40". Single checker, through a correction, not bundled |
| 10λ | 56.55681726246573 | Fast GCD ε 1e-5 warm, checkpoint it 7 | 1e-5 | sparse-ldos f4f4a005 | yes, +0.60% | runs/20261104T0550Z-desktop-shift-selection/e5w-it7/cert.json (untracked) | none | 8374289 | none | CANDIDATE, not claimed |

Superseded chains, Im χ 1e-2:

- **10λ: 67.32 → 59.63 → 56.40.** The binary64 sparse-ldos proof error was 3.085e-8, which exceeded the shift (margin 0.61), so no 10λ dual certified (gcd-fast.md "10λ"). The double-double witness (62bffd2) cut the proof error to 6.6e-13. That certified ε 3e-4 it 11 at 67.32, then ε 1e-4 it 26 at 59.63 (11.4% lower), both without correction. The sharper ε 1e-7 and ε 1e-5 duals then failed. The cause was one negative eigenvalue of F(y) on null(L), which raising y_ν by about 1% removes; binary64 resolution was not the cause (certifier-sharpening.md "Shift selection at 10λ"; this refutes the mechanism in week-results.md). The correction search was too slow (190 s per failed attempt on the desktop, 515 s on the pod). Commit 1aedecf ends an attempt at a double-double inertia excess. ε 1e-7 it 25 then certified 56.40 through a 1.01% correction, 5.4% below 59.63. A second agent reviewed it in 157216f, and the showcase moved to 56.40 in b6f3279.
- **7λ: 50.86 → 46.33 → 43.69.** Stock CPU GCD (k ≈ 10, 178 min) gave 50.86. The fast-GCD rewrite on one H100 at ε 1e-4 gave 46.33 (−8.9%). At ε 1e-5 the GCD value was 43.68 but certified only through a correction that overshot to 4,913,212. The double-double witness proved the ε 1e-5 dual directly at 43.69 (−5.7%).
- **4λ tight: 27.7025 → 27.601784.** The wide chordal extension crawled. Leaf amalgamation converged (overnight-2026-11-03.md 09:45Z and 10:35Z).
- **4λ GCD: 28.868 → 28.122 → 27.704 → 27.614.** Stock GCD, then a stock calibration with k 100, then fast GCD, then fast GCD with a smaller ε (week-results.md).

---

## Table B. LDOS emitter, Im χ = 1e-4 (low loss; Princeton's Fig. 2a setup)

| Size | Value | Method | ε | Mode, hash | Corr. | Source run | Bundle | First commit | Independent checks | Status |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5λ, 400 px, n 801 SDPA (G4) | 1.6530915137294482 | solver-rs low-rank dual, recovered (`recover-eps1e-10`) | 1e-10 (recovery) | SDPA file mode dd2c2508 → 5ef66954 | no; `r_free: false`, c_ν y_ν = 0.713, trace bound "not checked". The audit (d) argues ν is the normalization row, so G4 is R-free by construction | runs/20261102T094700Z-desktop-g6a-ldos-L0p5-imchi4-recover-solver-rs/recover-eps1e-10/duals/cert_000000.json (untracked; copy in bundle) | ldos-L0p5-imchi4-lowloss | 4251938 | verify2 SDPA: same | SHOWN "1.653" |
| 0.5λ | 1.6538060 (CSDP, corrected) → 1.6531435 → 1.6530917779344094 → 1.6530915137 → 1.6530913535264902 | CSDP / solver-rs sf / CSDP null-polish / recovered / tight dense IPM with step rule | — | 1e3cb43e / dd2c2508 / dd2c2508 / — / 5ef66954 | yes / no / no / no / no | rmath/results/sf/g4-imchi4-csdp-np.cert.json (its y d500be58… is gone); runs/20261104T030000Z-desktop-steprule-L0p5-imchi4-ref-cube/cert.json | none for the others | — | — | The tightest certificate (1.65309135) is newer than the bundled one. Both display as 1.653 |
| 1λ, 1,600 px, n 1,601 | 4.573305135201875 | Sparse (dense-X field) IPM, c8a.16xlarge | 2e-11 | sparse-ldos 6478382b and dense-ldos 8bd3d616 → 5ef66954 | no | runs/20261102T202804Z-c8a.16xlarge-sparse-ipm-L1-imchi4-eps2e-11/cert-sparse.json | ldos-L1-imchi4-princeton | ac38666 | **No verify2** (open work). Agrees with dense 4.573305135206519 (dd2c2508, κ 16,964) and SDPA file mode 4.5733051352065175. Audit PML-variant rebuild: dual 4.573307, primal 4.573286 | SHOWN "4.573". Basis of the Princeton 1λ claim |
| 1λ | 4.573285000659418 | Completion IPM CPU | 1e-12 | sparse-ldos 5ef66954 | no | runs/20261103T2120Z-c8a.8xlarge-completion-ll1full/cert.json | none | f67ad3e | — | CANDIDATE: tighter by 2e-5 (the ε·tr X* difference). Never adopted as the headline |
| 2λ, 6,400 px, n 6,401 | 205.11629476243178 | Tight dense GPU IPM, H100 SXM ("fft" run) | 1e-12 | dense-ldos 6478382b → 5ef66954 | no | runs/20261103T010534Z-H100SXM-l1route-fft-L2-imchi4-fft/cert.json | ldos-L2-imchi4-lowloss | b82eb17 | **No verify2** (dense only). Completion 205.11629419485764 (5ef66954, runs/20261103T2120Z-…-ll2full) agrees to 3e-9. First cert 205.11629456644625 (runs/20261102T230016Z, G a010951f gone). Primal estimate 204.849 at pinf 0.02 | SHOWN "205.1" |
| 2λ | 219.87252971013866 | Tight dense GPU IPM | 1.5e-9 | dense-ldos 34835af0, recert 6478382b | no | runs/20261102T201500Z-H100SXM-l1route-L2-imchi4-eps1.5e-9-x1e5-ipm-gpu/cert.json | none | d77a4fb | — | SUPERSEDED (see chain below). Still the ceiling in docs/design-floors.md, site/data/design-floors.json, builder/design_ceilings.json, the docs/l1-ldos-route.md Result table, and site/research-preview.html |
| 2.025λ axis, 81 cells | 217.95470913 (doc only) | Completion mirror IPM | 1e-12 | sparse-ldos | no | HANDOFF log line 291 | none | — | — | CANDIDATE, different instance |
| 3λ, 14,400 px, n 14,401 | 687.1631559922779 | Tight dense GPU IPM, H100 SXM; **stalled at it 120** (primal step 2e-10, pinf 0.28) | 3e-12 | dense-ldos 6478382b → 5ef66954 | no | runs/20261102T230423Z-H100SXM-l1route-L3-imchi4-eps3e-12-x1e5-ipm-gpu/cert.json | ldos-L3-imchi4-lowloss (3.3 GB tarball not built) | 0930bd1 | **No verify2**. No second solver at this size. The lowest dual objective (it 112) is about 5e-4 lower and uncertified | SHOWN "687.2", single checker, labeled "may drop further" |
| 3λ | 699.7473918972758 | Tight dense GPU IPM, y_last at it 120 | 3e-10 | dense-ldos 6478382b (certslack) | no | runs/20261102T223435Z-certslack/L3-imchi4-y_last/cert.json | none | d77a4fb | — | SUPERSEDED. Certified against a **rebuilt G (82fd58a7)**, while the solver used ae819eac (E and g within 3e-15) |
| 3λ | 56,472.139516054 | same, identity route | — | dense-ldos 34835af0 | yes | runs/20261102T202500Z-H100SXM-l1route-L3-imchi4-eps3e-10-x1e5-ipm-gpu-done/cert.json | — | — | — | SUPERSEDED (useless) |
| 4λ axis, 161 cells | not certified (dual η about 1170.47) | Completion mirror, A10G, 72 it | 1e-12 | refused after 16 corrections (assembly error 5.4e-12 > ε) | — | runs/20261103T2245Z-A10G-completion-ll161m | — | — | — | SUPERSEDED by the ε 3e-11 row below |
| 4λ axis, 161 cells | 1178.0370650768444 | Completion mirror, 1× H100 SXM, 72 it, 837 s | 1e-10 | sparse-ldos 4278f5f1 (`certifier-underflow` branch) | no | runs/20261105T0148Z-H100-completion-ll161m-eps1e-10 | — | — | — | SUPERSEDED by ε 3e-11 (margin 6.5) |
| 4λ axis, 161 cells | **1172.6881873190742** | Completion mirror, 1× H100 SXM, 74 it, 905 s | 3e-11 | sparse-ldos 4278f5f1 (`certifier-underflow` branch, not merged) | no | runs/20261105T0148Z-H100-completion-ll161m-eps3e-11 | — | — | — | CANDIDATE: first certified 4λ low-loss bound. Margin 2.2 (σ 1.2e-11 against error 5.4e-12). One checker, branch build. The showcase line "4λ at low loss isn't solved yet" is now stale |

Low-loss chains:

- **2λ: 219.87 → 205.12 (−6.7%).** The dense certifier first estimated λ_min by block Krylov with a 3.4e-9 proof slack. ε had to exceed that slack, and ε·tr X* cost about 15 in η. The certslack change (6478382b: a bisected shift and a compensated residual) cut the slack to about 1e-12. The re-solve at ε 1e-12 then certified near the relaxation (HANDOFF log 273 and 277).
- **3λ: not certified → 56,472 → 699.75 → 687.16 (−1.8%).** The same slack fix applies. The 687.16 solve stalled again at iteration 120, so its distance to the true relaxation value is unknown.

---

## Table C. Mode converter (Stanford arXiv 2204.05243 Sec. 4.2; purity objective)

| Case | Value | Method | Mode, hash | Corr. / R dependence | Source | Bundle | First commit | Independent checks | Status |
|---|---|---|---|---|---|---|---|---|---|
| Published, 60×96 grid (400 px) | 0.981 (paper). Reproduced with SCS 3.3.1 at default eps 1e-4: 0.981499 primal, 0.981513 dual | Original Julia PhysicalBounds.jl d211344 | — | Neither certifies below 1 | runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs | — | — | — | Published reference |
| Published code, converged (factor-2 term kept) | 0.97903894795094782 | CSDP | SDPA dd2c2508 / 1e3cb43e → 5ef66954 | **Correction applied**; depends on R = 1600 (`-pbjl`). R rests on a float64 eigvalsh argument with 1% headroom (audit (d)) | runs/20261102T000121Z-cpu-g1-modeconv-60x96-pbjl-csdp/certificate.json | modeconv-60x96-published-code | 58b88e0 | verify2 SDPA: 0.9790383848265026 (corrected, smaller margin, lower) | SHOWN "converged · 0.979". **Bundle manifest `source_matches: false`** |
| Corrected (coefficient 1), 400 px, n 801 | 0.97864405155110013 | CSDP + null-space polish ("np") | SDPA dd2c2508 → 5ef66954 | no correction; but **`r_free: false`**, c_ν y_ν = 1.38e-10, trace bound "not checked" | rmath/results/sf/g1-20261102T000121Z-cpu-g1-modeconv-60x96-csdp-np.cert.json | modeconv-60x96 | 71710ec | verify2 SDPA: same. An R-free alternative is 0.9786440513459465 (tight IPM with the trace multiplier fixed at 0, dd2c2508, runs/20261102T180000Z-c8a.8xlarge-l1route-g1-60x96-x1-s1-ipm/cert.json). The first CSDP cert was 0.9786449699 (corrected) | SHOWN "0.9786", "97.86%", "97.9%", and "0.97865" (see flag 13). **`source_matches: false`** |
| + per-pixel phase equality | 0.97706772598900505 | CSDP | SDPA dd2c2508 → 5ef66954 | no correction; `r_free: false`, c_ν y_ν = 1.86e-10 | rmath/results/sf/g1-im-csdp.cert.json | modeconv-60x96-phase | 71710ec | verify2 SDPA: same. Alternative 0.9770692741598508: phase + inactive floor τ 0.1, R-free with R proven, both checkers (runs/20261103T230000Z-desktop-modeconv-second-check/g1f-60-d1-t0.1) | SHOWN "0.9771"; the page notes it "awaits expert review". **`source_matches: false`** |
| 2× resolution, 120×192, 1,600 px, n 3,201 | 0.9747946136319208 | solver-rs (L40S) + strict-feasibility repair | SDPA dd2c2508 → 5ef66954 | R-free | runs/20261102T064721Z-g6e.xlarge-g1-modeconv-120x192-solver-rs-gpu-f64/certificate_y24_sf.json | modeconv-120x192 | 4a791f6 | verify2 SDPA: same | SHOWN in the panel ("97.48%"). The resolution comparison is confounded (flag 14). Best design 0.9431038 |
| 4× area (2/3λ, λ/60, 1,560 px), phase + floor τ 0.1 | 0.9962984541376464 | Mirror-reduced block IPM (SDPT3 step rule) | SDPA 5ef66954 | R-free; trace bound proven separately by `--trace-dual` | runs/20261104T000000Z-c8a.16xlarge-modeconv-crawl-fix/check/m-60-d2-t0.1/certifier.json | none | f1f149d | verify2: same | SHOWN "0.9963 / 99.63%". CONDITIONAL (floor) |
| 4×, τ 1 | 0.9930337745773309 | same | SDPA 5ef66954 | R-free | …/check/m-60-d2-t1/certifier.json | none | f1f149d | verify2: same | SHOWN "0.9930 / 99.30%". CONDITIONAL |
| 4×, λ/30 (380 px), τ 0.01 / 0.1 / 1 | 0.99782804 / 0.99671685 / 0.99357895 | block IPM | SDPA 5ef66954 | R proven | runs/20261103T230000Z-desktop-modeconv-second-check/t30-* | none | — | verify2: same | Resolution evidence (λ/30 → λ/60 moves −4.2e-4 at τ 0.1) |
| 9× area (1λ, λ/60, 3,660 px, n 7,321), phase + τ 0.1 + stored-energy cap M 1000 | 0.9995553111988851 | Mirror-reduced IPM, 158 it, 28 min | SDPA 5ef66954 | R-free | runs/20261103T234000Z-c8a.16xlarge-modeconv-second-check-3660/certifier.json (the original solve: runs/20261103T223000Z-c8a.16xlarge-modeconv-cap/g1f-60-d3-t0.1-M1000) | none | 83dec8c | verify2: same (2 min 48 s, 32.6 GB). A rebuild reproduced the 6.2 GB file byte for byte | SHOWN "0.99956 / 99.956%". CONDITIONAL on the floor and the cap (M is a design-class choice) |
| 9× at λ/20, λ/30, other M | 0.99957198 (λ/20 M 1e3), 0.99952783 (λ/30), 0.99965 (M 1e4), 0.99994 (M 1e5) | block IPM | SDPA 5ef66954 | R proven | runs/20261103T223000Z-…-modeconv-cap, runs/20261103T221500Z-desktop-modeconv-cap | none | — | verify2 for several | Shows the ceiling rising with M |
| Broadband, 2/3λ λ/20, K = 2 (λ, λ/1.02), τ 0.1 | 0.99613674835527822 (single frequency 0.99671742439956124) | block IPM | SDPA 5ef66954 | R-free | runs/20261104T001500Z-desktop-modeconv-broadband/bb-d2-n20-k2.certifier.json; .cache/check-full/modeconv-t20-d2-t0.1 | none | 9a859db | verify2: same | SHOWN "99.67% → 99.61%". CONDITIONAL |
| Purity only, 1,560 / 3,660 px | trivial ceiling 1 | — | — | — | docs/modeconv-frontier.md "Why the purity relaxation has no trace bound" | — | — | proof in the doc | Claim: no ceiling below 1 (confidence about 85%) |

Mode-converter chain: 0.981 (a loose SCS solve) → 0.979039 (the same coded SDP, converged) → 0.978645 (the factor-2 term corrected; CSDP with correction) → 0.97864405 (polished, no correction) → 0.97707 (plus the phase equality). docs/g1-formulation-questions.md has the derivation. The bug is in PhysicalBounds.jl `src/construct_sdp.jl` lines 51–59 at d211344. Stanford's own design (purity 0.965906) violates 196 of 800 coded rows (largest violation 3.5e-3) and satisfies all corrected rows (largest value 4e-18). The audit (correctness-audit.md row (a)) confirmed it at confidence 0.97. frontier.html adds a caveat that the showcase omits. Stanford's code weights the output mode by √(1 + contrast), so every number above bounds the weighted figure of merit. Stanford's design scores 0.966 weighted and 0.860 unweighted.

---

## (a) Comparisons with published work

### Princeton: Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints", arXiv 2504.10469v1 (14 Apr 2025); Optics Express 34(5) 7337–7350 (9 Mar 2026), doi 10.1364/OE.585505

Fig. 2a is a raster (5400×1800 px inside `figures/scaling.pdf`). It shows the "local dual" bound, which is GCD with "up to 10" constraints, χ = 5 + 1e-4i, d = 0.2λ, λ/40. The paper gives no hardware and no per-size times. The only timing is App. B.4 Fig. 5 at 4λ: GCD 3,751 s, bound 863.9.

| L | Pixels | Princeton reading(s) | Who read it | Certified here (Im χ 1e-4) | Princeton / ours | Showcase |
|---|---:|---|---|---|---|---|
| 0.5λ | 400 | 1.66 ± 0.03 (g5b; extrapolated under a marker); 1.687 (audit, arXiv, tick-calibrated); 1.68 (journal, 600 dpi) | docs/g5b-princeton-reference.md; docs/correctness-audit.md "Follow-up" and "Journal version checked" | 1.6530915 | 1.004 (g5b), 1.021 (audit) | "1.66 ± 0.03", "100.4%". Uses the g5b reading, not the audit's 1.687 (flag 9) |
| 1λ | 1,600 | 4.4 ± 0.1 (g5b); 4.35–4.39 (audit, arXiv vertex line fits); 4.33–4.36 (journal) | same | 4.573305135 (completion 4.573285) | 0.956 at 4.37 | "4.37 ± 0.03", "95.6%", "below what's provable". dolphindes 759ef85 on our setup gives a pixel dual of 4.595511 (+0.49%) |
| 2λ | 6,400 | 235 ± 10 | **g5b only, arXiv raster only** (the journal check covered 0.5λ and 1λ) | 205.11629476 | 1.146 (range 1.097–1.194) | "235 ± 10 (+10–19%)", "114.6%" |
| 3λ | 14,400 | 782 ± 15 | g5b only, arXiv only | 687.16315599 | 1.138 (range 1.116–1.160) | "782 ± 15 (+12–16%)", "113.8%" |
| 4λ | 25,600 | 1,300 ± 40 (Fig. 2a), against 863.9 in Fig. 5 | g5b | not certified at low loss | — | not shown. The paper does not explain the Fig. 2a/Fig. 5 mismatch |
| 6λ | 57,600 | 2,140 ± 80; the largest system, "57600 × 57600" | g5b | — | — | "Princeton 57,600" |

Supporting cross-checks:

- dolphindes pixel duals on our setup: 1.655647 at 0.5λ (+0.15%) and 4.595511 at 1λ (+0.49%).
- The public GCD with notebook settings gives 1.6842 to 1.6855 at 0.5λ, which matches the figure. At 1λ it gives 25.26, far above the figure.
- Stock dolphindes GCD on our instance, raw and not certified (docs/gcd-calibration.md): 2λ 225.0 (k 1000) to 331.7 (k 10), with 235.2 at k 300; 3λ 769.3 to 823.5. These ranges are consistent with Princeton's 235 and 782.
- Explanations for the 1λ point (correctness-audit.md "Follow-up 2"): a slip in the unpublished figure code, or a one-point setting change such as a 39-cell side. The audit rules out the public code at confidence 0.9. The falsifier, a released Fig. 2a script, remains open.

### Stanford: Angeris, Diamandis, Vučković, Boyd, arXiv 2204.05243 (2022), Sec. 4.2; code PhysicalBounds.jl d211344, WaveOperators.jl 2a5c2f4

Published 0.981, best design 0.966. Certified here: 0.979039 for the coded SDP, 0.978644 corrected (−0.24 pt), and 0.977068 with the phase equality (−0.39 pt). The phase equality is already published: Dalklint et al. 2410.20375 (cross-correlation constraints) and Gertler et al. 2303.17691 SM. Stanford's larger 63,001-variable runs (1811.12936, 2011.08002) solve a diagonal Fenchel dual (an SOCP), which is a weaker relaxation (docs/inner-solve-prior-art.md).

### DTU and Yale sizes (used only on the frontier charts)

- **DTU**: Dalklint, Christiansen, Sigmund, arXiv 2410.20375 (SMO 2025). The mode converter has 1,849 design variables, solved with MOSEK, with gaps of 0.07–0.33%. It is a different mode converter (docs/constraint-selection-survey.md, marked "[opened]").
- **Yale**: Gertler, Kuang, Christie, Li, Miller, Sci. Adv. 11, eadl3237 (2025), arXiv 2303.17691. site/frontier.html and showcase.html state "8,400×8,400 operator in slightly over 10,000 s", an interior point method. docs/inner-solve-prior-art.md says of 2303.17691: "No backend solver or time is given" (confidence 0.85). The repo does not reconcile the two (flag 10).
- Yale's and DTU's relaxations add redundant or cross constraints beyond per-pixel Shor. Calling this project's per-pixel SDP the "tightest kind" of bound therefore needs care (flag 11).

---

## (b) Design floors and floor/ceiling ratios (docs/design-floors.md, site/data/design-floors.json)

The floors come from topology optimization (`builder/ldos_topopt.py`) plus a pixel-flip polish, all binary designs. The optimizer, the FDFD rescorer and the dense rescorer agree to 1e-13 at 1λ (all designs) and 2λ (best designs only). 3λ designs are FDFD-scored only.

| Size | Im χ | Floor η (binary) | Ceiling used in the doc | Ratio in the doc | Current ceiling | Ratio, recomputed |
|---|---|---:|---:|---:|---:|---:|
| 1λ | 1e-2 | 3.550884 | 3.8100940 | 0.932 | 3.810093996 | 0.9320 |
| 1λ | 1e-4 | 3.833319 | 4.5733051 | 0.838 | 4.573305135 (or 4.573285) | 0.8382 |
| 2λ | 1e-2 | 10.502798 | 12.693391 | 0.827 | 12.693390764 | 0.8274 |
| 2λ | 1e-4 | 24.365654 | **219.87253 (stale)** | 0.111 | 205.116294762 | **0.1188** |
| 3λ | 1e-2 | 17.03628 | 20.694913 | 0.823 | 20.694912963 | 0.8232 |
| 3λ | 1e-4 | 74.956285 | **699.74739 (stale)** | 0.107 | 687.163155992 | **0.1091** |

- No floors exist at 4λ and above. No floor exists for any GCD-only size (5–10λ).
- The low-loss gaps are about 9× at 2λ and 3λ. The doc's confidence is 0.5 that this is optimizer weakness. The continuous designs reach only 27 and 110.
- Mode-converter floor/ceiling (same grid):

| Case | Ratio |
|---|---|
| 400 px | 0.965906 / 0.978644 = 0.9870 |
| 1,600 px | 0.9431 / 0.97479 = 0.9675 |
| 1,560 px, τ 0.1 (grayscale) | 0.99264 / 0.99630 = 0.9963 |
| 1,560 px, τ 1 | 0.99044 / 0.99303 = 0.9974 |
| 3,660 px, τ 0.1, M 1000 | 0.99867 / 0.99956 = 0.9991 |

  The 1,560 px binary designs score 0.98998 (τ 0.1) and 0.95830 (τ 1).
- The showcase's "Design reaches 93% of the physical limit" is the 1λ Im χ 1e-2 ratio (0.932). Its "3.55×" is the 1λ floor.

---

## (c) GCD against the tight ceiling: calibration numbers

All gaps are certified sparse-ldos bounds measured against the tight certificates. The tight certificates are 3.8100940, 12.693391, 20.694913 and 27.601784 at Im χ 1e-2, and 4.5733051, 205.11629 and 687.16316 at Im χ 1e-4.

**Stock dolphindes GCD** (docs/gcd-calibration.md, certifier 6478382b, 79 runs, 65 certified, none below a ceiling). Data: site/data/gcd-calibration.json.

| L, Im χ 1e-2 | k 10 | k 30 | k 100 | k 300 | k 1000 |
|---|---|---|---|---|---|
| 1λ | +6.02% | +3.20% | +0.74% | +0.68% | +0.64% |
| 2λ | +12.58% | +7.31% | +1.94% | **+0.29%** (12.730442) | +2.23% |
| 3λ | +4.61% | +3.66% | +1.96% | **+1.16%** (20.935834) | — |
| 4λ, ε 1e-5 | +5.15% | +2.96% | +1.88% (28.121719) | +2.08% | — |

At Im χ 1e-4:

- 1λ: +43.0% (k 10), +22.4% (k 30), +1.35% (k 100), +1.32% (k 300), +0.98% (k 1000).
- 2λ and 3λ: not certified at any k. 2λ at ε 1e-5 certifies 389.67, which is +90%.

**Fast GCD** (docs/gcd-fast.md, 6478382b; and week-results.md, 5ef66954):

| Case | Certified | Gap to tight cert | Other reference |
|---|---|---|---|
| 3λ, k 1000 | 20.689422 | −0.027% | +0.50% over the IPM primal estimate 20.586207 |
| 3λ, k 600 | 20.721726 | +0.13% (corrected) | — |
| 4λ, k 600, ε 1e-5 (2026-11-03) | 27.703616 | +0.37% | +1.52% over the primal estimate 27.288633 |
| 4λ, ε 1e-5 (p5.4xlarge) | 27.807655 | +0.75% | σ 1.25e-8 |
| 4λ, ε 1e-6 | 27.688991 | +0.32% | — |
| 4λ, ε 1e-7 | **27.614351** | **+0.046%** | σ 1.85e-9, proof error 1.77e-13 |

The **restricted interior point on GCD's subspace** (docs/constraint-selection-survey.md, HANDOFF log 299) lands only 0.1–0.3% below GCD. Column generation gains 0.27–0.56%.

**What the showcase says:** "at 4λ it lands within 0.4% of the tight value". That is the 27.7036 point. The current best is +0.046%. The statement is true but stale. No tight value exists at 5λ or above, so the GCD points there have no measured gap. The extrapolation "close stand-in at bigger sizes" is untested past 4λ.

---

## (d) Showcase numbers against the repo

`site/showcase.html`, last commit b6f3279 (2026-11-04 01:51 −0500). "Match" means the displayed rounding equals the latest certified value of the claim it names.

| Showcase number (where) | Repo value | Match | Note |
|---|---|---|---|
| 1.65, 3.81, 12.69, 16.92, 20.69, 27.60 (ladder, slider, aria-label) | 1.64657217, 3.81009400, 12.69339076, 16.91890874, 20.69491296, 27.60178390 | yes | 16.92 and 20.69 have no verify2 |
| "27.6× ceiling", "25,601 unknowns", "48 min", "41 GB" | 27.6017839; n 25,601; 2,908 s; about 41 GB | yes | — |
| 35.23, 48.39 (GCD first runs) | 35.22764478, 48.39282064 | yes | 48.39 has no verify2 |
| 43.69 (7λ) | 43.68692110 | yes | Slider row pairs 43.69 with "24 min with the GPU rewrite". 24 min was the 46.33 run (ε 1e-4). The 43.69 run (ε 1e-5) took about 40 min (gcd-fast.md table). **Mismatch** |
| 56.40 (10λ; ladder, Ian's narrative, frontier tooltip) | 56.40340289 (correction applied) | value yes | Tooltip says "proven in about a minute by the sharpened checker". 56.40 took 316–321 s and 13 attempts. "About a minute" was the 59.63 proof. **Mismatch**. The "Why it may be the most valuable piece" line ("160,000 pixels takes about a minute and 10 GB") holds for 59.63, not for the shown 56.40 |
| "from 50.86 to 43.69" | 50.85566361 → 43.68692110 | yes | — |
| "within 0.4% at 4λ" | 27.703616 is +0.37%; the latest is +0.046% | true, stale | — |
| Low loss: 1.653, 4.573, 205.1, 687.2 | 1.65309151, 4.57330514, 205.11629476, 687.16315599 | yes | Only 1.653 has verify2 |
| "≈ 205.0 (within 0.13%)" | primal estimate 204.849 at pinf 0.02 | doc only | The lower side is an infeasible primal iterate, not a certificate (flag 12) |
| Princeton 1.66 ± 0.03, 4.37 ± 0.03, 235 ± 10, 782 ± 15; 100.4/95.6/114.6/113.8%; "+10–19%", "+12–16%", "12–13% below", "about 15% / 14%" | arithmetic checked: 235/205.116 = 1.146, 225/205.116 = 1.097, 245/205.116 = 1.194, 767/687.16 = 1.116, 797/687.16 = 1.160 | yes (arithmetic) | The readings conflict across docs (flag 9) |
| "4.5955 at 1λ, within 0.5% of ours" | 4.595511 / 4.5733051 = 1.0049 | yes | — |
| Mode converter 96.6% / 0.9659 / 96.59% | 0.965906 | yes | — |
| 97.9% / 97.86% / 0.9786 | 0.97864405 | yes | — |
| "0.97865" (landscape scene label and caption, "How a bound works") | 0.97864405 (or 0.97864497 corrected CSDP) | **no** | It rounds the wrong way at 5 decimals. It likely comes from double rounding 0.9786450 → 0.978645 → 0.97865 |
| "headroom ≤ 1.27 points" | 0.978644 − 0.965906 = 0.01274 | yes | — |
| 0.979 (converged), 0.981 (published) | 0.97903895 (corrected, R-dependent); 0.981499 SCS | yes | — |
| 0.9771 (phase) | 0.97706773 | yes | — |
| 2× finer grid: best 94.3%, ceiling 97.5% / 97.48% | 0.9431038; 0.97479461 | yes | Note says "shows the published grid was too coarse". The audit says the comparison is confounded (flag 14) |
| 4×: 0.9926 / 0.9963 / 0.37 pt; ≥100%: 0.9904 / 0.9930; 0/1 0.9812 at 0.9%, 0.9583 at 137%; 0.9928 at 1.3% | 0.99264, 0.99629845, 0.99044, 0.99303377, 0.98121 (T 0.0088), 0.95830 (T 1.370), 0.99284 (T 0.0125) | yes | CONDITIONAL on the floor |
| 9×: 0.9987 / 0.99956 / 0.09 pt / ≤1,000× / 5×–117× / 94,765× / 43× | 0.99867, 0.99955531, 0.000885, M 1000, S 5–117, 94,765, 43 | yes | CONDITIONAL on the floor and the cap |
| Broadband 99.67% → 99.61% | 0.99671742 → 0.99613675 | yes | — |
| "196 of 800", "4×10⁻¹⁸", "3.5×10⁻³", 0.979039 → 0.978645 | g1-formulation-questions.md, audit | yes | — |
| "agrees on all 257 certificates" | correctness-audit.md: 257 certificates both checkers loaded. The printed bound is identical on 38 of 38 uncorrected certs. Where a correction applied, verify2 prints a different value (lower in 208 of 219) | wording | "Agrees" means both certify. The count predates the sparse gate (+10) and the floor checks |
| "378 planted bad certificates" | not traced to one source in the files read (certifier README lists 166 + 60 + …; verify2 114 + 12 …) | **unverified** | — |
| "Every number is checked by two independent verifiers" (hero; frontier paragraph) | false for 16.92, 20.69, 48.39, 56.40, 4.573, 205.1, 687.2 | **no** | flag 1 |
| "Cloud spend so far is about $178" | ledger pod total $209.87 in the working tree (14 uncommitted lines); $207.22 per week-results | stale | — |
| "15× One H100 against a 32-core CPU" | 2λ: 28 min (c8a.16xlarge, 46 threads) against 108 s | yes | The two answers agree to about 1e-9 relative; they are not "identical" |
| Frontier: Stanford 801, DTU 1,849, Yale 8,400, Princeton 57,600, "2.8×" | 160,000 / 57,600 = 2.78 | yes | flag 10 for Yale |

Other pages carry stale values. site/research-preview.html (b5b0d8f, linked from the showcase as "The research-style write-up") still shows **219.87**. site/frontier.html was refreshed on 11-04.

---

## Audit flags: results

1. **"Every number is checked by two independent verifiers" is false for seven numbers on the page.** verify2 never ran on 16.92 (2.5λ), 20.69 (3λ dense), 48.39 (6.5λ), 56.40 (10λ), 4.573 (1λ low loss), 205.1 or 687.2 (dense low loss). verify2 has no dense-ldos mode. Where to look: verify2/results/sparse_gate.jsonl (10 rows), bundles/README.md "Open work", certifier-sharpening.md ("Not run: verify2 on these y'"). Showcase hero line and the "Past the published frontier" paragraph.
2. **The headline 10λ value 56.40 has the weakest provenance on the page.** It certified only through the correction (y_ν +1.01%), and only after a certifier change. It has one checker. The review was by a second AI agent, not a person. It has no bundle. Its run directory `runs/20261104T0550Z-desktop-shift-selection/` is **untracked in git**, so no committed copy of the cert JSON, spec (afd77959) or y (f7ce3cb2) exists. bundles/claims.json still lists 59.63 as the showcase 10λ. HANDOFF has no log line for 56.40, and its last line says "59.632 stays the 10λ claim". week-results.md still says "pending review". The committed, two-checker 10λ value is 59.632339585071165.
3. **Source certificates for several claims live only in untracked run directories.** `runs/20261103T1209Z-desktop-certifier-sharpening/` holds the sources for 43.69, 59.63 and 67.32. `runs/20261103T0950Z-H100SXM-completion-L4-imchi2-eps2e-8-leaf/` holds 27.60. `runs/20261103T0751Z-…-completion-L2-solve/` holds 12.69. `runs/20261102T094700Z-…-recover-solver-rs/` holds 1.653. The bundles keep copies in `bundles/<name>/source/`, but the original directories, logs and traces are desktop-only. Check with `git status --short runs` (170 untracked entries).
4. **Several numbers cannot be reproduced from bytes.** 3λ fast GCD 20.689422 (spec b67c8e2e gone), 4λ fast GCD 27.703616 (spec f2e10da7 gone; it backs the showcase "within 0.4%"), and 4λ H200 dense 27.601783939 (G b20bd852 gone). Superseded certificates also lost inputs: the original 3λ tight 20.694912954, the first 2λ low-loss 205.116294566, and 0.5λ low loss 1.6530917779. See bundles/README.md "Claims that cannot be bundled".
5. **Some certificates were made with uncommitted certifier builds.** 34b399d8 produced 43.69, 46.33 (bundle source), 59.63 and 67.32. 698317e5 produced the 56.40 precommit cert. Later committed builds (5ef66954, f4f4a005, 8e8f46df) re-prove the same binary64 values, so the risk is provenance hygiene only. Bundles made after about 20:09Z on 11-03 record `verify2 tree_clean: false` (dbdd8a2 plus uncommitted changes) in `manifest.json`.
6. **Three bundles record `source_matches: false`.** They are modeconv-60x96, -phase and -published-code. The values appear to be the same binary64 printed with 16 against 17 digits (0.9786440515511001 against 0.97864405155110013). The flag likely comes from a string compare in `bundles/make_bundle.sh`. bundles/README.md nonetheless says "Every bundle matched its source certificate's bound". Check make_bundle.sh's comparison.
7. **The mode-converter bundles are not R-free in the certificate JSON.** In modeconv-60x96 (0.9786) and -phase (0.9771), `r_dependence.r_free` is false: c_ν y_ν is 1.4e-10 and 1.9e-10, and the trace bound is "not checked". R = 2300 rests on a float64 eigvalsh argument (audit (d)). The published-code 0.979 carries a correction of 5.6e-7 × R. The magnitudes are negligible, but formally these values are conditional on an uncertified R. R-free alternatives exist and are not bundled: 0.9786440513459465 (IPM with the multiplier fixed at 0) and 0.97706927 (R proven). G4 0.5λ low loss 1.653 also shows `r_free: false` with c_ν y_ν = 0.713. The audit says ν is the normalization row there. Confirm that the bundle's meta file (`runs/20261102T054126Z-…/certifier-meta.json`) declares it.
8. **The Princeton gaps rest on raster figure readings.** 2λ (235 ± 10) and 3λ (782 ± 15) were read once (g5b), from the arXiv raster only. The journal re-read covered only 0.5λ and 1λ. The paper's own Fig. 5 gives 863.9 at 4λ against about 1,300 in Fig. 2a, with no explanation, so Princeton's normalization at larger L is not pinned. The showcase calls the gap "provably 10–19% too loose". The ceilings here are proven. Princeton's values are figure readings, so "provably" overreaches. The support for consistency is that uncertified stock dolphindes on our instance gives 225–332 at 2λ and 769–824 at 3λ (gcd-calibration.md).
9. **Princeton readings disagree across the repo.** At 0.5λ: g5b and the showcase say 1.66 ± 0.03; the audit says 1.687 (arXiv) and 1.68 (journal). At 1λ: g5b says 4.4 ± 0.1; the audit says 4.35–4.39 (arXiv) and 4.33–4.36 (journal); the showcase says 4.37 ± 0.03, a band that excludes the journal's 4.33. The showcase's 100.4% at 0.5λ would be about 102% on the audit reading. The claim "Princeton's 1λ point is below what's provable" is public and about a published paper. It rests on these readings plus the dolphindes check (confidence 0.9; the falsifier, a released Fig. 2a script, is open).
10. **The Yale and DTU sizes are uncorroborated or inconsistent.** Showcase and frontier say "8,400 unknowns, about 10,000 s, interior point". docs/inner-solve-prior-art.md says the arXiv version gives no solver or time. The Sci. Adv. text is not in the repo. DTU's 1,849 is a different device. Both are cross-problem size comparisons.
11. **The page uses "tightest" and "Princeton's method" loosely.** The per-pixel Shor SDP is called "the tightest kind of bound". Gertler's redundant constraints and DTU's cross-correlation constraints give stronger relaxations. The 78,400 and 160,000 points are labeled "Princeton's own method", but they come from gcd/fast.py: a substantially modified GCD with 15 batched smooth-mode constraints per iteration, caps of 600–1000 (Princeton uses about 10), the true dual and a new line search.
12. **The low-loss "likely true value" lacks a certified lower side.** The 2λ "≈ 205.0 (within 0.13%)" uses an IPM primal estimate 204.849 at pinf 0.02, which is not a feasible point. The 3λ 687.16 solve stalled at iteration 120 and has no second solver or checker. The tighter certified values 4.573285 (1λ) and 205.116294 (2λ, completion) are not adopted or bundled. That is harmless but shows the headline is not the tightest certificate on disk.
13. **"0.97865" on the showcase** (the "How a bound works" landscape label and caption) does not match the certified 0.97864405. It is still a valid upper bound, but it is mis-rounded.
14. **The 2× resolution claim on the showcase omits a confound.** The 1,600 px note says the bound drop "shows the published grid was too coarse to pin the third digit". The audit's row (e) says the λ/120 grid samples the waveguide 3.3% wider, so the comparison is confounded. Its falsifier (a λ/180 run with the waveguide held at 0.25) is open. Fixed designs also move 3% across grids.
15. **The mode-converter ceilings beyond 400 px are conditional.** They need the phase equality plus a transmission floor τ (4×), and also a stored-energy cap M = 1000 (9×). The ceiling rises with M (0.99965 at 1e4, 0.99994 at 1e5). The project itself parked this line as "conditional, tight but narrow" at about 60% confidence (modeconv-frontier.md). The showcase panel shows conditional and unconditional ceilings in one size sequence. The 400 px point also uses a different constraint set (no phase equality) from the 1,560 and 3,660 px points.
16. **The GCD stand-in for the tight value is uncalibrated past 4λ.** Every 5–10λ point is GCD with no tight comparator. The 7λ tight run planned next (week-results "Next" 1) uses the 281-cell axis instance, while 43.69 is on the 280-cell offset instance. The two will not be directly comparable. The 4.025λ mirror gate value 27.7478 likewise must not be compared with 27.6018.
17. **Status documents are stale and conflict with the page.**
    - The README results table shows 7λ = 46.33, 4λ GCD = 27.7036 and no 10λ.
    - HANDOFF "Certifier" names 6478382b as canonical; the current committed source is f4f4a005.
    - The docs/l1-ldos-route.md "Result" table shows 2λ low loss 219.87 and 3λ low loss as not certified.
    - design-floors.md, site/data/design-floors.json and builder/design_ceilings.json use 219.87 and 699.75.
    - bundles/claims.json `where` fields are stale (59.63 is still labeled "showcase").
    - ledger.jsonl has no certified-result lines after about 11-03 10Z, so 43.69, 59.63, 56.40, 27.60 (completion) and all mode-converter floors are absent from it. ledger.jsonl is not a complete results ledger.
    - The showcase spend ($178) is stale.
18. **Instance bytes are environment-dependent.** Field instances rebuilt in another environment differ by about 9e-17 (HANDOFF log 297). The 3λ low-loss 699.75 cert used a rebuilt G (82fd58a7) different from the solver's (ae819eac). The 10λ 56.40 spec (afd77959) differs from the 59.63 spec (a95561e6) in the 16th digit of `scale`. None of these changes a printed value, but "same instance" across these certs is "same physics up to roundoff", not the same bytes.

---

# Part 5: Sources, prior art and external code

Repo: `.` (HEAD 1921f31943c1, 2026-11-04). Paths below are relative to it unless they start with `reports/` or `research_notes/` (both under `~/research-notes/2026-11-photonics-agents/`).

How this was built: `git grep` over tracked `*.md/*.py/*.rs/*.sh/*.toml` (runs/ and bundle sources excluded), the five HTML pages in `site/`, `reports/Photonics agent research opportunities.md`, and the eight `research_notes/` files. I also checked a few facts against primary material that exists only outside the repo (session scratch copies of the arXiv TeX sources, the Miller-Monticone PDF text at `scratch/crossover/tutorial/tut.txt`, the cuLoRADS/cuHALLaR/LoRADS downloads, and the dolphindes checkout at 759ef85) and fetched four arXiv abstract pages and the PMC page. Those external checks are marked **[checked here]**. Everything else is what the repo itself records.

Read-status vocabulary. The repo has three tagging schemes, used by different documents:

- `docs/constraint-selection-survey.md`: `[opened]` (a research agent loaded the text, full or partial), `[abstract]`, `[recalled]` (memory only).
- `docs/inner-solve-prior-art.md`: `[code]`, `[paper]` (read, often "via subagent"), `[log]`, `[measured]`, `[recalled]`.
- `docs/ml-systems-tricks.md` "Sources": "Opened" (abstract or text read 2026-11-03, "by me or by a literature subagent") versus "From memory".

Most other docs and all the code comments cite without a tag. "Opened" for a subagent read is weaker than a direct read, and `docs/inner-solve-prior-art.md` says so for several rows ("per subagent reading", "unverified by me").

---

## A. Photonics bounds

| # | Source (full citation) | What the project took | Repo files that depend on it | Read status in repo | Discrepancies the project found, or that I found |
|---|---|---|---|---|---|
| A1 | **Chao, Amaolo, Molesky, Rodriguez, "Bounds as blueprints: towards optimal and accelerated photonic inverse design"**, arXiv 2504.10469 (v1 only, 14 Apr 2025, physics.optics/math.OC). Journal: Opt. Express 34(5), 7337-7350 (9 Mar 2026), doi 10.1364/OE.585505. | Problem definition of the whole LDOS family: 2D TM point dipole, d = 0.2λ from an L×L design square, χ = 5 + i·1e-4, λ/40 FDFD, PML, η = LDOS/vacuum LDOS. Pixel-level Shor SDP and its dual (App. A.1), sparse field variable p' = G0 p (App. A.2), GCD (App. B). Comparison values: Fig. 2a "local dual" bound, Fig. 5 timing (L = 4λ, 3,751 s, 10 constraints), the 57,600-unknown frontier. The Optics Express citation itself was lifted from the Miller-Monticone reference list (entry 300, **[checked here]**). | `builder/ldos.py`, `builder/ldos_g.py`, `builder/ldos_field.py`, `builder/build_g4.py` (anchor 1.67 +-0.03 at 0.5λ), `builder/build_g5b.py`, `docs/g4-ldos-anchor.md`, `docs/g5b-princeton-reference.md`, `docs/correctness-audit.md` (Follow-up 1, 2, and "Journal version checked"), `docs/l1-ldos-route.md` "Prior art", `gcd/` (the method), `audit/fig2a_measure*.py`, `audit/fig2a_trace.py`, `audit/princeton_*.py`, `README.md` and `docs/g7-open-release.md` (the "LDOS emitter of arXiv 2504.10469" label), all `site/*.html`. 81 grep hits, the most-cited source. | **Read in full** from the arXiv TeX (`main.tex`, `the_appendix.tex`, figure rasters), per `docs/r-reduction.md` and `docs/g5b-princeton-reference.md`. Journal version: read from a 600 dpi render of page 6 only (`audit/fig2a_measure_journal.py`); the PDF is not in the repo. Survey tags it `[opened]`; `docs/ml-systems-tricks.md` lists it only as "abstract". | **(1) Fig. 2a at 1λ.** Dashed local-dual curve reads 4.35-4.39 (arXiv, tick-calibrated; 4.33-4.36 in the journal render). The project's certified pixel-level optimum for the stated setup is 4.5733051 (Im χ 1e-4). dolphindes' own pixel-level dual for the same setup is 4.5955. A GCD value must sit at or above the pixel dual, so 4.37 cannot be a valid ceiling for the stated setup (`docs/correctness-audit.md`, Follow-up 2, confidence 0.9). Public GCD with notebook settings lands at 25.26 at 1λ, never near 4.37. No single knob (d, Re χ, Im χ, L, grid) explains it; "design square one pixel short" fits both points (confidence 0.2, a guess). Cause is unresolved. **(2) Stale numbers.** `docs/g4-ldos-anchor.md` and `docs/g5b-princeton-reference.md` still say 4.4 +-0.1 at 1λ; the audit corrected this to 4.37 +-0.03 and says the "1.7σ" remark in `docs/l1-ldos-route.md` is wrong. `docs/g5b-princeton-reference.md` also still says "Code: Not released", which the audit's own dolphindes work contradicts. **(3) 0.5λ anchor.** Reads 1.66-1.69 (marker centroid 1.686 biased by overlapping markers; line extrapolation 1.66); project records 1.67 +-0.03; project certifies 1.6538 (8-cell source) vs dolphindes pixel dual 1.6556 and public GCD 1.684-1.686. The 8-cell vs 9-cell source convention moves η by 0.11 per cell (4%), and the paper never defines d, so the third digit is not confirmed (audit: 0.6 confidence on the third digit). **(4) Fig. 5 vs Fig. 2a.** Fig. 5 (L = 4λ) shows bounds 864-1,052; Fig. 2a reads about 1,300 at L = 4λ. The paper does not explain it (`docs/g5b-princeton-reference.md`). **(5) Im χ mismatch.** README/g7 call the Im χ = 1e-2 ladder "the LDOS emitter of arXiv 2504.10469", but the paper's figure uses 1e-4. The 1e-2 numbers (3.8100940 at 1λ, 12.693391 at 2λ, 27.601784 at 4λ, 46.33 at 7λ) have no published comparator. Only the 0.5λ and 1λ Im χ 1e-4 instances touch the paper. **(6) "Largest published tight 2D bound = 57,600"** (`docs/modeconv-frontier.md` l.26-27): the paper's 57,600 comes from GCD, which is not tight. The doc's own `docs/inner-solve-prior-art.md` says GCD is an upper bound on the pixel dual. |
| A2 | **Chao, Kuate Defo, Molesky, Rodriguez, "Maximum Electromagnetic Local Density of States via Material Structuring"**, arXiv 2209.08668 (2022). Published version: **not recorded** in repo or report. | Constraint form (eq. 7 and SI: U = conj(χ)^-1 - G0^H positive definite), the null space of Asym(G) (conditioning mechanism), "in-house BFGS" prior art. The report cites its gap claim ("about 1.5% on toys to about 10x on LDOS"). | `builder/build_g4.py` l.118, l.137; `docs/l1-ldos-route.md`; `docs/g4-ldos-anchor.md`; `docs/inner-solve-prior-art.md`; `docs/constraint-selection-survey.md`. | Survey: `[opened]`. TeX source (`Main_text.tex`, `Supp_Info.tex`) exists in scratch. `research_notes/.../performance_bounds.md` says its read "covered only the first ~100k characters" and "no numeric ratio table". | `docs/g4-ldos-anchor.md` says it was "passed over" as an anchor because its finite-size bounds use lossless χ = 4. No numeric reconciliation was attempted. The report's "about 10x on LDOS" is attributed to this paper and not independently checked. |
| A3 | **Molesky, Chao, Amaolo, Rodriguez, "Inferring Structure via Duality for Photonic Inverse Design"**, arXiv 2504.14083 (companion theory). | Background only (verlan). | `docs/constraint-selection-survey.md` row; `research_notes` only otherwise. | Survey `[opened]`; research note "abstract". | None found. |
| A4 | **Virally, Molesky, Chao, Amaolo, Rodriguez, "Indexed singular value bounds on scattering operators: How many channels can a photonic device support?"**, arXiv 2510.01128 (v1 1 Oct 2025, v2 5 Jul 2026). | Only remark at `main.tex` l.909 about low-loss numerical stability; the doc checks that it reports no LDOS bounds. | `docs/g5b-princeton-reference.md`, `docs/r-reduction.md`; `site/frontier.html`. | **Read** (TeX in scratch; line numbers cited). | Which version (v1 or v2) was read is not recorded. Author order differs between the repo ("Virally, Chao, Amaolo, Rodriguez, Molesky") and the TeX header (Virally, Molesky, Chao, Amaolo, Rodriguez) **[checked here]**. |
| A5 | **dolphindes** (physical-design-bounds/dolphindes), commit `759ef85ab2a29c628a4481619f7b52aff583a50f`, `__version__` 0.2.2 (CITATION.cff says 0.2.1). MIT, "Copyright (c) 2025 DolphinDes contributors". First GCD commit ec2d8a6 (13 Jun 2025), after the paper's 14 Apr 2025 date. | Code: `get_GaaInv` (PML/FDFD setup), the `run_gcd` loop and inner Newton/BFGS solve, the LDOS_gcd notebook problem setup. Comparison values: notebook case 1.5328761 (reproduced 1.5328753), pixel-level duals 4.595511 (1λ) and 1.655647 (0.5λ), 1.5639 vs 1.5329 for GCD(10) vs 800 pixel constraints. | `gcd/{fast,variants,gcd_run,calib_run,fast_setup}.py`, `gcd/gpu_setup.sh`, `check.sh` (fetches and sha-checks a codeload tarball), `audit/dolphindes_pixel_dual.py`, `audit/princeton_gcd_psd.py`, `gcd/DOLPHINDES_LICENSE`. 40+ files record the pin. | **Code read** and run. Version recorded as 0.2.2 in `docs/gcd-certified-ldos.md`. | The paper's Fig. 2a predates GCD in the repo, so the public code cannot be the figure's generator (audit). Later upstream fixes (PR #51 PSD-boundary Hessian, PR #55 `gcd_bug_fixes`, Dec 2025 polar "area scaling") are not in the pin. The project calls dolphindes "stock" and compares against 759ef85 only. |
| A6 | **Angeris, Diamandis, Vučković, Boyd, "Bounds on Efficiency Metrics in Photonics"**, arXiv 2204.05243 (v1 11 Apr 2022, v2 28 Jun 2023). Journal per repo: ACS Photonics 10(8):2521 (2023); the arXiv page lists no journal reference **[checked here]**. | Problem definition of the mode converter (60×96 grid, 400-pixel design square, purity bound 0.981 vs best design 0.966), the SDP relaxation, Sec. 4.1 dropped constraint θ'_{n+i} = θ'_i, Sec. 4.2 objective. | `builder/modeconv.py`, `builder/modeconv_floor.py`, `builder/modeconv_scale*.py`, `builder/build.py`, `audit/g1_forward.py`, `docs/g1-formulation-questions.md`, `docs/g5a-stanford-scaling.md`, `docs/modeconv-frontier.md`, `docs/friend-note-draft.md`, G1/G2/G3/G5a gates in HANDOFF.md, `README.md`/`docs/g7-open-release.md`. 48 grep hits. | **Read** from TeX; code compared line by line. `docs/correctness-audit.md` says the ACS Photonics page "was not reachable, so its numbers are unchecked". Which of v1/v2 matches the code is not recorded. | **Factor of 2** (code, not paper): `PhysicalBounds.jl` `construct_matrices` writes `-b_i` at both (i,end) and (end,i), giving `y_i^2 + y_i(Gy)_i - 2 b_i y_i α`; physics needs coefficient 1. Julia design (purity 0.9659) violates 196/800 coded rows (max 3.5e-3) and satisfies all corrected rows (max 4e-18). Converged coded SDP: 0.979035-0.979039; corrected: certified 0.978645; paper 0.981 and SCS 3.3.1 eps 1e-4 give 0.981499/0.981513. So 0.981 is a loose solve of an SDP that is itself not a relaxation of the physics. Not found reported anywhere (repo has no issues; no commit since 2023-05-25; no erratum between v1 and v2). Upstream not told (rule: no outreach; draft in `docs/friend-note-draft.md`). **Weighting:** the code multiplies target field and mode vector by `sqrt(1 + contrast)` on the output column (confirmed in `paper/mode-converter.jl` l.60-65, 87 **[checked here]**) while Sec. 4.2 writes a plain selector R. With that weight, modes 2 and 4 overlap 0.44 (vs 0.015 plain); the Julia design scores 0.9659 weighted but 0.8600 unweighted. Every G1 number, and the paper's 0.981, bounds the weighted metric, "not power in mode 2". The unweighted bound was never solved ("not run; needs one CSDP solve"). **Solver:** paper text says SCS; `mode-converter.jl` l.139-147 calls COSMO; SCS 3.3.1 reproduces 0.9815. **Phase equality:** project's 0.9770677 comes from restoring the paper's own dropped θ' constraint. **Grid:** no refinement study in paper or code; the project's 400 → 1600 px comparison mixes refinement with a 3.3% wider waveguide (inclusive `|y-0.5| <= 0.125` sampling). |
| A7 | **cvxgrp/PhysicalBounds.jl** commit `d21134429361e5a9a2a9750fa0ca2f668dbbec22` (short `d211344` in all but `site/showcase.html`) and **cvxgrp/WaveOperators.jl** commit `2a5c2f4` (short hash only; full hash never recorded). Both MIT, "Copyright (c) 2021 Guillermo Angeris, Theo Diamandis" **[checked here]**. Environment: Julia 1.12, JuMP 1.32.1, SCS.jl 2.7.1 (SCS 3.3.1), COSMO 0.8.11. | Ported line by line into `builder/modeconv.py` (Green's operator kernel, `construct_matrices`, L-BFGS heuristic in `modeconv_scale_design.py`). Reference outputs 0.981499, 0.965906. | `builder/modeconv*.py`, `builder/build.py`, `builder/README.md` ("lived in a scratch depot and is not part of this repo"), `builder/MODECONV_LICENSE`, `site/showcase.html` (permalink to `src/construct_sdp.jl#L51-L59`). | Code **run unmodified** (runs/20261101T234000Z-cpu-g1-original-julia-physicalbounds-scs). Python port matches Julia matrices to 6e-14, output-mode overlap 1 - 1e-16. | The Julia environment is not reproducible from the repo (scratch depot). `modeconv.py` mirrors the factor-2 bug in `-pbjl` instances on purpose and the corrected form in the default. The research note dates the repos 2023-05-25 and 2022-11-20 (`gh api`); the pinned commits are not checked against those dates. |
| A8 | **Miller and Monticone, "Fundamental limits in photonics and electromagnetics: a tutorial"**, arXiv 2605.24738 (v1, 23 May 2026, 140 pp., 48 figs, 412 refs) **[checked here]**. | Framing ("scale is the first open problem"; "standard SDP runtime scales as N^3.5 or N^4"), §5.3 constraint-selection strategies, Open Question 11, Fig. 31(d), the Optics Express reference for A1 (entry 300), the Gertler journal reference (entry 296). | `docs/g7-open-release.md`, `docs/constraint-selection-survey.md`, `docs/correctness-audit.md` l.186, `reports/` rank-1 section, `site/*.html`. | **Opened**: full PDF text saved at `scratch/crossover/tutorial/tut.txt`; report says "quotes and the zero count for 'GPU' checked against the PDF text". Early research note (`performance_bounds.md`) could not read §5.3 or OQ8+ through its fetch tool, so the later `[opened]` tag rests on the PDF read. | **Misattribution check:** `docs/correctness-audit.md` (b) says "Gertler et al. (2303.17691 SM) and the Miller-Monticone tutorial note that Angeris et al. dropped" the phase equality. In the sources I checked, the tutorial cites only Angeris-Vučković-Boyd 2021 (entry 297, not 2204.05243) at l.5126 ("proposed in Ref. [297], but a crucial cross-constraint from the complex-valued nature…") and Gertler's SM discusses "Angeris2021". Only Dalklint et al. (l.312) name the 2023 efficiency-bounds paper ("angeris2023bounds") as neglecting the constraint. |
| A9 | **Dalklint, Christiansen, Sigmund, "On performance bounds for topology optimization"**, arXiv 2410.20375 (v1 27 Oct 2024) **[checked here]**. Journal: repo says Struct. Multidisc. Optim. 2025; **not verified**. | Phase equality as "cross-correlation constraints" (thetaConst1), "critical" for useful bounds; mesh-dependence of bounds; 1,849 design variables with MOSEK in CVX; gaps 0.07-0.33%; the report's "54-95% gap on the resonating plate"; the report's "DTU solved the bound slower than the topology optimization". | `docs/correctness-audit.md` (b), (issue 2), `docs/constraint-selection-survey.md`, `docs/friend-note-draft.md`, `docs/modeconv-frontier.md`, `site/frontier.html`, `site/showcase.html`. | Survey `[opened]`; TeX in scratch. | Their mode converter is a different geometry (bound 1.0000 vs design 0.9993), so it does not test the factor of 2. The "1,849" figure appears in the repo and report but I did not find it in the arXiv TeX; it may be derived from a grid size. `site/showcase.html` calls it "the largest published tight mode-converter bound"; no check of that superlative is recorded. |
| A10 | **Gertler, Kuang, Christie, Li, Miller, "Many photonic design problems are sparse QCQPs"**, Sci. Adv. 11, eadl3237 (2025), doi 10.1126/sciadv.adl3237, PMC11706238 **[checked here]**. arXiv 2303.17691 is titled "Many Physical Design Problems are Sparse QCQPs", v1 only (30 Mar 2023), **four authors (no Hao Li)** **[checked here]**. | Chordal decomposition of sparse QCQP (SparseCoLO), redundant products over the non-design region, near-linear scaling to 100λ on quasi-1D metalenses; largest case "8400×8400 operator, slightly more than 10,000 s" (report/showcase). | `docs/constraint-selection-survey.md`, `docs/correctness-audit.md`, `docs/inner-solve-prior-art.md`, `docs/l1-ldos-route.md`, `HANDOFF.md` l.263, `site/showcase.html`, `site/frontier.html`. | arXiv version `[opened]` (TeX in scratch); the journal text was read through the PMC page only in the report ("PMC full text"). | **Version mismatch:** the repo cites the 5-author journal paper with the arXiv id of the 4-author preprint. Content from the Sci. Adv. text (e.g. the 8,400 / 10,000 s figures, the journal-added material) may not be in 2303.17691 v1. `research_notes/.../performance_bounds.md` §1 says "The 'Gertler/Gerardo' name in the brief did not match anything I found"; the survey later finds the paper. The "8,400 unknowns" figure is described as an operator size in the report and as "unknowns" in showcase.html; the survey does not say which. |
| A11 | **Kuang and Miller, "Computational bounds to light-matter interactions via local conservation laws"**, Phys. Rev. Lett. 125, 263607 (2020), arXiv 2008.13325. **Kuang, "Fundamental Limits of Nanophotonic Design"**, Yale PhD thesis, arXiv 2308.08698 **[checked here: thesis title]**. | Maximal-violation constraint rule (same quantity as GCD's gradient field); thesis claim that local-constraint SDP costs O(N^4) and does not scale past N ≈ 10^3; Burer-Monteiro/Frank-Wolfe listed as future work. | `docs/constraint-selection-survey.md`, `docs/inner-solve-prior-art.md`, `docs/l1-ldos-route.md`, `research/cgen/rip.py`. | Survey `[opened]` for paper, thesis §3.2 and App. H.2. | None found. |
| A12 | **Angeris, Vučković, Boyd, "Heuristic methods and performance bounds for photonic design"**, Opt. Express 2021, arXiv 2011.08002; **"Computational Bounds for Photonic Design"**, ACS Photonics 6(5), 2019, arXiv 1811.12936. | Diagonal-dual comparison (1D 0.639 vs 0.634; 2D 251×251 in 48.5 s); the open-problem list "standard benchmarks for heuristics and bounds". | `docs/constraint-selection-survey.md`, `docs/inner-solve-prior-art.md`, `site/frontier.html`. | 2011.08002 `[opened]` (ar5iv via summarizer in the research note); 1811.12936 `[recalled]`. | The research note flags that its numbers came "through a summarizer" and should be re-checked against the PDF; no re-check is recorded. |
| A13 | Molesky/Rodriguez-group background: Molesky, Chao, Rodriguez hierarchical T-operator bounds (PRR 2020, arXiv 2008.08168); T-operator limits on optical communication (arXiv 2102.10175); Amaolo et al. heterostructures (arXiv 2307.00629, SI); Chao et al. physical-limits review (arXiv 2109.05667); Molesky et al. global T-operator bounds (arXiv 2001.11531), Amaolo Shannon capacity (arXiv 2409.02089). | Survey table rows and the report's gap statements only. No method, parameter or code taken. | `docs/constraint-selection-survey.md`; `research_notes/.../performance_bounds.md`. | Survey: 2008.08168, 2102.10175, 2307.00629 (SI), 2109.05667 `[opened]`; 2001.11531 and 2409.02089 appear only in the research note (arXiv abstract level). | Amaolo SI blames the dual solver for a looser bound at more constraints; the survey says at project sizes the solver costs GCD only 0.1-0.3%. Molesky et al. "Inverse design in nanophotonics" (Nat. Photon. 2018) is not cited anywhere in the repo. |
| A14 | **Piggott et al., 2015 wavelength demultiplexer** (Nat. Photon. 9, 374) | **Not in the repo, report or notes.** Only "Piggott et al. 2019" foundry-constraint work appears (`research_notes/.../other_photonics_targets.md` l.165, `tooling_cost_pitfalls.md` l.116). | none | not read | The brief for Part 5 lists it; the project did not use it. Report/note state no bound exists for demultiplexer problems. |
| A15 | Other photonics papers used only by the report: Ma-Pestourie-Johnson 2503.03342; Capek/Jelinek 2609.21248; del Hougne 2608.30729; Kienesberger et al. 2606.16724; Li et al. 2409.20351; invrs-gym 2410.24132; Liu and Poon 2506.16665; Hiesener et al. 2503.00199; Flexcompute 2606.00915; NanoComp photonics-opt-testbed issues #69/#34/#31. | Context, risk framing and the weekly plan in the report. None feeds code or numbers in `bounds/`. | `reports/Photonics agent research opportunities.md`, `research_notes/*`. | Mostly "abstract" or "search summary"; some marked "title only". | The report's priors (55% useful result, 40% stall risk, 20% scoop) are judgments, not sourced. The report's rank-1 premise ("bounds loose by orders of magnitude does not match these papers") rests on A2's claim. |

---

## B. Optimization and SDP

| # | Source | What the project took | Repo files | Read status | Notes |
|---|---|---|---|---|---|
| B1 | **Benson, Ye, Zhang, "Solving large-scale sparse semidefinite programs for combinatorial optimization"**, SIAM J. Optim. 10 (2000); **Benson and Ye, "Algorithm 875: DSDP5", ACM TOMS 34 (2008)**; DSDP page https://www.mcs.anl.gov/hs/software/DSDP; HDSDP, arXiv 2207.13862 (Sec. 3.2). | The rank-structured Schur complement (each pixel constraint is rank-2, so a Schur entry is a sum of four products and one iteration is about a dozen n^3 GEMMs); DSDP-style dual scaling in `archive/sparse-ipm/proto_ds.py` and `research/cgen/rip.py`. | `docs/l1-ldos-route.md` l.153-154, `docs/inner-solve-prior-art.md`, `docs/sparse-ldos-ipm.md`, `docs/constraint-selection-survey.md`, `site/showcase.html`. | Survey: `[recalled]`. HDSDP: cited with section number, no tag. | `site/showcase.html` calls DSDP "the interior-point method behind the breakthrough here". The solver of record is a primal-dual HKM + Mehrotra method (B2); only the rank-1 Schur trick is DSDP/HDSDP's. DSDP is a dual-only method and the project's attempt at it stalled (`docs/sparse-ldos-ipm.md` l.149-162). |
| B2 | **HKM direction** (Helmberg-Rendl-Vanderbei-Wolkowicz 1996; Kojima-Shindoh-Hara 1997; Monteiro 1997) and **Mehrotra's predictor-corrector** (1992), as implemented in **SDPT3** (Toh, Todd, Tütüncü 1999; Tütüncü-Toh-Todd 2003). | HKM Schur matrix `M_ij = Re tr(F_i X F_j W)`; Mehrotra corrector; SDPT3's centering exponent (e = 1 after a short predictor step, else max(1, 3·min(ap,ad)^2), capped at 3 once μ <= 1e-6) and step fraction 0.9 + 0.09·min(ap,ad); SDPT3 `infeaspt`-style start. Iteration counts fell 62 → 39 at 0.5λ, 91 → 52 at 1λ. | `ipm/ldos_ipm.py` (`centering`, `step_fraction`), `ipm/sdpa_ipm.py`, `ipm/block_ipm.py`, `completion/cipm.py`, `archive/sparse-ipm/sparse_ipm.py`, `docs/l1-ldos-route.md` "Step rule", `docs/modeconv-frontier.md`. | **No citation, year or read-tag in the repo for HKM, Mehrotra or SDPT3.** SDPT3 source is not in scratch. Treat as recalled. | Rule text matches what I recall of SDPT3. No test shows it matches SDPT3 numerically, and the doc claims only "SDPT3's rules". The only SDPT3 citation with a hedge is the survey's OPF row. |
| B3 | **CSDP 6.1.1** (nixpkgs `csdp`), **SCS 3.3.1**, **Clarabel 0.11.1**, CVXPY, all via nixpkgs rev `fe13242281a67641c0102cdb1087f0ebe586c7df`. | Reference CPU solves (G0, G1, G4); SCS reproduces the Stanford 0.9815; CSDP gives high-accuracy G1. | `builder/env.sh`, `builder/solve_cpu.py`, `builder/README.md`. | Used and run; no paper citations (Borchers 1999; O'Donoghue et al. 2016/2021; Goulart-Chen 2024). | Citations absent. |
| B4 | **Burer and Monteiro**, Math. Program. 95 (2003) and 103 (2005); **Boumal, Voroninski, Bandeira**, "The non-convex Burer-Monteiro approach works on smooth semidefinite programs", NeurIPS 2016, arXiv 1606.04970, and "Deterministic guarantees…", arXiv 1804.02008; **Waldspurger and Waters**, arXiv 1812.03046; Journée et al. 2010; Ding and Udell, arXiv 2002.10673; Yurtsever-Tropp-Udell line (via the tutorial). | Explanation of why the low-rank solver stalls: near-degenerate optimum, gap of S* (3.7e-6 at 0.5λ → ~1e-9 at 2λ), rank deficiency means no spurious local minimum, Pataki bound r(r+1)/2 > m needs r ≥ 80 at m ≈ 3,200. | `docs/inner-solve-prior-art.md` l.59-85, `docs/ml-systems-tricks.md`, `archive/solver-rs/`, `site/showcase.html`. | Tagged **[recalled, 0.85]** except Waldspurger-Waters ("abstract read"); Ding-Udell **[recalled, 0.6]** in prior-art doc but "Opened" in ml-systems-tricks (inconsistent tags for the same paper). | The stall mechanism is a project measurement; the literature links are context. Boumal 1804.02008 appears only on the showcase page as "follow-up". |
| B5 | **LoRADS**: Han, Li, Lin, Chen, Deng, Ge, Liu, Ye, "A Low-Rank ADMM Splitting Approach for Semidefinite Programming", arXiv 2403.09133 (v3). Code `COPT-Public/LoRADS` commit `cdf0950` (2025-06-18), MIT. **cuLoRADS**: Han, Lin, Liu, Chen, Deng, Ge, Ye, "Accelerating Low-Rank Factorization-Based Semidefinite Programming Algorithms on GPU", arXiv 2407.15049 (v3, 24 Aug 2024) **[checked here]**; binary v1.1.0 (`cuLoRADS-1.1.0-linux-x86_64.tar.zst`, sha256 6f055f88…7496c), Apache-2.0 for the binary package; source **not** included; bundles Julia runtime, CUDA.jl, NVIDIA CUDA user-space components under their own licenses (NOTICE, THIRD_PARTY_NOTICES) **[checked here]**. | Solver tried first (G2, G3, G4 GPU gates); algorithmic reading of LoRADS source for solver-rs design (L-BFGS memory 2, 0.1/ρ inner stop, 800-step cap, ADMM phase); 1/1000 dual rescale discovered empirically. | `archive/culorads/` (CONVENTIONS.md, remote/install.sh), `archive/solver-rs/`, `docs/archive/solver-design.md`, `docs/inner-solve-prior-art.md`, `HANDOFF.md` G2-G4 rows, `site/*.html`. | Papers saved as PDF+text (`scratch/lorads/papers`); LoRADS source read at line level (`lorads_alm.c:1206`, etc.). Report claims checked: "10^7×10^7 MaxCut in 10 s to 1 min on H100" matches the abstract **[checked here]**. | Report says "cuLoRADS repo is Apache-2.0": true for the binary package; the implementation source is closed. cuLoRADS returns `dual` 1000× too large on G1 (undocumented upstream; project's finding). With defaults it certifies 83.85 on G1 and "Problem Solved" is printed anyway. |
| B6 | **HALLaR / cuHALLaR**: Aguirre, Cifuentes, Guigues, Monteiro, Nascimento, Sujanani, "cuHALLaR: A GPU Accelerated Low-Rank Augmented Lagrangian Method for Large-Scale Semidefinite Programming", arXiv 2505.13719 (v2, 24 Oct 2025) **[checked here]**; HALLaR arXiv 2401.12490. Repo `OPTHALLaR/cuHALLaR` @ `790680ff374dcea8d41ab9b23e9501cfa93906bd` (2026-08-17), binary only (git-lfs `cuHALLaR.tar.xz`, sha256 d7d97261…9c1c2). | Second GPU solver tried; sign conventions; "cuHALLaR bound is c.y + tau·theta"; HALLaR's Frank-Wolfe rank step considered for solver-rs. | `archive/culorads/CONVENTIONS.md`, `HANDOFF.md` 2026-11-01 entry, `docs/inner-solve-prior-art.md`, `docs/archive/gpu-performance-plan.md`. | Paper saved and text read; tests run on 3 max-eig instances only. | **License obligation:** repo `LICENSE` is MIT but the README limits free use to academic work; HANDOFF: "ask Ian". Never run on G1 (needs trace bound and merged blocks; crashes on multi-block SDPA). The report's "8 million by 300 million" matches the abstract/text **[checked here]**. |
| B7 | Chordal sparsity and completion: Fukuda-Kojima-Murota-Nakata, SIOPT 11 (2001); Nakata et al., Math. Program. 95 (2003); **SDPA-C** (Yamashita and Nakata, 2015, "Fast implementation for SDPs with positive matrix completion", arXiv 1310.6919); Vandenberghe and Andersen, "Chordal graphs and semidefinite optimization", Found. Trends Optim. 1(4) 2015; Zhang-Lavaei 1703.10973 / 1710.03475; Kim-Kojima-Waki SFSDP; SparseCoLO. | The completion IPM: X stored on a chordal extension, maxdet completion in the search direction, supernodal elimination tree (certified 4λ on one H100, 7λ plan). | `completion/{cipm,chordal,devops,field}.py`, `research/memory/completion_ipm.py` ("SDPA-C style"), `docs/ml-systems-tricks.md` §2, `docs/constraint-selection-survey.md`. | Fukuda/Nakata: **From memory** (ml-systems-tricks) / `[recalled]`; Vandenberghe-Andersen `[opened §9-10, 14]`; Yamashita-Nakata and Zhang-Lavaei "Opened". | The "clique formula for the maxdet completion's inverse factor" was "verified numerically in completion_ipm.py's self-check", so the key identity is tested, not only cited. |
| B8 | **Jansson, Chaykin, Keil, "Rigorous error bounds for the optimal value in semidefinite programming"**, SIAM J. Numer. Anal. 46 (2007) (url: optimization-online.org/2005/01/1047); **VSDP**. | Certificate logic: lower-bound λ_min of the dual slack, correct along the identity direction F_ν (Weyl), and bound tr X when λ_min < 0 (the "R" trace bound). HANDOFF l.218 adopts VSDP's "second route": strict feasibility F(y) ≥ εI with zero correction. | `certifier/`, `verify2/`, `docs/r-reduction.md`, `docs/sparse-certificate.md`, `site/showcase.html` ("prior art for this project's checker"). | Survey: **[opened]**. Not cited in `certifier/README.md`. | The certifier README derives its guarantee from first principles. No code from VSDP. The showcase's "the checker here follows the same idea at frontier sizes" is a characterization, not a comparison; no test against VSDP exists. |
| B9 | **Ozaki scheme** (Ozaki, Ogita, Oishi, Rump 2012, error-free matrix-product splitting) used in `verify2/`; **Ozaki Scheme II** arXiv 2504.08009; Ozaki-II ZGEMM arXiv 2512.08321; cuBLAS emulated fp64 arXiv 2511.13778. | verify2's exact residual is "exact slice products (Ozaki splitting) plus Sum2". The 2504/2512/2511 papers are used only to rule out emulated-fp64 GPUs for certification and to price Blackwell. | `verify2/README.md` l.79, `verify2/verify2.py`; `docs/ml-systems-tricks.md` l.365, 524-526; `bench/gpu-research/gpubench.cu`. | The 2012 Ozaki-Ogita-Oishi-Rump paper is **not cited**. 2504.08009 is "Opened". | The scheme verify2 uses is the 2012 one, but only the GPU-emulation papers are listed. |
| B10 | **cuDSS** (NVIDIA; via nvmath-python bindings) and **cuSOLVER/cuBLAS/CuPy** (`cupy-cuda13x`, CuPy 14.2.0 in one log). | cuDSS HPD factorization for fast GCD on GPU; `cusolver.dpotrf/potrs/potri` in-place Schur factorization in the completion IPM; MI300X/Blackwell fp64 price/perf numbers from NVIDIA product pages. | `gcd/fast_gpu.py`, `gcd/cudss_*.py`, `completion/devops.py`, `completion/ooc_cholesky.py`, `ipm/ldos_ipm_gpu.py`. | Used. cuDSS/nvmath version not pinned in any file I found. | Proprietary NVIDIA terms, see D. |
| B11 | Constraint-selection and adjacent-field literature in the survey (Gondzio, Mitchell, Engau-Anjos-Vannelli, Krishnan-Mitchell, Fercoq 1505.03410, D'Ambrosio 1507.00990, Yurtsever SketchyCGAL 1912.02949, Bluhm 1707.09863, Bellavia-Gondzio-Porcelli, Helmberg-Rendl, Ding-Grimmer 2008.07067, OPF papers 1404.5071, 1603.05188, 1709.04376, 1504.06770, 1806.08620, BiqMac, Gaar-Rendl 2006.04571, TSSOS 1912.08899/2003.03210, 2-RDM). Prior-art table in `inner-solve-prior-art.md`: SDPLR/SDPLR+, ManiSDP 2303.01722, SDPNAL+, STRIDE, PrecGD 2206.03345, Tang-Toh 2605.17089, Mittelmann benchmarks (plato.asu.edu, 2026-10-28), COPT 9, MOSEK 11. | "No published method reaches this gap"; ranked recommendation (IPM; dual-only DSDP at 7λ; GCD as fallback). Several rows copied numbers (e.g. Eltved: Mosek 159/159, SDPT3 52). | `docs/constraint-selection-survey.md`, `docs/inner-solve-prior-art.md`, `docs/ml-systems-tricks.md`. | Mixed: many `[opened]`, several `[abstract]`/`[recalled]`/"search summary"/"per subagent reading"/"unverified by me" (Tang-Toh 2605.17089). "No GPU IPM for SDP found 2024-2026" is a negative search result (confidence 0.65). | The falsifiers named in these docs are the right tests for the prior-art claims (e.g. "no published low-rank or first-order method converges at a gap this small", confidence 0.85). Rows tagged `[paper]` rest on subagent summaries that were only partly re-checked (dolphindes and LoRADS pointers were re-checked). |

---

## C. Numerical analysis behind the certified error bounds

| Reference | Used for | Where | Cited in repo? |
|---|---|---|---|
| **Higham γ_k = ku/(1-ku)** (*Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM 2002) | Summation/dot-product error: any tree where each term passes through ≤ k additions is off by ≤ γ_k Σ\|y_i\|; code uses `gamma_bound(k) = 2ku`, refused when ku > 0.01 | `certifier/src/exact.rs` l.18-25, `docs/certifier-sharpening.md` ("Floating-point model"), `verify2/README.md` (γ_N^2) | Name only, in a comment. No book, edition or theorem number. Cholesky backward-error forms (|ΔA| ≤ γ_{n+1}\|L\|\|L^T\|) used in the dense residual are not attributed to any source. |
| **Ogita, Rump, Oishi, "Accurate sum and dot product"** (SISC 26, 2005): TwoSum, Dot2, Sum2; **Dekker 1971** TwoProduct; **Knuth TAOCP** TwoSum | Double-double LDL^H witness and compensated residuals | `certifier/src/{dd_ldl,dense_bound,sparse_bound}.rs`, `docs/certifier-sharpening.md` l.95, 117, `verify2/verify2.py` l.19, 293 | Names only, in comments; no year or venue. |
| **Weyl's inequality**, **Gershgorin**, **Collatz-Wielandt** bound on spectral radius | λ_min lower bounds and ‖R‖₂ bounds | `certifier/README.md` l.100, 415, 621; `certifier/src/{bound,certify,dense_certify}.rs`; `docs/certifier-sharpening.md` | Textbook results. Proofs are written out in `certifier/README.md` and `docs/certifier-sharpening.md`, so the auditor should check the derivations rather than a source. |
| **Exact rational arithmetic** (`num-rational`), decimal-exact input reading | "Exact" inputs and certified objective | `certifier/src/exact.rs`, `certifier/Cargo.toml` | Crates only. |
| Rump-style verified computing, *Verification methods* (Acta Numerica 2010) | Not cited | none | Not in repo. Only Jansson-Chaykin-Keil (B8) is named as prior art. |

The two error bounds the guarantee rests on (the `sparse_bound.rs::residual_entries_dd` residual bound and the `dense_bound.rs` compensated residual) are the project's own derivations. They are checked by planted-dual tests (166 planted bad duals, 114 on G0 in verify2, 10 infeasible planted duals refused at 0.5λ-10λ) and by a second checker, not by external review.

---

## D. External code, pins and licenses

| Component | Pin | License (as recorded / as I found) | Where used | Obligation or issue |
|---|---|---|---|---|
| dolphindes | git `759ef85ab2a29c628a4481619f7b52aff583a50f`, 0.2.2; check.sh downloads `codeload.github.com/physical-design-bounds/dolphindes/tar.gz/759ef85…` and checks a hash | MIT, © 2025 DolphinDes contributors **[checked here]** | `gcd/` adapted (listed files in `gcd/DOLPHINDES_LICENSE`), `audit/` | Notice file exists and lists adapted files. `gcd/make_spec_and_y.py` and `gcd/cert_local.sh` consume dolphindes output but are not in the adapted-file list. CITATION.cff asks to cite "Dolphindes Contributors"; the repo does not (the paper A1 is cited instead). |
| PhysicalBounds.jl | `d21134429361e5a9a2a9750fa0ca2f668dbbec22` | MIT, © 2021 Angeris, Diamandis | `builder/modeconv*.py` port | `builder/MODECONV_LICENSE` present. |
| WaveOperators.jl | `2a5c2f4` (short) | MIT, © 2021 Angeris, Diamandis | same | Full SHA not recorded; check against the repo history. |
| faer | `faer = 0.24.4`, `faer-traits 0.24.0` (`certifier/Cargo.lock`) | MIT/Apache-2.0 (crate metadata; not recorded in repo) | `certifier/` (LLT/LDL witnesses, sparse linalg, rayon) | Rust crates also listed: matfile 0.5.0, num-bigint 0.4.6, num-rational 0.4.2, serde_json 1.0.154 (arbitrary_precision), sha2 0.11.1, thiserror 2.0.21, assertables 10.1.0. No `cargo-deny`/license report in repo. |
| SuiteSparse CHOLMOD via scikit-sparse 0.5.0 (`pip install scikit-sparse==0.5.0`; nixpkgs `suitesparse` at rev fe13242…) | scikit-sparse <0.5 is used on some pods (`gcd/gpu_setup.sh`, `docs/gcd-calibration.md` l.199: "scikit-sparse<0.5"); 0.5.0 elsewhere | README: "CHOLMOD is LGPL". My recollection of SuiteSparse: Core/Check/Cholesky modules are LGPL but Supernodal/Modify/MatrixOps are GPL, and the supernodal path is what large factorizations use | `env/sparse.sh`, `completion/`, `gcd/fast.py`, `ipm/`, `builder/ldos_field.py` | Runtime dependency only (not redistributed). Verify the module licences before any binary or container release. scikit-sparse 0.4 does not refuse indefinite matrices by default (`docs/gcd-fast.md` l.186). Two scikit-sparse versions are in use, so reproducing a GCD number needs the same one. |
| cuDSS / nvmath-python / CUDA, cuBLAS, cuSOLVER | not pinned | NVIDIA license terms (proprietary; README says "cuDSS is NVIDIA's") | `gcd/fast_gpu.py`, `completion/devops.py` | Cannot be redistributed in the release (g7); users install them. |
| cuLoRADS 1.1.0 binary | sha256 above | Apache-2.0 on the package; implementation closed; bundles NVIDIA CUDA user-space components under NVIDIA terms | `archive/culorads/` (archived) | Archived, so not part of the G7 release. |
| cuHALLaR | `790680ff…` | MIT `LICENSE` + README "free for academic use"; binary only | `archive/culorads/` | Needs Ian's decision before any non-academic use. |
| LoRADS | `cdf0950` | MIT, © 2024 COPT-Public (README of `scratch/lorads/src/LICENSE`) | built as reference in `scratch/lorads`, algorithm reimplemented in `archive/solver-rs/` | solver-rs is a reimplementation, not a copy, per `docs/archive/solver-design.md`; no notice needed unless code was translated. |
| CSDP 6.1.1, SCS 3.3.1, Clarabel 0.11.1, CVXPY | nixpkgs rev above | Not recorded. My recollection: CSDP is EPL-1.0 (older releases CPL), SCS MIT, Clarabel Apache-2.0, CVXPY Apache-2.0. Verify. | `builder/` reference solves, `check.sh` | None, runtime use only. |
| Julia 1.12, JuMP 1.32.1, SCS.jl 2.7.1, COSMO 0.8.11 | nixpkgs rev `julia-bin` | Not recorded | one-off Julia cross-check | Environment not in repo. |
| Project's own license | "not chosen yet" (README) | none | whole repo | The README promises borrowed code keeps its notice. Open decision for G7. |

---

## E. Dependencies of key claims on sources

| Claim (HANDOFF / README) | Rests on | Opened? |
|---|---|---|
| Stanford G1 bound 0.981 reproduced on CPU (G1 PARTIAL) | A6 + A7, SCS run of Julia code | Yes: code run |
| Coded constraint has a factor-2 error; corrected bound 0.978645 | A7 code, independent forward model (`audit/g1_forward.py`), derivation from A6 Sec. 4 | Yes |
| Phase equality "published" (0.9770677 "not new") | A9 (named), A6 Sec. 4.1, A10 SM, A8, A11 thesis | A9 and A10 TeX opened; A8 attribution weaker (see A8 row) |
| LDOS anchor at 0.5λ: 1.6538 vs Princeton 1.67 +-0.03 | A1 Fig. 2a raster read | Raster measurement, not tabulated numbers |
| 1λ Im χ 1e-4: 4.5733051 right, Princeton's figure point wrong | A1 + A5 | Yes (code run + fig measurement), cause unresolved |
| Past Princeton's size: GCD-certified 7λ, 10λ; tight 4λ | A1 (57,600 pixel frontier) + A5 | Yes |
| "Past the largest published tight bound" (`site/showcase.html`: 14,401 beats Gertler's 8,400) | A10 abstract/report figures | The 8,400/10,000 s number was read from the PMC text by the report agent; no repo doc re-checks it |
| Low-rank solvers stall past about 1λ | B5, B6 runs + B4 theory | Runs yes; theory recalled |
| "Nobody publishes a certified dual value" | negative search (confidence 0.8) | n/a |

---

## Audit flags: sources

1. **Gertler arXiv/journal mismatch.** The repo cites "Gertler, Kuang, Christie, Li, Miller, Sci. Adv. 11, eadl3237 (2025), arXiv 2303.17691". The arXiv preprint has four authors (no Li), only a v1 (30 Mar 2023) and a different title. Content attributed to it (8,400 operator, 10,000 s, the "redundant constraints" claim, the SM mention of the dropped phase constraint) must be matched to the version that carries it. The early research note says the name "did not match anything".
2. **Optics Express vs arXiv for the Princeton paper.** All numbers read from the arXiv TeX and rasters; the journal version was read only on page 6 (Fig. 2a render). The PDF is not in the repo. Check whether the journal text changed GCD settings, Fig. 5 or the 57,600 claim. The Optics Express citation came from the tutorial's reference list.
3. **Fig. 2a 1λ point** (4.37 vs certified 4.5733 vs dolphindes 4.5955). Cause unresolved; the project says the figure point is not a valid ceiling. The paper's code for Fig. 2a was never released, and the cited fact that dolphindes' first GCD commit post-dates the paper depends on GitHub history the auditor can re-check. The 0.5λ "agreement" (1.6538 vs 1.67) is inside raster reading error and depends on the 8-cell source convention.
4. **Stale numbers in docs.** `docs/g4-ldos-anchor.md` and `docs/g5b-princeton-reference.md` still give 4.4 +-0.1 at 1λ; `docs/g5b-princeton-reference.md` still says code unreleased. `docs/l1-ldos-route.md` still carries the "1.7σ" remark the audit retracted.
5. **Stanford factor of 2 and weighting.** The factor of 2 is a claim about `construct_matrices` at d211344, derived by the project (an independent forward model plus a hand derivation in `docs/correctness-audit.md`). Nobody at Stanford has confirmed it (outreach is forbidden by HANDOFF rules; draft in `docs/friend-note-draft.md`). The weighting `sqrt(1 + contrast)` differs from the paper's Sec. 4.2 text; the unweighted bound was never solved. Check both against ACS Photonics 10(8):2521 (2023), which the project could not open, and check whether v2 (Jun 2023) changed Sec. 4.2 or the SDP.
6. **Misattributed "known" result.** The correctness audit says the Miller-Monticone tutorial and Gertler's SM note that Angeris et al. dropped the phase equality. The text I checked cites the 2021 Angeris paper, not 2204.05243. Only Dalklint et al. name the 2023 paper.
7. **Sources never opened.** HKM, Mehrotra and SDPT3 (the solver of record's algorithm and the 2026-11-04 step-rule change) are not cited and the SDPT3 source was not read; Fukuda-Nakata and Burer-Monteiro/Boumal are `[recalled]`; Ozaki-Ogita-Oishi-Rump 2012 (verify2's residual) and Higham's book (the γ_k bound) are not cited; Jansson-Chaykin-Keil is `[opened]` but absent from certifier docs; Piggott 2015 and Molesky 2018 are not in the repo at all. Tang-Toh 2605.17089 is "unverified by me". Several `[paper]` rows are subagent summaries.
8. **Inconsistent read tags.** Ding-Udell 2002.10673 is `[recalled, 0.6]` in one doc and "Opened" in another. Survey "opened" includes partial reads and agent reads; treat as weaker than a direct read. Early research-note numbers "came through a summarizer" and need PDF checks (A12).
9. **Superlatives on `site/showcase.html`.** "Largest published tight mode-converter bound (about 1,849 design pixels)" (A9), "largest published tight per-pixel bound (8,400 unknowns)" (A10), and `docs/modeconv-frontier.md` "largest published tight 2D bound = 57,600" (A1, which is GCD, not tight). These are negative-search claims. The 1,849 figure was not found in the DTU TeX. DSDP is called "the method behind the breakthrough" though the solver is HKM primal-dual with only the rank-1 Schur trick borrowed.
10. **Comparability.** README and g7 label the Im χ = 1e-2 ladder as arXiv 2504.10469's problem, but the paper uses 1e-4; only 0.5λ and 1λ at 1e-4 can be compared with the paper (and with dolphindes). Bounds are for the discrete λ/40 (or λ/60) model; the project's own refinement tests move designs 3-6% (LDOS) and G1 designs 0.9659 → 0.9042 at h/2.
11. **Version pins.** WaveOperators.jl is pinned by a 7-character hash; the Julia environment lives in a scratch depot; dolphindes is pinned at 0.2.2 while CITATION.cff says 0.2.1; upstream PR #51/#55 fixes are not in the pin; scikit-sparse <0.5 and 0.5.0 are both used; cuDSS/nvmath versions are not pinned; the cuHALLaR binary is pinned by an LFS SHA but its source is closed.
12. **License obligations.** Keep `gcd/DOLPHINDES_LICENSE` and `builder/MODECONV_LICENSE` with any release. Resolve the project license. cuHALLaR's MIT file versus "academic use" README sentence is unresolved. CHOLMOD is described as LGPL but parts of SuiteSparse (Supernodal) are GPL, so verify before shipping containers. cuDSS and the CUDA libraries cannot be redistributed. CSDP's license is not recorded. cuLoRADS bundles NVIDIA components and has no source.
13. **Report claims not independently checked here.** Repo star counts and push dates (`gh api` on 2026-11-01), "Miller group used SparseCoLO, largest case 8400×8400 in about 10,000 s", the 40% stall probability and 20% scoop probability, and the PMC "rank is not bounded by a small constant" quote. The arXiv abstract pages for 2204.05243, 2303.17691, 2410.20375, 2504.10469 and 2605.24738 confirm titles, authors and versions only.

---

# Part 6: History, process, reproducibility, provenance, open issues

Repo: `.`. Snapshot read 2026-11-04 (HEAD `1921f31`, branch `master`).
All paths below are relative to that directory unless they start with `/`. Everything here was read-only.

Conventions used in this part:
- Commit times from `git log` are US Eastern (-0500). HANDOFF.md log dates are UTC. Do not align them by eye (a commit at 11-01 22:11 local is 11-02 03:11Z).
- "Recorded" means a repo doc says so. "Observed" means I checked it in this read-through.
- Quoted confidences ("0.97") are the project's own, taken from docs. They are the agents' self-assessments, not measurements.

## 0. Repository facts an auditor needs first

- The git root is `~/research-notes`, not `bounds/`. The repo has **no remote** (`git remote -v` is empty). The only copy of the history is this machine.
- `git log` shows 287 commits in the root repo. 255 touch `bounds/`. The first 32 root commits are unrelated market and inference-economics notes (Oct 25 to Nov 1). The photonics work starts at `f0f234b` (2026-11-01 18:57, "Add independent fp64 SDP bound certifier (Rust)").
- Commits to `bounds/` by day (local): 11-01: 39, 11-02: 120, 11-03: 79, 11-04: 17.
- Every commit is authored `Ian McLaughlin`. There are zero Co-Authored-By trailers. Git history therefore carries **no marker of which code an agent wrote**. By the task description, essentially all code and docs are agent-written under Ian's direction.
- The working tree is **not clean** (observed, 198 `git status --short` entries under `bounds/`):
  - `M ipm/ldos_ipm_gpu.py`: an uncommitted `--refine N` option (iterative refinement of `dy` against the exact operator inside the corrector). It defaults to 0 and is not on any certified route. It has not been through `./check.sh`-before-commit, which HANDOFF requires.
  - `M ledger.jsonl`: 14 uncommitted ledger lines (all pods from 2026-11-03 20:05Z through 2026-11-04 17:23Z, including the $14.81 `week` p5.4xlarge pod). The committed ledger totals $198.78 of pod and run lines. The working-tree ledger is the one HANDOFF quotes.
  - `M pod/prices.json`: +25 lines, uncommitted.
  - About 190 untracked files and directories under `runs/` and `research/` (for example `runs/20261102T035037Z-L4-g5b-ldos-L0p5-imchi4-field-culorads/`, `research/schur-lab/data/*`). Some HANDOFF-cited run directories may be among them. Check that any run directory a claim cites is tracked or present on disk.
- Sizes (observed): `runs/` 1.4 GB (8,487 tracked files), `instances/` 12 GB (mostly gitignored binaries), `bundles/dist/` 5.7 GB (gitignored tarballs and blobs).
- Gitignored and therefore **not in a clone**: `instances/dense/*.c128`, `instances/field/*.bin`, `instances/g1-*.dat-s`, `g4-*.dat-s`, `g5b-*.dat-s`, `.cache/`, `bundles/dist/`, `bundles/*/blobs/`. A fresh clone cannot run `./check.sh` or the large bundles until those are rebuilt or fetched.

## 1. Timeline, 2026-11-01 to 2026-11-04

### Day 0 and 1: foundations and the first self-corrections (11-01, 11-02 early)

| Commit / log date | Event |
|---|---|
| `f0f234b` 11-01 | Rust certifier (faer witnesses, exact rationals). 17 tests including 166 planted bad duals. Pre-dates every solver, deliberately. |
| `4537a99` | `pod/bounds_pod.sh`, G2a smoke test on an L4. Spend begins ($0.28). |
| `58b88e0`, `9d8057c`, `4cb8aa8` | **G0 PASS** (builder side). Four known-answer instances, SCS/Clarabel/CSDP within 2.1e-8 relative, byte-identical rebuilds, 12 CPU duals certified. |
| `58b88e0` log 11-01 | **G1 PARTIAL.** Original Julia `PhysicalBounds.jl` reproduces 0.981 only at SCS eps 1e-4. CSDP on the same coded SDP certifies 0.979039. The coded constraint carries `-2 b_i` where the physics has `-b_i` (the "factor of 2"). Corrected instance `g1-modeconv-60x96` certifies 0.978645 via CSDP in 19 min. |
| `71db4f4` | **G2 PASS** (11-02 UTC). cuLoRADS on an L4 certifies 0.978666 only with `--phase2Tol 1e-10` and a 1/1000 dual rescale. Defaults "solve" and certify 83.85. |
| `108eef4`..`e9a344e` | solver-rs (own Rust low-rank solver) spike. `ce5c126`: polish of an SCS dual certifies 0.978686. `f6ff402`: weighted identity direction falsified (the aux optimum has R 2277.9 whatever epsilon). |
| `aca2926`, `3b6250c` | G4 LDOS built (Shor SDP, n = 801). **`3b6250c` corrects every G4 eta** (see §1.1, error 1). |
| `edfad2f` | **G3 ANSWERED.** GPU type matters at n = 3201 (L40S 2.5x an L4) and barely at n = 801. |
| `d8122ab` log 11-02 | **New build gate:** no instance is published until `certify --y <zeros>` proves lambda_min(F_nu) > 0. Triggered by three of four G5b field-form files failing that check. |
| `7a05eac`, `71710ec` | Strictly feasible (R-free) certificates: duals pushed into the interior along near-null directions so no `R * delta` correction is paid. Zero-correction certificates for G4 and G1. |

### Day 1 to 2: the structured interior point replaces the low-rank solvers (11-02)

- G5a (mode converter past 400 px) and G6a step 1 (solver-rs on LDOS at L >= 1) stall: `dc130be`, `3085b13`, `658b9d4`, `da99970` and the 1560 px runs end with primal feasible but not optimal, dual stuck near 1e-5 infeasibility, 1,362 to 1,812 near-null directions. L1 imchi2 never converges for the same reason (log lines 245, 247, 254, 260).
- **Pivot 1: cuLoRADS / solver-rs (low rank) to a structured primal-dual IPM.** `e455ef6` (11-02 13:38) adds `ipm/` (HKM + Mehrotra, Schur complement from four GEMMs). It certifies 1λ 3.8100940 and 2λ 12.693391 where solver-rs stalls. `90a7b62` (docs/inner-solve-prior-art.md) explains the stall: the optimum is nearly degenerate (first eigenvalue of S(y*) above the rank-X* zeros is 2.8e-6 at 400 px, 1.1e-7 at 1λ, 1e-10 to 1e-9 at 2λ, 4.9e-11 at 1560 px).
- `a6ea37e` (11-03) archives solver-rs, the cuLoRADS wrappers and the dense-X field IPM. Low-rank IPMs are later "refuted" by the memory-wall study (`8216c7a`, docs/ml-systems-tricks.md section 3; X needs >= 1,583 of 1,601 eigenpairs at gap 1.8e-3 at 1λ, `c130976`).
- `4251938`, `3788264`, `4c642cf` correctness audit and certifier audit fixes (§1.1 error list).
- `4cf25eb`, `79eced3` certifier `sparse-ldos` mode (field-form certificates, no dense G). `673523c` re-pins the source hash.
- `d77a4fb` GPU port: H100 duals match CPU (3.8100939959 vs 3.8100939958). 3λ Im chi 1e-2 certified 20.694913; 2λ low loss 219.87253.
- `f06a4fa` dense-ldos "bisected shift + compensated residual": proof slack from ~1e-9 to ~1e-12. `0930bd1` re-solve at small epsilon: 2λ low loss **205.11629**, 3λ **687.16316**, both R-free, replacing 219.87 and 699.75.
- `5c12c64`: 4λ certified **27.601784** on one H200 (`--lowmem`, 83 s per iteration, $15.33). Later reproduced by the completion IPM (`2c0079d`, 27.601783903 on one H100).
- `b5d6b7d`: GCD (Princeton's few-constraint method, dolphindes at 759ef85) duals mapped to `sparse-ldos` y. Certified to 7λ at Im chi 1e-2 (50.855664). This is the cheap route.
- `6417266`, `dbdd8a2`, `083cbde`, `b762c30`: Princeton 1λ audit (§1.1 error 5).
- `1d70083`: GCD calibration, 79 runs at 1λ to 4λ, 65 certified, none below a tight ceiling.

### Day 2 to 3: direction change, memory wall, completion IPM (11-03)

- **Pivot 2: cost-optimized direction.** `71450de` (11-03 00:19), HANDOFF "Direction (Ian, 2026-11-03)": GCD (about 200 constraints) with the project's checker is the default for large 2D; the tight IPM is the ruler, the low-loss route and the first 3D device; no 10λ tight or multi-node dense runs on the project budget; cheap hardware benchmark before any hardware bet.
- **Pivot 3: dense X to completion IPM.** `8216c7a` (docs/ml-systems-tricks.md rewritten): two exact reformulations remove most of the dense IPM's 1.0 to 1.1 TB at 7λ. (1) Mirror symmetry (odd cell counts with the source on the axis). The old even-cell instances are not mirror symmetric: source half a cell off axis, E_i and g 10% asymmetric. (2) Matrix completion: X is needed only on a chordal extension (164 entries per row at 7λ, 0.2 GB vs 98 GB dense). `ef6c3c1`, `7c7e166`, `8f69750`: `completion/cipm.py`. 4λ certified 27.601783903 in 68 iterations (`2c0079d`).
- `b82eb17`, `cb85f18`, `6815629`, `fb658dc`: GPU IPM speed rounds 1 to 4 (3λ 9.05 to 3.60 s/iter fp64; 2.35 s in the TF32 phase; 4λ on one H200 83 to 18.5 s with `--lowmem`). Each round's gates were full solves certified with no correction.
- `01b1b43`: fast GCD (`gcd/fast.py`, `fast_gpu.py`): 3λ 20.689422, 4λ 27.703616, 7λ 46.332069, one H100 in minutes. 10λ solved, not certified.
- `500b11c`, `e9712de`, `8b5a522`: certifier `sparse-ldos` double-double LDL^H witness plus an independent review. `909b046`: 10λ certified **59.632339585071165**, 7λ at ε 1e-5 **43.68692110280283**.
- `410829d`, `589f732`, `fe5f7a9`, `7396caf`, `a38710d`, `3c3ad05`: proof bundles for 21 claimed numbers and the verify2 `sparse-ldos` mode. verify2 agrees with certifier/ on all ten sparse cases from 0.5λ to 10λ and refuses 10 planted infeasible duals.
- `09c1e54`, `a5774ff`, `e575aad`, `a10f07d`, `83dec8c`, `f1f149d`, `9860960`, `309adc1`: mode converter past 400 px (phase equalities, transmission floor, stored-energy cap). Certified ceilings to 3,660 px, each conditional on a design class (§1.1). `a22e363`, `b10b393`: SDPT3 centering exponent and step fraction replaces a fixed rule; fixes the λ/60 crawl.
- `6861874`, `9a859db`: broadband relaxation cannot replace the stored-energy cap (falsifier run).
- `55a2b0f`: `--source-row offset|axis` builder parameter. `b995993`: **spend cap raised from $200 to $300**, prefer AWS p5.4xlarge for GPU work. `6e3c6b4`: overnight ledger ceiling $240.
- `2365dd3`, `da4236c`, `35eaddf`, `d3e271e`, `bfa3eb1` (schur-step-lab): matrix-free and HODLR-compressed Newton steps. Verdict: dead (matrix-free 2 to 4 orders of magnitude slower; compression saves memory only).
- `ee291bb`: constraint selection survey. A dual log-barrier IPM on GCD's own subspace lands only 0.1 to 0.3% below GCD, so the subspace sets GCD's gap.

### Day 3 to 4: week results, certifier sharpening, parking the mode converter (11-04)

- `e62a281`: `chordal.positions()` quadratic setup fixed (5 min at 7λ). `98bd44a`: `bounds_pod.sh` priced p5.4xlarge at $0.00/h (picked up the Capacity Block entry), fixed. `2a2d8aa`: week results. Tight 7λ fits one H100 at 65 s per iteration (projection had been 180 s), `--block 2048`, peak 78.8 GB of 80.
- `cb4a307`: field builder pins BLAS to one thread (§3).
- `cba9ca9`, `e5296ef`, `b1eceb0`: out-of-core Schur matrix (`--schur-ooc`). CPU: 23 checks pass; 0.5λ, 1λ certify. GPU: found and fixed a CuPy stream bug (every cuBLAS/cuSOLVER call ran on the legacy default stream). Step B (H100 numbers) not run.
- `1aedecf`, `8374289`, `157216f`, `b6f3279`: certifier early-stop and double-double shift selection. 10λ ε 1e-7 dual certifies **56.40340288924479** through a 1.01% correction (§5).
- `2368019`: pod script ignores an inherited `AWS_PROFILE` (§4).
- `d29b02e` (11-04 09:37): **mode converter parked.** Ian and the modeconv session agree the emitter (LDOS) problem is the one to push.
- `ca2bf71`, `1921f31` (HEAD): mirror-family field instances `field-sym-L121, L201, L241, L281, L321, L401` (3λ to 10λ) plus a `sparse-ldos` spec for every field instance.

### 1.0 Gate status as HANDOFF records it (table at HANDOFF.md lines 160 to 172)

| Gate | Recorded status | Auditor note |
|---|---|---|
| G0 | PASS (builder side) 2026-11-01. | Planted-dual rejection belongs to the certifier (166 planted duals in its tests; verify2 refuses planted duals too). |
| G1 | PARTIAL. 0.981 reproduces only as a loose SCS solve. Converged coded SDP certifies 0.979039. Corrected `g1-modeconv-60x96` certifies 0.978645 (R-free 0.9786440519 by recovery + null polish). | The "factor 2 is a bug" claim rests on the agents' derivation and an independent forward model. The expert question is drafted (docs/friend-note-draft.md) and was not sent (HANDOFF rule: no emails). |
| G2a | passed 2026-11-01. | |
| G2 | PASS 2026-11-02, cuLoRADS on L4 certifies 0.978666. | The route is now archived; the result stands as history. |
| G3 | ANSWERED 2026-11-02. | One run per GPU; run-to-run spread on one GPU was up to 25% at n = 801 (docs/g3-gpu-type.md). |
| G4 | CPU references and GPU PASS 2026-11-02. Sweep certified 1.5952, 1.6468, 1.6531, 1.6538 (CPU); later improved to R-free values. | Status text predates the correction of §1.1 error 1 in the same line (the row carries the corrected numbers). |
| G5a | "DONE WITH CONDITIONS, PARKED 2026-11-04." 1,560 px 0.9963 (τ 0.1) and 3,660 px 0.99956 (τ 0.1, M 1000) certified. | Ceilings hold for a design class (floor and stored-energy cap). Purity alone has only the trivial ceiling 1 (docs/modeconv-frontier.md). |
| G5 | pending. | Never started as a size sweep to 100 λ². |
| G6a | Row says step 2 (dense certifier) built, "no pod run, $0". | **Stale.** The log shows LDOS certified at 4λ (tight, two solvers), 7λ and 10λ (GCD), and a tight 7λ timing run. G6a's "past Princeton at 6.5λ/7λ" was met by GCD duals, not by the tight IPM. Tight 7λ and tight 10λ are not done. |
| G6 | pending. | Ceviche table, 100 λ² case and 3D probe never started. |
| G7 | "goal set 2026-11-02." | Open release not done. All three "Done when" criteria in docs/g7-open-release.md are unmet (§5). |
| G5b | Not in the table. | Field-form files were abandoned for solving (3 of 4 failed the identity-direction check), rebuilt in dense G4 form, then superseded by the L1/L2/L3 dense route. Princeton reference in docs/g5b-princeton-reference.md. |

### 1.1 Errors the project caught in itself (with commits)

Each item: what was claimed, what caught it, where the correction lives. This list is the strongest evidence that the process finds its own errors. It is also a map of where wrong statements may still be hiding.

1. **Overstated LDOS scale (all G4 eta values).** `builder/ldos.py` dropped the source amplitude `scale` from rho_sca but kept it in the vacuum term. Every first-reported G4 eta was too high. Found by a direct FDFD check while building the G5b field form. The `.dat-s` hashes and CSDP duals were correct; only `sense.scale` was missing (0.915456 for d = 8, 0.967117 for d = 9). Corrected certified values 1.5952, 1.6468, 1.6531, 1.6538. Commits `3b6250c`, `07c7678`, HANDOFF line 201. Later independent check: LDOS files match a direct FDFD solve to 3e-15 at all four loss levels, scale included (docs/correctness-audit.md (c)).
2. **Factor of 2 in the published mode-converter code.** `PhysicalBounds.jl` `construct_matrices` writes `-b_i` at both (i, end) and (end, i). The project says physics has coefficient 1. Checks: the Julia design (purity 0.9659) satisfies all 800 constraints at coefficient 1 (largest 4e-18) and violates 196 of 800 at coefficient 2 (largest 3.5e-3); an independent forward model reproduces every corrected row as -θ(1-θ) z_r² to 3e-14. **Confidence history:** first stated as fact in HANDOFF on 11-01 ("coded constraint carries -2 b_i (should be -b_i)"); presented to experts as a question ("bug or convention we're missing?", docs/friend-note-draft.md, never sent); rated **0.97** in docs/correctness-audit.md verdict (a) on 11-02. No outside confirmation exists. A `showcase` page carries a "factor-of-2 deep dive" (`7a7d815`). The uncorrected instance is retained as `g1-modeconv-60x96-pbjl` (certifies 0.979039).
3. **Refuted guess: "slightly indefinite Z" explains the Princeton 1λ point.** The audit and docs/friend-note-draft.md (question 3) guessed that Fig. 2a's 1λ value (about 4.37) came from an accepted multiplier whose dual matrix was slightly indefinite. docs/correctness-audit.md "Follow-up 2" ran dolphindes 759ef85 with the notebook settings and an independent fp64 Cholesky on every dual evaluation: 4,646 evaluations at 1λ (960 eigen-checked), Cholesky never failed, smallest λ_min/λ_max 1.1e-8, lowest reported η 25.22 (5x the pixel optimum 4.5733); at 0.5λ 1,031 evaluations, no indefinite Z. Verdict: the public code cannot produce 4.37; code that made the figure is unpublished (confidence 0.9). **`docs/friend-note-draft.md` still contains the refuted guess** ("Our best guess is an accepted multiplier where the dual matrix was slightly indefinite"). Also corrected: an earlier "1.7σ" framing and the "~1.7 L1 estimate" (a binary design reaches 3.4864 at L1 imchi2 (docs/l1-ldos-route.md)).
4. **Refuted: "10λ binary64 inertia counts cannot resolve the dual's slack."** docs/week-results.md (written 11-04 early) gives this as the mechanism (confidence 0.7) for why 10λ ε 1e-7 and ε 1e-5 duals do not certify. docs/certifier-sharpening.md "Shift selection at 10λ" refutes it the same day: binary64 and double-double counts agree; F(y) has one negative eigenvalue on null(L); raising y_nu by about 1% removes it. The duals were infeasible, not under-resolved. The search was just too slow to finish. week-results.md still contains the old mechanism with an inline "Refuted" note. HANDOFF line 300 still says "59.632 stays the 10λ claim".
5. **Compression projection bug found by a verifier.** In docs/schur-step-lab.md, `project.py` summed `sn * r` per level and omitted the 2^level node count, under-counting every level below the top. As shipped it projected 24 to 41 GB at 10λ against 205 GB dense and reproduced the measured anchors as 0.60 and 0.38 (measured 0.89 and 0.59). With the factor restored the anchors match (0.92, 0.56 to 0.64) and the 10λ compressed storage is 49 to 96 GB (2.1 to 4.2x savings, not 5 to 9x). The verifier also found the rank exponent 0.83 to 0.95 (assumed 0.5 to 0.75) and that the factored Woodbury form is 3.33x dense. The third lab track (matrix-free HODLR preconditioner) had no verifier; its numbers are the author's.
6. **Other refutations recorded in the log** (each with a stated falsifier and a result): weighted identity direction (no R gain); PrecGD (no inner-iteration gain); solver-rs "plateau" (was a 1e-6 tolerance); GPU in-solve overhead hypotheses (clock ramp, per-kernel sync both disproved; per-call allocation was the cause); rank-cap hypothesis for the L1 stall (rank 14 converges like rank 41 at 0.5λ); dual scaling (DSDP style) at 0.5λ; 4-7 day dense certificate estimate (bench measured 11.4 weeks, `036b9f6`); 7λ completion IPM "about 6 s per iteration" (measured 65 s, projected 180 s, both superseded); the 5λ and 6.5λ GCD inputs "deleted" (they are not, bundles/README.md) while docs/certifier-sharpening.md line 221 still says they are; "1560 px primal converged at 0.99797" corrected to "feasible, not optimal" (HANDOFF line 251 inline).
7. **Bugs caught by gates that iterate-match missed** (docs/l1-ldos-route.md): a name collision (`low`) silently forced complex64 GEMMs and was caught only by full 2λ solves on the warm worker; a conjugation bug in Qᴴ Δ caught by the startup check; `S += ad·dS` let dinf drift to 1e-10 at 2λ once θ hit 0.
8. **Certifier soundness issues from the audit** (`3788264`, five issues, each with its repro as a failing test first, certifier/tests/audit_fixes.rs): a nonzero decimal below 2^-1022 certified -1e-24 where p* = 0; short `c` line swallowed an entry line and certified 0; R was assumed rather than proven (now proven by `--trace-dual`). Independent double-double review found an incomplete underflow bound (≤ ~2e-31 in ‖R‖ at 10λ, cannot flip a certificate; fix options listed, not applied) and two Info findings (unvalidated `inv_perm`, no run-time FTZ/DAZ check).
9. **Pod and ledger errors** (§4): a $0.00/h price for p5.4xlarge; a rejected Runpod launch that billed $0.69 before being found; TTL-billed ledger lines that overstate cost; four pod lines lost in a desktop crash and billed by hand (`0dc59bc`).

## 2. How the work was done

### 2.1 Roles and sessions

- Work was done by multiple concurrent agent sessions, each owning a directory. Named owners in docs/log: "speed session" (`ipm/`), "fast-GCD session" (`gcd/`), "memory-wall work" (`research/memory/`, `completion/`), "solver-rs session", "G5a agent", "modeconv session", "R agent" (`rmath/`), "bench" (`bench/`), "audit" slot (correctness audit, verify2), "builder". docs/overnight-2026-11-03.md lists ownership by directory. Ian directed priorities and approved spend; one HANDOFF line records that messages to a session "failed to deliver" (log 11-02, certification-cost).
- Sessions ran in parallel on shared files. Expect inconsistencies between sibling docs written by different sessions (several are listed in §1.1 and §6).
- Independent reviews recorded (a "second agent" that did not write the change):
  - correctness audit with verify2 as a second certifier (`4251938`, `9279741`);
  - double-double witness review (`e9712de`, docs/certifier-sharpening.md "Independent review (2026-11-03)");
  - shift-selection review (`157216f`, "Independent review of shift selection (2026-11-04)"). Both reviews report "sound with caveats" and re-ran the certificate bit for bit;
  - schur-step-lab verifier (2 of 3 tracks);
  - a "verify2 sparse mode" agrees with certifier/ on ten cases.
- The "independence" of certifier/ and verify2/ is procedural (separate sessions, a rule "certifier/ is written independently of builder/ and solver code; solver work must not edit it"), not organizational. Both were written by agents from the same model family, with the same author of record in git. Correlated mistakes are possible. verify2's README says it was "written from the certificate math alone, before anyone on the audit read certifier/ source" — a claim an auditor cannot check from git.

### 2.2 Standing rules (HANDOFF "Rules", "Live feedback", "Loop discipline", "Bench")

- Spend: $300 cap (was $200 until 11-03; `b995993`). Overnight 11-04: ledger pod total under $240, new threads about $10 each with stated reason and falsifier. Prefer Sandbox AWS; Runpod only when topped up. One live pod per session slot, up to 8 live pods.
- "Only certified numbers are reported. Uncertified runs say 'not certified'."
- Flag rule: an experiment goes behind a flag while compared; the winner becomes default; the loser and its flag are deleted in the same piece of work, with one line in the doc.
- Every solver or builder change runs `./check.sh` before commit; changes to an iteration also run `./check.sh --full`; intended changes to early iterations rewrite `check/golden/` via `--write-golden` with the reason in the commit message.
- Live feedback: any run over a minute writes `trace.jsonl` every 60 s; `pod/watch.sh` prints one status line per run per minute, flags STALLED after 3 min without growth and OVER past 2x `predicted_s`. Runs past 2x prediction are stopped and diagnosed, not waited on.
- Loop discipline (measured over five sessions on 11-03): never block a tool call on a wait; batch checks; pin BLAS/OpenMP threads so jobs x threads <= cores; desktop is shared (runs over ~30 s go to a pod); one warm pod per session with a job queue (`ipm/bench_worker.py`); shrink before scaling; predict then stop.
- Every change ships a micro-benchmark, a per-phase scaling fit (cost = a·n^k) and an extrapolated target cost (`bench/`, schema `bounds-bench/metrics/v1`).
- Forbidden: touching other GPU hosts in the account; sending emails, issues or comments to people (draft in docs/ for Ian); extending reference code.

### 2.3 `check.sh` (what it does and does not do)

- `./check.sh` (about 1 minute, desktop CPU) runs five lanes: tight (0.5λ solved and certified, 1λ iterate-match against `check/golden/tight-L1-imchi2.jsonl`), completion (same, `completion-L1-imchi2.jsonl`), gcd (`builder/check_agree.py`, then `gcd/fast.py` at 0.5λ and 1λ, each certified), reference (mirror iterate-match at 21 cells, stored 1λ tight dual re-certified in both dense and sparse modes), modeconv (2/3λ at λ/20 with phase equalities and a 0.1 floor, trace bound proven). Known values: 0.5λ 1.6465721696, 1λ 3.8100939958, mode converter 0.9967174244. IPM duals must certify with no correction within 1e-8.
- It needs gitignored binaries (`need` list), a tracked run's `y_last.npy` (`runs/20261102T163626Z-c8a.16xlarge-l1route-L1-imchi2-eps1e-10-ipm/y_last.npy`, tracked), and dolphindes 759ef85 (fetched from codeload with a pinned tarball sha256 `f81e77e8…`). It builds the certifier through `nix develop ./certifier`.
- Last recorded passes: 11 of 11 (HANDOFF step-rule line; ooc-schur 06:25Z; certifier-sharpening shift-selection gate, 68 s). I did not run it (read-only).
- It is a regression check on small cases. It does not exercise GPUs, 2λ and above, low loss, the mirror GPU path, the out-of-core path, or fast GCD past 1λ.

### 2.4 Proof bundles

- `bundles/<name>/verify.sh` hashes every input against `manifest.json`, re-runs certifier/ (and verify2 SDPA checks where listed) and compares status, certified physical bound, objective and correction flag with recorded values. 21 bundles, all recorded as passing when made (bundles/README.md table).
- Every one of the 23 recorded result JSONs carries certifier source sha256 `5ef66954…`. The certifier in the tree today is `f4f4a005…` (§3.5). `verify.sh` compares bound, status, objective and correction flag, not the source hash.
- verify2 `sparse-ldos` runs are **not** checks inside the bundles (results in `verify2/results/sparse_gate.jsonl`). Two sparse bundles have no verify2 run (ldos-L1-imchi4-princeton, ldos-L2p5-imchi2-sparse-ipm). 10λ ε 3e-4 (67.32) is proven by verify2 with a thin margin of 8 (shift 6.0e-8 vs error 7.4e-9).
- Large inputs live in tarballs (`bundles/dist/`, gitignored). The two 3λ dense bundles' tarballs (3.3 GB each) are listed as "not built". Observed: `bundles/dist` holds 19 tarballs and no `ldos-L3-*` tarball (21 bundles minus the two 3λ dense ones).

### 2.5 What an auditor should assume about agent-written material

- Repo comments, docs and HANDOFF log lines are agent summaries. Several are demonstrably stale (§6). A statement in a doc is a lead, not a fact, unless a certificate JSON, a bundle or a sha256 backs it.
- **The certifier is the trust anchor, but only for one question.** It proves `sum_i y_i F_i - F_0 ⪰ 0` for the exact decimal matrices of a given instance file (or, in `dense-ldos` and `sparse-ldos`, for a given spec and G/field input), which gives `p* ≤ c^T y'` for that SDP. It does **not** prove that the SDP encodes the intended physics, that the grid is converged, or that the spec matches the paper. Those rest on the builder and on independent checks recorded in docs/correctness-audit.md (FDFD match to 3e-15; resolution sensitivity 3 to 6% per refinement; the Stanford "weighted metric" caveat; Princeton agreement within modeling uncertainty).
- Known fidelity caveats the project itself recorded: (a) G1 bounds the sqrt(1+contrast)-weighted purity metric, not plain mode power (Julia design 0.9659 weighted vs 0.8600 unweighted); (b) a fixed design's score moves 3 to 6% between λ/60 and λ/120 (G1) and 3% across λ/40 to λ/320 (LDOS), while certificates are tight to 1e-7; (c) the 400 to 1600 px "resolution" comparison also changes the waveguide width by 3.3%; (d) the per-pixel phase equality is valid but published (Dalklint et al. 2410.20375), so it is not a novel tightening; (e) mode-converter ceilings beyond 400 px hold only for a design class (floor τ and, at 1λ, stored-energy cap M).
- "R-free" and "no correction" are the project's central certification claims. Check each certificate's `correction.applied` and `r_dependence.c_nu_y_nu` fields rather than the prose. The audit notes "no R term" holds only when `y_nu c_nu = 0` or nu is the normalization row, and that 0.97864463 carries `R y_nu = 5.75e-7`.
- Agents write numbers into three places that can disagree: HANDOFF, README tables, and site/showcase pages (`site/`, `dash/`). The showcase is a published artifact, not a source of truth; commit `b6f3279` moved its 10λ claim to 56.40 while HANDOFF and bundles still say 59.63.

## 3. Reproducibility

### 3.1 Environment

- Desktop work runs through nix with a pinned nixpkgs: `NIXPKGS_REV=fe13242281a67641c0102cdb1087f0ebe586c7df` in `builder/env.sh` and `env/sparse.sh`. Python 3 with numpy, scipy 1.18.1, scs 3.3.1, clarabel 0.11.1, cvxpy 1.9.3 (installed, unused), CSDP 6.1.1 (builder/README.md). `env/sparse.sh` adds SuiteSparse and `scikit-sparse==0.5.0` built once into `env/.pylib` (a `pip install` at first use; it is network-dependent). On pods without nix it uses `/workspace/venv/bin/python -I` created by pod setup scripts, so **pod and desktop Python stacks differ** (pip numpy/scipy on pods).
- `pod/py.sh`: desktop Python with numpy, scipy, h5py through nix.
- Certifier: Rust through `certifier/flake.nix` (`certifier/bin/certify` runs `nix develop` then `cargo build --release`); `Cargo.lock` is part of the source hash.
- verify2: `verify2/env.sh` (Python with numba kernels).
- GPU runs need CuPy (14.2.0 on the L4 pod); fast GCD on GPU needs nvmath-python with cuDSS. Fast GCD needs dolphindes at 759ef85 (`DOLPHINDES_SRC`). The julia cross-check environment "lived in a scratch depot and is not part of this repo" (builder/README.md).
- `ipm/ldos_ipm_gpu.py` traces start with an `env` stamp (GPU, clocks, power limit, driver, CUDA, CuPy, cuBLAS, solver sha256), so GPU-run provenance is in `runs/*/trace.jsonl` for runs after 11-03.

### 3.2 Rebuilding instances

Canonical commands (HANDOFF "Canonical commands", from this directory):

    pod/py.sh builder/ldos_g.py --L-cells 40 --imchi 1e-2 --out instances/dense --name ldos-L1 --kappa-for 1e-2
    pod/py.sh builder/ldos_dense_spec.py --src instances/dense/ldos-L1.spec.json --imchi 1e-2 --kappa K --out S.json
    env/sparse.sh builder/ldos_field.py --L-cells 40 --imchi 1e-2 --out instances/field --name field-L1-imchi2 --dense-spec S.json
    env/sparse.sh builder/ldos_field_spec.py --inst instances/field/field-L1-imchi2.json --out instances/field/field-L1-imchi2.sparse-spec.json
    python ipm/ldos_ipm_gpu.py --spec S.json --g instances/dense/ldos-L1.G.c128 --eps 1e-10 --out RUN
    completion/run.sh completion/cipm.py --inst instances/field/field-L1-imchi2.json --eps 1e-10 --x0 1000 --s0 1000 --out RUN
    DOLPHINDES_SRC=DIR gcd/py.sh gcd/fast.py 1 1e-2 RUN --ls fast --inner newton --max-c 600 --time-limit 60
    MARGIN=1e-4 gcd/cert_local.sh RUN 1e-2 final
    research/modeconv/floor_case.sh OUT g1f-30-d2-t0.1 30 2/3 0.1 1e-9
    certifier/bin/certify dense-ldos  --spec S.json --g instances/dense/ldos-L1.G.c128 --y RUN/y.npy
    certifier/bin/certify sparse-ldos --spec instances/field/field-L1-imchi2.sparse-spec.json --y RUN/y.npy

Mirror-family field instances: `env/sparse.sh builder/ldos_field.py --L L --source-row axis --imchi 1e-2 --out instances/field --name field-sym-L<40L+1>-imchi2`, then check the sha256 in the JSON (week-results.md). `--source-row offset` (even cells, source half a cell off axis) is the original ladder and dolphindes' convention; **values are not comparable across the two families** (e.g. 4λ offset 27.601784 vs axis 161-cell 27.747845524).

### 3.3 Byte identity and its limits

- **Builder BLAS thread pin.** `cb4a307` (11-04 00:30): `ldos_field.py` sets `OPENBLAS/OMP/MKL_NUM_THREADS=1` before numpy loads; `ldos_field_spec.py` imports it first. Motive: SuperLU calls BLAS on small supernodes, extra threads slowed 3λ builds 10x to 30x, **and output depended on thread count** (the 7λ build took 1,085 s with 32 threads at desktop load 73, 6.6 s pinned). `builder/env.sh` had pinned threads earlier for the G/SDPA builders.
- **Committed field instances predate the pin.** builder/README.md: the committed 1λ and 2λ field instances were built with 4 threads and differ from a one-thread rebuild by about 3e-16 relative. The `cb4a307` message claims one-thread rebuilds of 0.5, 1, 2λ are byte-identical to the old builder; HANDOFF line 297 says rebuilding `field-L0p5-imchi2` today gives `U_val`/`r_val` 9e-17 from the committed files in both `pod/py.sh` and `env/sparse.sh`, "so the field-instance 'byte for byte' rebuild holds only on the environment that built it". These three statements are not fully consistent; treat field-instance rebuilds as equal only to ~1e-16 unless the sha256 matches.
- **15th-digit spec differences across machines.** The sparse LU in the builder gives a `scale` that differs in the 15th digit on another CPU: 10λ spec `afd77959…` has `scale` 0.9154558311783518, the 2026-11-03 10λ spec `a95561e6…` has 0.9154558311783535 (docs/certifier-sharpening.md). The 4λ mirror spec regenerated with today's builder differs from the committed one only in the incident field (4e-15 relative), and the gate dual certifies 27.747845523957296 against both. A certificate is bound to the exact spec bytes it hashed; a rebuilt spec gives a slightly different (still valid) bound.
- **Dense G on pods vs the desktop.** 3λ G rebuilt on a pod gave `ae819eac` (same as the original). 2λ G rebuilt on a pod gave `a010951f` while the desktop file is `a39a4b88`. The 4λ G rebuilt on a 192-core pod matched `b20bd852` (10.5 min). The G1 mode-converter instance built on a pod with pip numpy/scipy is 250 bytes off the desktop file (sha `ea99fdce…`), so pods used the desktop file (HANDOFF line 258). The G1 `.dat-s` bytes depend on BLAS thread count (`OPENBLAS_NUM_THREADS=8` gave a different hash) and likely on CPU; "rebuild only on the desktop via builder/env.sh and check sha256 against the JSON".
- **Certifier output is independent of thread count** (recorded: dense-ldos byte-identical across runs and thread counts; `CERTIFY_THREADS` does not change results).

### 3.4 Re-running certificates

- Single bundle: `bundles/<name>/verify.sh` (needs bash, jq, sha256sum, nix). Re-checks input hashes, then each check. Small bundles take 2 to 30 s; 10λ bundles 69 to 73 s and about 10 GB; 3λ dense bundles about 4 min and 7 GB (desktop budget exceeded, tarballs not built).
- From a clone you can re-check only bundles whose inputs are all small (`inputs/` in git). Others need the tarball from `bundles/dist/` (not in git) unpacked with `tar --zstd -xf <name>.tar.zst -C bundles/`.
- Direct: `certifier/bin/certify {dense-ldos|sparse-ldos|--sdpa X --meta X.json} …` per §3.2. `verify2/env.sh python3 verify2/sparse_ldos.py --spec … --y …` and `verify2/recheck.py CERT.json …` for the second checker.
- Unbundlable claims (bundles/README.md):

| Claim | Missing input | Cause |
|---|---|---|
| 3λ fast GCD 20.68942204331695 (README results table) | spec sha256 `b67c8e2e…` | Built on the pod and deleted after conversion; rebuild differs in the 15th digit of `scale`. |
| 4λ fast GCD 27.703615913011568 (README table) | spec sha256 `f2e10da7…` | Same. |
| 4λ tight IPM on one H200, dense, 27.601783938664042 (README table) | G sha256 `b20bd852…` (10.5 GB) | 4λ Green's matrix not kept. 27.60 is bundled through the completion IPM (ldos-L4-imchi2-completion). |
| Alternates (the number prints the same to the shown digits via a bundled sibling): 3λ tight 20.694912953915214 (spec `2187d2e1…` gone); 2λ low loss 205.11629456644624 (G `a010951f…` gone); 0.5λ low loss 1.6530917779344094 (y `d500be58…` gone) | | |

  The 5λ and 6.5λ GCD inputs are **not** deleted (they hash to recorded values; both bundles re-certify to the last digit). docs/certifier-sharpening.md line 221 still says they are.
  Not bundled either, though reported: 4λ fast GCD ε 1e-7 27.614351 and the other week-results sweep values; the 10λ 56.40340288924479 and 56.55681726246573 certificates; tight 7λ timing (no certificate; the run was a timing run, not converged); all mirror gate values (4λ axis 27.747845524, 1.025λ, 2.025λ, 3.025λ 20.868937293, 161-cell completion) except the bundled 4λ completion.

### 3.5 Certifier source hash history (observed)

| Where | Hash | Meaning |
|---|---|---|
| HANDOFF "Certifier" section | `6478382b…` ("as of the 2026-11-02 certslack commit") | **Stale.** Matches `source_certificates` of the bundle for 27.60 (`certifier_source_sha256` 6478382b) but is not the certifier any bundle was re-recorded with. |
| Every bundle result JSON (23 files) and docs/week-results.md | `5ef66954…` | Certifier after `500b11c` (double-double witness). |
| Tree today (observed: I recomputed the sha256 over Cargo.toml, Cargo.lock and the 18 `src/*.rs` in the order of `SOURCES` in `certifier/src/certify.rs`, `certifier/` clean in `git status`) | `f4f4a005a1a3e007d96b376a639a521696eb23221126b9aa3b7338836d26de07` | After `1aedecf` (early stop + double-double shift selection). Matches docs/certifier-sharpening.md and docs/ooc-schur.md. |
| Other hashes in history | `8bd3d616` (first sparse-ldos mode), `6ec1cb6c` (audit fixes), `6478382b` (certslack), `5ef66954` (dd witness), `f4f4a005` (shift selection) | Each version re-certified earlier certificates and gave identical bounds (13 earlier certificates after each of the last two changes). |

### 3.6 Nondeterminism sources

- **GCD.** Runs are time-limited (`--time-limit`), take 1 to 2 threads per job, and use CHOLMOD / cuDSS factorizations, so iterate counts and final values depend on hardware speed. `gcd/fast.py` seeds `np.random` (`SEED`, default 0) and draws two numbers to mimic dolphindes' first symbolic analysis. docs/gcd-calibration.md records that three BLAS/OpenMP pools oversubscribed pods 4x to 8x until threads were pinned, and that cuDSS HPD Cholesky hangs on some indefinite matrices at 7λ and scikit-sparse 0.4 does not refuse indefinite matrices (docs/gcd-fast.md). A GCD number is therefore **not reproducible by re-running the command**; reproducibility rests on the stored `y.npy` and spec (hence the bundles). The week-results ε 1e-5 4λ run reproduced the 11-03 Runpod trajectory iteration for iteration but ran about 15% slower.
- **GPU solves.** Repeats are not bit-identical: the in-core GPU Schur build differs between repeats by up to 1.2e-17 of max |M| at 0.5λ; repeat-to-repeat step lengths differ at 1e-9 (iterations 9 to 14) and 1e-6 (iterations 31 to 36); y sha256 differ (docs/ooc-schur.md 06:25Z). The ooc-schur Step A no-go ("bit-stable across two repeats") fired literally and was waived as not a usable GPU gate. Certified values still agree to 1e-13 across repeats and with CPU.
- **cuLoRADS** (archived): run-to-run delta moves certified bounds by up to 5e-5; one of three L4 repeats printed "Problem Solved" at objective 0.3967 (true 0.9786) and certified 0.99157. "Problem Solved" is printed on hitting the time limit. Certify every run.
- **Mirror/odd-cell family** is a different problem from the offset family; do not compare values across them.
- **Time-dependent inputs.** `pod/prices.json` and the AWS Pricing API change with time; the cap check depends on them.

## 4. Infrastructure facts relevant to provenance

### 4.1 Ledger and spend

- `ledger.jsonl` (working tree) has 225 lines: 104 `type":"pod"` lines totalling **$209.87** and 121 run lines (cuLoRADS / certify results, `usd` fields totalling $2.87, informational). The cap guard sums **only pod lines** (`ledger_total` in `pod/bounds_pod.sh`: `select(.type=="pod")|.usd`). HANDOFF quotes $207.22 at the `week` pod and $192.41 / $187.92 / $180.77 at earlier lines; later pods (`ooc-gpu`, `ooc-gpu2`, `gcdk`: $0.04, $0.31, $2.30) take it to $209.87 of $300.
- By provider (pod lines): AWS 72 pods $131.74, Runpod 32 pods $78.12. By AWS region: us-east-1 60 pods $99.20, us-east-2 11 pods $17.74, eu-west-2 1 pod $14.81. The committed (`git HEAD`) ledger is missing the last 14 lines ($13.95 pod USD). Anyone reading only the committed ledger sees $198.78.
- Ledger costs are **list-price estimates** (`price_source`: AWS Pricing API OnDemand Linux Shared; Runpod secure-cloud costPerHr at launch; EBS gp3 and IPv4 at list price), not invoices. Known inaccuracies: (a) lines written by a slow `down` bill the already-gone instance to its TTL and overstate (G5a scale pod $9.99 corrected to the StateTransitionReason time; L4 GPU-port pod $1.21 vs ~$0.20 real, never corrected); (b) a Runpod RTX 4090 pod (`cext-4090`) created by a launch Ian rejected billed 0.76 h ($0.69) before being found; `cext-h2` (H100) billed $0.60 and never got an ssh port; (c) four pod lines lost in a desktop crash were billed by hand (`0dc59bc`); (d) the AWS Pricing API returned a $0 Capacity Block entry for p5.4xlarge and the script took the first entry (`98bd44a` fixes the lookup; the `week` pod launched before the fix, and its ledger line prices it at $8.944/h eu-west-2); (e) cuLoRADS/solver-rs/desktop runs that are not pods are not in the cap. Runs from `archive/solver-rs/runs` are "not in ledger.jsonl" by design.
- Desktop CPU work is $0 by convention but real (shared desktop at load 15 to 73).

### 4.2 Pods

- AWS: **sandbox** AWS account, profile `sandbox`, fresh short-lived instances tagged `Project=photonics-bounds`, self-terminating (scheduled systemd poweroff; `sudo shutdown -P +N` moves it), no IAM roles. Main types: c8a.4xlarge/8xlarge/16xlarge (CPU), g6/g6e/g5 (L4/L40S/A10G), p5.4xlarge (1 H100, eu-west-2 on 11-04 because us-east-1, us-east-2, us-west-2, eu-north-1 had no capacity), p5.4xlarge priced at $6.88/h us-east-1 and $8.944/h eu-west-2. Slots give independent pods; `up` refuses past the cap and counts other live slots at full TTL cost. MAX_PODS raised 2, 4, 6, 8.
- Runpod: secure-cloud on-demand H100 SXM $3.99/h, H200 $5.29/h, L40S, A100, RTX; image `runpod/base:1.6.0-cuda1320-ubuntu2404`; TTL by an on-pod `bounds-ttl` timer calling GraphQL `podTerminate` with the pod-scoped key (the account key is not on the pod). 32 pod lines. Balance ran out on 11-03 night ($2.56), so later GPU work moved to AWS.
- Known pod-script defects fixed late: `down` with an instance in `shutting-down` (`0e6eb59`, 4 of 5 pods in G3 timed out); concurrent `up` calls can race past the slot check (HANDOFF line 210, not fixed in the log I read); `pkill -f` self-match killed a remote shell once.
- Everything computed on pods arrives by `pod/bounds_pod.sh pull` into `runs/<stamp>-<host>-<what>/`. Certificates cite those run directories and sha256s of their inputs.

### 4.3 The AWS profile incident (2368019)

- docs/ooc-schur.md (final Progress line): "a first launch went to the wrong AWS account. The shell had `AWS_PROFILE=dev`, and `bounds_pod.sh` used an inherited profile. That pod ran 3 minutes ($0.04) and was taken down with its key pair and security group." Commit `2368019` (11-04 01:30 local): the script now uses `BOUNDS_AWS_PROFILE` (default `sandbox`), ignores an inherited `AWS_PROFILE`, and saves the profile in each slot's state file. The same commit makes `gpu_pod.sh setup` wait for the dpkg lock.
- The docs describe **one** pod in the wrong AWS account, not several. The matching ledger line is `ooc-gpu`, g6.xlarge, 2026-11-04 05:46:09 to 05:49:01Z, $0.0392. The ledger has no `profile` or `account` field, so an auditor cannot confirm from the ledger which pods ran in which account. Earlier pods used the default profile `sandbox` unless the launching shell exported another; there is no recorded evidence of other dev-account launches, and none can be ruled out from the ledger alone. Check AWS CloudTrail in both accounts for instances tagged `Project=photonics-bounds`.
- **Impact on results: none recorded.** The incident affects where the 3-minute pod ran and who was billed. No certificate or bundle depends on that pod (it was an OOC GPU smoke attempt; the successful Step A run is the later `ooc-gpu2` g6.xlarge in Sandbox).

## 5. Open issues and next steps as the repo records them

### 5.1 docs/week-results.md "Next"

1. **Full tight 7λ run.** `field-sym-L281-imchi2` and its spec are ready. One p5.4xlarge, `--eps 2e-8 --x0 1000 --s0 1000 --relax leaf --mirror --batch-solves --inplace-schur --block 1536`, `--time-limit` at 2x a 7,200 s prediction, `--resume` checkpoints, certify with `sparse-ldos`. Expect 1.5 to 2.1 h and $10 to $19. Rerun the 4λ mirror gate first (the code now has `b10b393`'s SDPT3 step rules, about 18 min). Compare against a fast-GCD run on the same 281-cell instance; GCD's 43.69 is on the 280-cell offset instance, a different problem. HANDOFF overnight rule forbids this run overnight; budget now $209.87 of $300.
2. **Sharper 10λ claim.** Waits on the independent review of the correction-search change (done in `157216f`: "sound with caveats") plus verify2 on the new y'. See §5.2.
3. **Fast GCD at ε 1e-7 for every size.** Cost nothing extra at 4λ (27.614351, +0.046% over tight); try ε 1e-8 at 4λ and rerun 7λ at ε 1e-7.
4. **Completion IPM speed.** `backoff` (10.7 s) and the CPU Lanczos dual step (6.7 s) are 27% of a 7λ iteration and the GPU idles 28%. `--batch-factors` and `--device-lanczos` exist, off by default, never timed on an H100.

### 5.2 Certifier and 10λ

- The 10λ claim is split across documents: HANDOFF line 300 and bundles say **59.632339585071165** (ε 1e-4, certifies directly, margin 109). docs/certifier-sharpening.md and the showcase (`b6f3279`) say **56.40340288924479** (ε 1e-7, iteration 25) and 56.55681726246573 (ε 1e-5 warm, iteration 7, standing in for the unsaved final iterate), both through a **correction** (y_nu raised 1.01% and 0.60%), shift σ 4.56e-10 and 3.37e-10, proof error 6.9e-13 and 4.8e-13, 13 attempts each, about 320 s and 10.9 GB. There is no bundle for either. verify2 was **not run** on them: its error bound at 10λ (5e-10 to 7.4e-9) is at or above these shifts, so verify2 could not confirm them as written. The review (`157216f`) re-ran certifier/ only. The 56.40 claim is therefore single-checker.
- Open from the reviews: (a) early stop trusts a double-double count at σ_min where growth can be 1e8 larger (completeness only); (b) incomplete underflow bound (≤ 2e-31 in ‖R‖ at 10λ), fix options (refuse values below ~2^-470, or charge extra per term) not applied; (c) `inv_perm` not validated in `residual_entries_dd`; (d) no run-time FTZ/DAZ assertion; (e) conversion of 10λ GCD iterates to `y.npy` was "not reviewed" (certifier-sharpening line 405); (f) verify2 triple-double or larger `--delay-tol` needed before calling 67.32 independently checked; (g) proof slack at n 7,321 is 2.65e-10 vs ε 1e-9 for the mode converter, so double-double is "needed past ~10k unknowns" on the SDPA path.
- 4λ low loss on the completion IPM: converged dual, **not certified** (ε below the proof error; `certify` refused after 16 corrections, assembly error 5.4e-12 vs ε); next run with ε about 2e-11 is expected to certify at about 0.1% of η cost. A stop on `schur_not_pd` writes no `state.npz`, so `--resume` fails.

### 5.3 bundles/README.md "Open work"

- verify2 runs for ldos-L1-imchi4-princeton (1λ Im χ 1e-4) and ldos-L2p5-imchi2-sparse-ipm (2.5λ); each under a minute.
- Thin 10λ ε 3e-4 margin (67.32): widen with a larger `--delay-tol` or a triple-double residual.
- verify2 `sparse-ldos` is not a check inside bundles: add a `verify2-sparse` tool to `verify.sh` and a `checks` entry per sparse bundle (would add about 15 min at 10λ).
- Build the 3λ dense tarballs (`bundles/make_bundle.sh --pack ldos-L3-imchi2-tight ldos-L3-imchi4-lowloss`, 3.3 GB each; the desktop disk was 97% full on 11-03).
- Three README-table numbers cannot be bundled (§3.4). No bundle yet for the week-results values, 56.40/56.56, the mirror gates, or the mode-converter floor and cap ceilings (their check is `check.sh` and the second checker: "verify2 proves the 3,660 px ceiling too", `309adc1`).

### 5.4 Out-of-core Schur (docs/ooc-schur.md) go/no-go for a tight 10λ run

- Done: CPU (23 checks, 0.5λ/1λ end to end, bit-equal build), GPU Step A on an L4 (bug fixed, 23 of 23 pass, 0.5λ and 21-cell mirror certify 1.6465721695557 and 1.6830279113586). Step A's literal no-go ("bit stable across two repeats") fired and was waived (§3.6).
- Not done: Step B (H100 microbenchmarks, 7λ OOC iterate-match, 10λ 3-iteration run). Model: 10λ factor 41 s, 210 to 310 s per iteration, 70 to 110 iterations, 4.1 to 9.5 h, $28 to $65 (confidence 0.5 within 1.5x).
- **Go** when: 10λ-size factorization ≤ 55 s; pinned bandwidth ≥ 20 GB/s; the 7λ iterate-match passes (step lengths to 1e-6 over 3 iterations vs the in-core trace); a 10λ iteration ≤ 350 s; peak ≤ 76 GB device, ≤ 200 GB host. **No-go** when out-of-core factorization runs below half of in-core speed (> 75 s at 10λ) or the `--block 1024` build does not fit beside persistent state. **Redesign** when solves exceed 10 s. The full 10λ tight run needs Ian's approval ($30 to $65) and conflicts with the 11-03 direction ("no 10λ tight runs on the project budget") unless he changes it.
- Main open risk: persistent device state at 10λ is unmeasured.

### 5.5 Mode converter (docs/modeconv-frontier.md, "Where this stands: parked (2026-11-04)")

- Parked by Ian and the modeconv session. Findings with project-assigned confidences: no purity ceiling below 1 in larger squares (about 85%; may be known); conditional ceilings (about 60%; the cap is a design-class choice a reviewer can call arbitrary); purity is a weak engineering metric; 7,321 unknowns is 9x Stanford's size but far below the 57,600 of the largest published tight 2D bound.
- If resumed: start with a converted-power bound (likely needs neither floor nor cap); first ask a physicist whether the no-ceiling result is known and whether converted power is the right objective. Open items listed in the doc: the IPM step-rule fix is not tried on the emitter solvers (since done: `b10b393`); the 1λ third family (high-Q) exists physically (||y||²/||z_t||² reaches 94,765 and rising vs 43 at 2/3λ).

### 5.6 Other recorded open threads

- **G5 / G6**: size and rank sweep to 100 λ², Ceviche table and 3D probe are `pending`. 3D (2 to 3 µm slab at a coarse grid, "tens of dollars per run") is in the HANDOFF Direction and has no code.
- **G7 open release** (docs/g7-open-release.md): goal set, nothing done toward the three "Done when" criteria (an outsider reproduces a published case on rented hardware; README answers "I have $X: what is the largest bound I can prove?"; each claimed result traces to a run directory and a checker-accepted certificate). Project license "not chosen yet" (README). Borrowed code: dolphindes (MIT) in `gcd/` and `audit/`; cvxgrp WaveOperators.jl and PhysicalBounds.jl (MIT) ported in `builder/modeconv.py`. Runtime dependencies keep their licences (CHOLMOD LGPL; cuDSS NVIDIA's). cuHALLaR's README restricts free use to academic work (HANDOFF line 178, ask Ian). Several published pages (`site/`, `dash/`) link or embed claude.ai artifacts; the release plan lists "open problem files and results" that must be reconcilable with §3.4.
- **Hardware bet (HANDOFF Direction)**: a ~$10 benchmark of MI300X fp64 and Blackwell emulated fp64 against the H100 has not run; Runpod MI300X is $2.39/h.
- **Low-loss tight at 3λ**: IPM stalls at iteration 120 (primal step 2e-10, pinf 0.28), so its distance to the true value is unknown (certified 687.16316; lowest dual objective 5e-4 lower in η, uncertified). 4λ low loss on the completion IPM uncertified (§5.2).
- **Princeton Fig. 2a 1λ point** (4.37 vs certified 4.5733 and dolphindes 4.5955): unexplained, with the public code ruled out and unpublished code open. Journal version (Opt. Express 34, 7337) was not obtained (bot challenge); "journal Fig. 2a reads the same 1λ point (4.33 to 4.36)" per `b762c30`. Expert questions in docs/friend-note-draft.md are unsent.
- **Design-floor gap**: low-loss 2λ/3λ best designs reach only 27 and 110 vs ceilings 205 and 687 (ratio 0.11); "factor-9 gap unattributed: optimizer or bound" (HANDOFF line 276, docs/design-floors.md).
- **verify2 / audit residuals**: 11 of 219 corrected certificates are badly infeasible duals where verify2's 1e-7 relative margin is the larger one; resolution studies for G1 and LDOS use point-sampled geometry (odd/even multiples change waveguide width).
- **Process gap noted in docs**: "concurrent `up` calls can race past the slot check" (HANDOFF line 210).

## Audit flags: process

Reproducibility gaps and process risks to test. Ordered by how cheaply they can be tested and how much a failure would change the picture.

1. **Clean-checkout `./check.sh` cannot run as committed.** It needs gitignored binaries (`instances/dense/*.c128`, `instances/field/*.bin`, `research/memory/inst/symavg-L21-imchi2.G.c128`) and a tracked `y_last.npy`. Test: clone the root repo (there is no remote, so copy the directory), delete `instances/**/*.bin`, `*.c128`, `.cache/`, rebuild with builder/README.md commands, check each rebuilt file's sha256 against the JSON, then `./check.sh` and `./check.sh --full`. Expected from the record: 11 of 11 in about 1 minute. A failure at rebuild-hash would confirm §3.3.
2. **Working tree is dirty and the ledger is behind in git.** Decide which tree is the audited one. Diff the uncommitted `--refine` option (`ipm/ldos_ipm_gpu.py`, 26 lines) against a clean `check.sh` run; confirm default behaviour (refine 0) is unchanged on the golden traces. Confirm the 14 uncommitted ledger lines and `pod/prices.json` match `aws` billing.
3. **Certifier hash drift.** HANDOFF says `6478382b…`, bundles record `5ef66954…`, the tree is `f4f4a005…`. Test: run every `bundles/*/verify.sh` with the current certifier (expected: statuses and bounds unchanged; the bundle results do not pin the source hash). Then check out `500b11c` and `1aedecf^` and show the 23 bundle results are identical under each source hash. This also tests the "13 earlier certificates give the same bound text" claim in docs/certifier-sharpening.md.
4. **Re-run a sample of bundles from a clean directory with only tarball inputs.** At minimum: `ldos-L1-imchi2-tight` (3.810093995839194), `ldos-L4-imchi2-completion` (27.60178390307106), `ldos-L7-imchi2-gcd-eps1e-4` (46.332068545096441), `ldos-L10-imchi2-gcd-eps1e-4` (59.632339585071165, 73 s, 10 GB), `modeconv-60x96` (0.97864405155110013) and `modeconv-60x96-published-code` (0.97903894795094782, the factor-of-2 comparison). Check that `verify.sh` fails (non-zero) when a single byte of `y.npy` or the spec is changed, and when `y` is perturbed to be infeasible. Confirm the bundle manifests' `source_matches` flags.
5. **Independence of the two checkers.** Both certifier/ and verify2/ are agent-written, committed under one author (certifier `f0f234b` 11-01 18:57; verify2 `4251938` 11-02 13:34). Review whether any shared assumption (the Weyl correction, `sparse-ldos` congruence term, `scale` convention, the identity-direction/`y_nu` handling) appears in both. Run each on the other's planted-bad-dual sets (certifier/tests: 166 planted + 84 + 30 + 8; verify2: `test_planted.py`, `test_sparse_planted.py`). Cross-check the claim "257 certificates agree; 208 of 219 corrected cases verify2 lower".
6. **The 56.40 and 56.56 10λ certificates have no second checker and no bundle.** Run verify2 with its larger delay tolerance (or implement the triple-double residual) on `runs/20261104T0550Z-desktop-shift-selection/e7-it25` (spec `afd77959…`, y `f7ce3cb2…`); expect it cannot confirm at σ 4.6e-10. Until then treat 59.632 (bundled, margin 109, verify2-confirmed) as the 10λ claim and 56.40 as certifier-only. Also audit the GCD-iterate-to-`y.npy` conversion (`gcd/make_spec_and_y.py`), which the sharpening review explicitly did not cover (line 405).
7. **Instance provenance chain.** For each reported number, trace: builder command → instance file sha256 → solver run directory → `y.npy` sha256 → certificate JSON (which records input hashes and the certifier source hash). Spot-check that the certificate's recorded `spec` hash is the file on disk. Rebuild one instance on a second machine (different CPU) and compare: expect equality only to ~1e-16 for field instances and a 15th-digit `scale` difference for large sparse LU specs; confirm a rebuilt spec re-certifies the stored `y` to the same bound within shown digits.
8. **Physics fidelity is outside the certifier.** Test independently: (a) rebuild the 0.5λ and 1λ LDOS instances from the physical statement (Maxwell + PML + pixel susceptibility) in a separate code and compare η from the dual to 1e-10; (b) check `sense.scale` per family (0.915456, 0.967117) and the `kappa`, `theta` rules; (c) reproduce the factor-of-2 argument by hand, on the 800-constraint G1 set, and decide on the weighted-metric caveat; (d) ask a physicist the questions in docs/friend-note-draft.md (unsent) and docs/modeconv-frontier.md; (e) verify the Princeton anchors (4.5955 pixel dual from dolphindes; 1.6556 at 0.5λ).
9. **Stale and contradictory docs.** Grep and reconcile: HANDOFF "Certifier" hash; HANDOFF G6a row; HANDOFF line 300 vs `b6f3279` (10λ); week-results 10λ mechanism vs certifier-sharpening refutation; certifier-sharpening line 221 ("5λ, 6.5λ deleted") vs bundles/README; docs/friend-note-draft.md (refuted indefinite-Z guess); README results table (includes three unbundlable numbers). Identify any number in README/showcase/dash that is not backed by a certificate JSON in `runs/` or a bundle.
10. **Spend and account provenance.** Reconcile `ledger.jsonl` against AWS Cost Explorer for the Sandbox account and the Runpod invoice; look for pods that ran in the wrong AWS account (only one recorded: `ooc-gpu`, 3 min, $0.04) via CloudTrail `RunInstances` with `Project=photonics-bounds`. Confirm each cert's run directory is from a Sandbox or Runpod host (certificate `host` and trace `env` stamps) and that no result depended on the dev-account pod. The ledger has no account/profile field, and it overcounts some lines (TTL billing) and misses at least one launch until found by hand.
11. **Single-machine history.** No git remote, 287 commits, about 190 untracked run/research entries and a dirty tracked tree. Back up and take a content hash of `runs/` before auditing. Check that every `runs/...` path named in HANDOFF or a bundle manifest `origin` exists and is tracked (`git ls-files`).
12. **Rule adherence.** Test that the flag rule (losers and flags deleted with a doc line) and the pre-commit `check.sh` rule were followed: for each solver/builder commit, check the message for check.sh / golden-rewrite statements; compare `check/golden/*.jsonl` history with `git log -p`; confirm each `--write-golden` commit carries the reason (`a22e363`, `b10b393` should). Several early commits (11-01/02) pre-date `check.sh` (`81532d7`, 11-03 06:10), so the rule only applies from there.
13. **Nondeterminism claims.** Re-run a GPU IPM 0.5λ solve twice on one GPU and show y differs at ~1e-9 step-length and certifies equal to 1e-13; re-run fast GCD 1λ with `SEED` unset twice and with different `--time-limit` and compare the dual and the certified value. Quantify how much of any reported "+0.3%" GCD calibration gap (docs/gcd-calibration.md) is within run-to-run spread.
14. **Process-claim measurements are the agents' own.** "Measured over five sessions", "live feedback", "11 of 11", "25 to 30 minutes blocked" (HANDOFF "Loop discipline") are not independently logged outside agent reports. Treat them as context, not evidence.
