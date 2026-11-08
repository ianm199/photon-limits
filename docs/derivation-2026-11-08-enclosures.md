# Computable continuum enclosures for the weighted complement

8 November 2026, updated with the compact-term falsifiers. **No bound on the ball has yet
been certified.** The acceptance bar is a fully enclosed value below **20.8**,
the supplied comparison with the published eight-shell result in
[arXiv:2008.08168](https://arxiv.org/abs/2008.08168). Below 18 is a secondary
goal; 17 was only a planning number. The new
[continuum driver](../research/3d/continuum_certify.py) implements rigorous
scalar bounds, an Arb base-assembly path, and a coupling-tail Gram path.
The obligation-2 round adds `--comparison`: a verified finite Schur pencil,
an explicit positive square, and analytic projection/compact reserves covering
the full complement. Stored-model tests pass, but do **not** prove continuum
positivity. In particular, the implemented unweighted compact reserve has an
analytic obstruction at the small auxiliary angular cutoffs. Arb paths have
not been executed locally. The useful residual energy and joining all verified
blocks to the end-to-end gate remain unfinished. The current results and pod
commands at the end supersede the earlier build notes.

**Overnight update:** the E34-constrained smooth ten-band cap multipliers
pass their exact pointwise lifts but fail a different necessary condition:
the radial-interface Newton operator has a verified negative trial value.
The final section derives that obstruction, distinguishes it from the
method-only E36 test, and supplies exact optimizer cut files and a read-only
adapter for zone_opt. No positive continuum reserve is claimed.

**Previous-round finding:** the then-new zo16/32/64/128 multipliers have a verified
negative continuum principal symbol. This is stronger than the earlier
failure of a sufficient compact-reserve estimate. Neither a larger cutoff
nor a different tau nor a finite-rank correction can make these exact
multipliers positive on the full ball. The final section gives the proof,
new commutator estimate, finite J=64/128 tests, and reusable optimizer cuts.
The default is now zo32 at zero backoff. The old 16.49 multiplier and its
budgets below are historical, not the target of the new tests.

The notation and equations (7)–(12) below refer to the
[weighted-complement derivation](derivation-2026-11-07-weighted-complement.md).
The electrostatic kernels, comparison identity, and source formulas come from
the [6 November derivation](derivation-2026-11-06-continuum-complement.md), called
“the earlier derivation” here. Numerical evidence is in
[A2 in the continuum and C19](../research/3d/README.md).

The earlier sections use the superseded multiplier in
`runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy`, plus the
specified anchor backoff. Its **array-bytes** SHA-256 is
`8a21356d7d19bd7c1507ff732f13533abbfcd2efe4ae88b1d8f41bf910009ac4`;
the `.npy` file hash is different. Freeze the effective array, tau knots, band
edges, and physical constants before an interval run. Backoff `2e-6` here means
`t = 2e-6 * 1.9209`, using the probe's fixed scale. Recomputing that scale on
each mesh changes the multiplier. Reproducing a particular certifier run
requires its exact scale or saved effective array.

## Parameters, witness, and acceptance test

Let \(\mathcal L=\Lambda_1-i\Lambda_2\),
\(\chi^{-1}=\alpha-i\gamma\), \(k=2\pi\), \(R=0.3\),
\(r_s=R+d=0.4\), \(\rho_0=k^2/(12\pi)\), and
\(\beta=k\gamma/(2\rho_0)\). Keep the full electrostatic operator
\(0\le N\le I\), with \(G=-N+K\); subtracting only its radial contact term
does not give a compact remainder. Write

\[
 D_0=\beta I-\alpha\Lambda_1+\gamma\Lambda_2,\quad
 V=\mathcal L+ibI,\quad a=\sqrt\tau,\quad
 F_\tau=D_0-\frac{(V+\tau I)(V^*+\tau I)}{4\tau}.
\]

There is a useful backoff detail. Under \(\Lambda_2\mapsto\Lambda_2+tI/\gamma\),
also move the comparison witness \(b\mapsto b+t/\gamma\). This leaves \(V\)
unchanged and adds \(tI\) to \(F_\tau\). Keeping the original \(b\) can destroy
the margin. For the rounded seed and the fixed scale above,
\(b=2.56249\) becomes **2.600908038418**. This changes a proof witness, not
the already specified multiplier.

Fix a weight grid, independent of later auxiliary refinements, containing
every physical radial-zone edge and every tau knot. For each weight cell
\(I_i\), polar band \(b'\), and local component \(c\), set

\[
 w_{b'ci}=\min_{r\in\partial I_i}
 \left[\beta-\alpha\lambda_{1,b'cz}+\gamma\lambda_{2,b'cz}
 -\frac{(\lambda_{1,b'cz}+\tau(r))^2+
              (\lambda_{2,b'cz}-b)^2}{4\tau(r)}\right].       \tag{E1}
\]

Take interval **lower** endpoints of these minima. The second derivative in
tau is \(-|V_{b'cz}|^2/(2\tau^3)\le0\); thus linear tau on each cell proves
\(F_\tau\succeq M_w\), with \(\alpha_0=1\). At a zone edge, evaluate the
formula separately with each neighboring zone's multiplier. Enforce
\(w_*:=\min w_{b'ci}>0\). A finer weight grid improves the envelope but defines
a different weight; keep it fixed while comparing complement cutoffs.

Let \(S\) be the volume-normalized, constant-cell basis through angular order
\(L\), with every \(m\), and let \(R_E=I-P_S\). The target is \((n,L)=(64,128)\).
Set \(W_0=R_E M_wR_E|_E\). All inverse-weight norms below mean this compressed
operator, not the compression of \(M_w^{-1}\). For continuum columns \(D\subset E\),
their exact weighted Gram is the finite expression

\[
 \Gamma_w(D)=D^*M_w^{-1}D-
 (\Phi^*M_w^{-1}D)^*(\Phi^*M_w^{-1}\Phi)^{-1}
                         (\Phi^*M_w^{-1}D),                  \tag{E2}
\]

where \(\Phi\) is an orthonormal embedding of \(S\). Dropping the subtraction
gives a safe upper bound, potentially much worse.

The final scalar test on the excited \(m=1\) block is

\[
 \boxed{D_{\rm ball}\le d_S+\frac{\rho_w^2}{2\kappa_1}.} \tag{E3}
\]

Acceptance requires the right side to be strictly below 20.8.
Here \(\rho_w\) encloses the norm of the full Schur residual. Other blocks
need positive \(\kappa_m\), even when their sources vanish. The factor \(1/2\)
counts the two equal signs of \(m=1\); add the vacuum one only in \(d_S\).

## Single theorem for the certificate gate

The following is the **entire sufficient theorem** behind `assemble_claim`.
The sharp route currently has no successful numerical realization of all
hypotheses. The implemented full-norm alternative also fails at this witness. The separate formulas
below explain how to construct the constants; finite diagnostics are not
substitutes for any hypothesis here.

Before this sufficient theorem is evaluated, the driver checks a
necessary local condition: the principal symbol (E34) must be positive
semidefinite at every interior point and direction. A verified negative
Rayleigh quotient causes immediate refusal. Finding no negative witness in
the finite search proves **none** of the hypotheses below. In particular,
the physical continuum comparison remains necessary. For discontinuous
radial multipliers, the interface condition (E42) below is another necessary
test. Neither a finite interface trial family nor E34 replaces hypothesis 3.

1. **Physical operator and geometry.** Work on the full vector space
   \(L^2(B_R)^3\), with the outgoing vacuum dyadic Green operator including
   its contact term, \(G=-N+K\), \(0\preceq N\preceq I\), and
   \(\operatorname{Asym}G\succeq0\). Use the radiative tangential-source
   normalization above and the passive susceptibility \(\chi=10+0.01i\).
   The usual continuum dual identity applies to the admissible material
   designs in this ball. All physical lengths, susceptibility, source, band
   boundaries, and multiplier entries specify exact real numbers. Diagonal
   local-frame, axisymmetric multipliers make the negative-m blocks
   unitarily equivalent to positive-m blocks and excite only \(m=\pm1\).
2. **Base and solve.** An orthonormal embedding \(\Phi_m\) defines the
   finite base, \(A_m=\Phi_m^*Q\Phi_m\), \(B_m=\Phi_m^*Q R_E\).
   Interval analytic integration encloses every entry of \(A_m,r_{S,m}\),
   including the source orders which fold into the base through band
   multiplication. Residual-checked Cholesky witnesses prove \(A_m\succ0\)
   for every base block. The quadratic certificate gives
   \(d_S\ge1+\tfrac12 r_{S,1}^*A_1^{-1}r_{S,1}\).
   For an approximate solution \(x\), let
   \(e=r-Q\Phi_1 x\), \(e_S=\Phi_1^*e\), \(e_E=R_Ee\), and enclose
   \(E_S\ge e_S^*A_1^{-1}e_S\).
3. **Weight, compact reserve, and continuum comparison.** The continuous
   piecewise-linear \(\tau>0\), constant on the origin zone, and \(b\ge0\)
   give the exact comparison identity in obligation 2. The fixed cellwise
   tensor weight obeys \(0<w_*I\preceq M_w\preceq M_{F_\tau}\), verified
   separately on both sides of every multiplier interface. Enclose
   \(\epsilon_H,\epsilon_K\) on all angular orders and all radial
   functions by (E8)–(E12), and hence a weighted reserve \(z_w\) by (E4)
   or a sharper proved weighted bound. The implemented projected-column
   alternative is specified in (E25)–(E32) below; it requires a nested auxiliary
   space, an enclosed inverse-weight Gram, a contraction witness for the square
   columns, and the augmented Cholesky inequality (E27). For the unprojected
   alternative, for each required m, explicitly
   represent the **continuum columns**, project them off \(S\), and enclose
   (E2). A finite residual-checked generalized spectral witness must prove
   \[
   R_E(P_0+Z_F)R_E-(1+t_c)\widetilde U_m\widetilde U_m^*
      \succeq-\eta_{T,m}W_0,\qquad t_c>0.
   \]
   This is a finite calculation with continuum column integrals. It is not
   a generalized eigenvalue calculation of a finite radial compression of
   \(\Sigma\). All omitted positive terms may be discarded.
4. **Directional coupling.** In the projected alternative use the exact
   \(U=R_EQ\Phi A^{-1/2}\) and \(\widetilde U=E B_F^*A^{-1/2}\).
   The square root is not numerically trusted: the augmented inequality
   handles its finite part, and a verified dominating factor bounds the
   omitted part by (E31). In the unprojected alternative a verified factor witness
   \(A_m\succeq(1-\epsilon_{A,m})L_mL_m^*\), \(\epsilon_{A,m}<1\),
   defines \(\Psi_m=\Phi_mL_m^{-*}/\sqrt{1-\epsilon_{A,m}}\) and
   \(U_m=R_EQ\Psi_m\). Thus
   \(B_m^*A_m^{-1}B_m\preceq U_mU_m^*\).
   Use the exact analytic columns (E13) and a verified scaled Parseval
   Gram (E15), with any additional column-approximation errors included in
   (E16), to prove
   \(\|W_0^{-1/2}(U_m-\widetilde U_m)\|\le\delta_m\).
   All quantities, including factor-inverse residuals, are enclosed.
5. **Positivity on the full ball.** For every represented m,
   \[
   \kappa_m=1-\eta_{T,m}-z_w-(1+t_c^{-1})\delta_m^2>0.
   \]
   In the projected alternative replace this expression by (E32), including
   its projection and positive-square reserves. For every \(|m|>\max(J,J_X,L)\), finite-rank columns vanish by
   axisymmetry; prove the uniform bound \(1-z_w>0\), or the sharper uniform
   `uniform_m_tail_kappa` in (E29). Check the finitely
   many intervening blocks too, even when their source is zero. It follows
   that \(\Sigma_m=C_m-B_m^*A_m^{-1}B_m\succeq\kappa_mW_0\).
6. **Residual, including all tails.** Enclose the continuum energy of an
   explicitly defined approximation \(\widetilde e_E\) using (E2),
   \(E_w\ge\|W_0^{-1/2}\widetilde e_E\|^2\), and a full-space error
   \(\varepsilon_e\ge\|e_E-\widetilde e_E\|\). The latter includes the
   source tail (E21), the contracted Parseval band tail or proved (E24),
   radial output errors, and integration errors. Enclose
   \(\gamma_B\ge\|W_0^{-1/2}B_1^*A_1^{-1/2}\|\), for example by
   \(\|W_0^{-1/2}\widetilde U_1\|+\delta_1\), and set
   \[
   \rho_w=\sqrt{E_w}+\varepsilon_e/\sqrt{w_*}
                      +\gamma_B\sqrt{E_S}.
   \]
   Then \(\rho_w\ge\|W_0^{-1/2}(e_E-B_1^*A_1^{-1}e_S)\|\).
   The general sharp-band tail proved here is **\(O(J^{-1/2})\) in norm,
   \(O(J^{-1})\) in squared norm**, not geometric or \(J^{-2}\).
7. **Arithmetic.** Every bound above has an outward-rounded enclosure.
   Floating Cholesky factors, inverses and eigenvalue candidates are only
   witnesses; their residuals and input errors must be checked. The
   floating verifier's arithmetic/range prerequisites must pass on the
   actual CPU/GPU. Arb ball arithmetic and analytic series remainders
   cover physical assembly. High-precision unverified `mpmath` quadrature,
   convergence differences, and externally asserted “verified” flags do
   not meet this hypothesis.

Under these hypotheses the block inverse identity and weak duality prove
(E3), with the upper endpoints in the numerator and the positive lower
endpoint of \(\kappa_1\) in the denominator. Report the resulting value even
if it exceeds the target; acceptance additionally requires it to be less
than 20.8. A finite model's dual value alone proves none of these omitted
continuum hypotheses. The implementation never accepts a CLI-supplied
`kappa`, `delta`, residual energy, or `verified` flag.

**Implemented full-norm alternative to hypotheses 3–6.** The same conclusion
holds with the same physical/weight/base/arithmetic assumptions if
\[
 q_*\ge\|Q\|,\quad z_*\ge\|Z\|,\quad
 \kappa_m=1-z_*/w_*-q_*^2/(\mu_m w_*)>0,
 \quad \mu_m\le\lambda_{\min}(A_m),
\]
and \(1-z_*/w_*>0\) for \(|m|>L\). Here
\(q_*=\beta+\|\mathcal L\|(|\chi^{-1}|+1+\mathcal K)\) and
\(z_*=3A_a(2A_a)+(2A_a)^2+v_*\mathcal K\) are valid choices.
These control every radial and angular omission without a projection; they
include the entire compact operator as the radial reserve. For the source,
\(r_*=(3+\|\mathcal L\|)\,e_{\rm src}(0)/\sqrt2\) bounds the excited
block's entire right-hand side: in this normalization \(\|f\|=3\|E\|\).
Set \(x=0\), \(\widetilde e_E=0\), \(E_S\ge r_S^*A^{-1}r_S\) from the
verified quadratic solve, and
\[
 \rho_w=r_*/\sqrt{w_*}
              +q_*\sqrt{E_S/(\mu_1 w_*)}.
\]
Multiplication is bounded in full space by its exact essential supremum, so
all source and band tails are included; no uncomputed tail is set to zero.
This deliberately loses all residual cancellation. The driver's general
gate additionally requires a verified scaled-tail Gram even on this branch.
At the specified witness this alternative already fails before coupling:
\(1-z_*/w_*<-791.11\). It supplies a rigorous but useless bound, not a
claim that the operator has a negative direction. A useful certificate
requires the sharper Gram construction above.

## Obligation 2: all omitted radial functions, angular orders, and interfaces

The following is a complete sufficient construction with named constants.
It provides both a bound on \(C\) and, after obligation 3, on \(\Sigma\).
It does not infer either bound from the pointwise symbol.

Define

\[
 H=[N,a],\quad
 J_a=\tfrac12(Ha-aH)+aNH-HNa+H^2,\quad
 Z=J_a+\operatorname{Herm}(VK),\quad
 X=aN-(V^*+\tau I)/(2a).
\]

The exact identity is
\(Q=M_{F_\tau}+X^*X+a(N-N^2)a+b\operatorname{Asym}G+Z\).
The middle three terms are positive. Choose an auxiliary projector \(F\)
through order \(J\ge L\), on a possibly finer physical radial mesh, and put

\[
 H_F=FHF,\quad K_F=FKF,\quad
 J_F=\tfrac12(H_Fa-aH_F)+aNH_F-H_FNa+H_F^2,\quad
 Z_F=J_F+\operatorname{Herm}(VK_F).
\]

Crucially, \(a\Phi_F\), \(aN\Phi_F\), and \(V\Phi_F\) are continuum
column functions; the last multiplication is not projected back into \(F\).
Retain at least \(P_0=X^*F_X X\) on the important finite directions. Its
columns are \(X^*\phi=Na\phi-(V+\tau I)\phi/(2a)\). The explicitly positive
rank-one-per-\((l,m)\) terms of \(a(N-N^2)a\), and regular-wave radiation
terms of \(b\operatorname{Asym}G\), can also be retained. Dropping their
remaining tails costs nothing. Omitting all of \(X^*X\) may be fatal.

For bounds \(\epsilon_H\ge\|H-H_F\|\),
\(\epsilon_K\ge\|K-K_F\|\), define

\[
 A_a=\|a\|_\infty,\quad M_a=\|a'\|_\infty,\quad v_* =\|V\|_\infty,
 \qquad
 \epsilon_Z=3A_a\epsilon_H+
       (2\|H_F\|+\epsilon_H)\epsilon_H+v_*\epsilon_K,
 \quad z_w=\epsilon_Z/w_* .                                \tag{E4}
\]

A direct bound on \(W_0^{-1/2}R_E(Z-Z_F)R_EW_0^{-1/2}\) may replace
\(z_w\) and will likely be needed for useful constants. The unweighted
division by \(w_*\) is a deliberately conservative fallback.

**Finite computation.** Express \(R_E(P_0+Z_F)R_E=D_C M_C D_C^*\), with
explicit continuum columns as above. Enclose their weighted Gram (E2) and
the lower spectrum of \(\Gamma_w^{1/2}M_C\Gamma_w^{1/2}\), including zero.
Call the magnitude of its negative part \(\eta_C\ge0\). Then

\[
 C\succeq(1-\eta_C-z_w)W_0.                                \tag{E5}
\]

For the Schur complement, instead enclose the negative part of

\[
 T=R_E(P_0+Z_F)R_E-(1+t_c)\widetilde U\widetilde U^*,
 \qquad t_c>0,
\]

in the same weighted Gram calculation, calling the result \(\eta_T\).
Include interval Gram, projection, and finite spectral verification errors
in \(\eta_T\). Obligation 3 then gives

\[
 \boxed{\Sigma\succeq\kappa W_0,\qquad
 \kappa=1-\eta_T-z_w-(1+t_c^{-1})\delta^2.}                  \tag{E6}
\]

This retains the *relative directions* of compact negative terms, positive
squares, and coupling. It is stronger than subtracting three unrelated
scalar norms. For \(|m|>\max(J,J_X,L)\), these finite-rank columns vanish;
\(1-z_w>0\) gives uniform tail coercivity. Check every remaining block.

**Analytic angular tails.** For \(l\ge1\), in radial measure \(r^2dr\),
write \(\nu=l(l+1)\), \(u=(l,-\sqrt\nu)^T\),
\(v=(l+1,\sqrt\nu)^T\). The static off-contact kernel is

\[
 \mathcal N_l(r,s)=\frac{r^{-l-2}s^{l-1}}{2l+1}uv^T\quad(r>s),
 \qquad H_l(r,s)=(a(s)-a(r))\mathcal N_l(r,s),                \tag{E7}
\]

with the transpose static kernel on the other triangle. The M-sector
commutator and \(l=0\) commutator vanish. A uniform Schur-test bound is

\[
 t_H(J)=M_aR\left[\frac1{J+3}+\frac{J+2}{J(J+1)}\right],
 \qquad \sup_{l>J}\|H_l\|\le t_H(J),\quad J\ge1.            \tag{E8}
\]

This is \(O(J^{-1})\) with its constant displayed, not a fit to the measured
\(0.18/l\). For sharper constants integrate the absolute kernel with
\(|a(r)-a(s)|\) itself, and/or enclose the negative part of \(J_{a,l}\)
directly. The latter avoids turning its positive part into an error.

For the dynamic remainder define the finite one-dimensional integral

\[
 \mathcal K^2=4\pi\int_0^{2R}
 \frac{\pi(4R+x)(2R-x)^2}{12}
             (2|xk_t(x)|^2+|xk_r(x)|^2)\,dx,
\]
\[
 k_t=\frac{[(kx)^2+ikx-1]e^{ikx}+1}{4\pi x^3},\qquad
 k_r=\frac{2[(1-ikx)e^{ikx}-1]}{4\pi x^3}.                 \tag{E9}
\]

It equals \(\|K\|_{HS}^2\). Cancel the removable singularities in the
integrand by Taylor series before quadrature. With
\(k_l^2=\|K_l^M\|_{HS}^2+\|K_l^N\|_{HS}^2\),

\[
 t_K(J)^2=
 \frac{\mathcal K^2-\sum_{l=1}^J(2l+1)k_l^2}{2J+3}
 \quad\Longrightarrow\quad \sup_{l>J}\|K_l\|\le t_K(J).    \tag{E10}
\]

Use the upper endpoint for \(\mathcal K^2\) and lower endpoints for the
subtractions. Substituting \(\|F_lK_lF_l\|_F^2\le k_l^2\) gives a cheaper
valid formula, implemented in the checker. Even the unsubtracted bound
\(\mathcal K/\sqrt{2J+3}\) is uniform. No unproved \(l^{-2}\) operator
estimate is needed. In these conventions \(K_0=0\).

**Analytic radial tails, including arbitrarily rapid oscillations.** For
each retained \(l\), set

\[
 h_l^2=\iint r^2s^2\|H_l(r,s)\|_F^2\,dr\,ds,
 \quad e_{H,l}^2=h_l^2-\|F_lH_lF_l\|_F^2,
 \quad e_{K,l}^2=k_l^2-\|F_lK_lF_l\|_F^2.                  \tag{E11}
\]

These are Hilbert–Schmidt projection identities. Their upper endpoints
bound operator errors on **every** omitted radial function, without
asserting any smoothness of that function. Set
\(\epsilon_H=\max(t_H,\max_{l\le J}e_{H,l})\), and likewise for \(K\).
Radial and angular omissions combine by this maximum because these two
compact operators preserve \(l,m\). That statement does not apply to the
full band-multiplied Schur complement.

There is also a genuine radial-frequency estimate. Let \(\mathcal D=
-r^{-2}\partial_r r^2\partial_r\) have its regular condition at zero and
Neumann condition at \(R\). If \(F_p\) retains its first radial eigenmodes,
with first omitted frequency \(\omega_{p+1}\), then for \(T_l=H_l,K_l\)
with finite weak-derivative integrals,

\[
 \|T_l-F_pT_lF_p\|\le
 \frac{C_{T,l}}{\omega_{p+1}},\qquad
 C_{T,l}^2=\iint r^2s^2
 (\|\partial_rT_l\|_F^2+\|\partial_sT_l\|_F^2)\,dr\,ds.    \tag{E12}
\]

This follows by applying the spectral Poincare inequality to the output
and input kernels and using orthogonal Hilbert–Schmidt projections.
For the actual constant-cell projector replace \(1/\omega_{p+1}^2\)
by the cell factors

\[
 p_i^2=\frac1{V_i}\int_{a_i}^{b_i}\int_{a_i}^r rs(r-s)\,ds\,dr,
 \quad V_i=(b_i^3-a_i^3)/3,
\]

inside the corresponding derivative integrals; \(p_0^2=b_0^2/10\).
This gives an \(O(h)\) operator-error bound when those integrals are finite.
Split at tau knots and \(r=s\), and check weak continuity before using a
derivative bound. If it fails, use (E11), which still converges. Neither
formula gives a radial-frequency gain on \(N\) itself. The measured \(h^2\)
convergence of the *dual value* is not an operator-error bound.

**Interfaces.** Only the continuous radial \(a\) is differentiated. Actual
multiplier and weight jumps remain as bounded multiplication operators in
the identity and continuum columns. Both radial and polar jumps, their
intersections, the ball boundary, and the frame-axis exceptional sets are
therefore included. No assumption that \([N,\mathcal L]\) is compact is made;
it is generally wrong at a jump. There is no missing surface term to estimate
by a small number. All such effects remain in \(X^*X\) and the exact products.
Discontinuous tau would invalidate this argument.

**Tonight and falsifier.** (E1), finite generalized Schur eigenvalues, and
the one-/two-dimensional integrals in (E8)–(E12) are computable tonight on
a CPU pod. A verified negative finite \(C\) or \(\Sigma\) direction rules out
positive coercivity at this multiplier. A positive finite minimum is only
an upper bound on the continuum minimum. A too-large \(\eta_T+z_w\) rejects
this particular sufficient construction, not the multiplier. Try
interface-localized radial/angular refinement before an expensive full
Gram enclosure. Completing (E6) tightly at \((64,128)\) tonight is uncertain.

The rounded seed illustrates the cost: \(w_*=0.00207882\),
\(A_a=0.345832\), \(M_a=2.34312\), and \(v_*=0.199873\).
The crude bound (E8) is **0.01090 at 128**, **0.001372 at 1024**.
These are commutator-norm bounds, not the measured negative eigenvalues
of \(J_a\). They cannot be substituted for a useful Schur margin. Even a
few-percent \(z_w\) budget requires much sharper estimates or very large
auxiliary cutoffs. The finite basis cutoff 128 and the analytic-tail
cutoff \(J\) are distinct choices.

## Obligation 3: directional coupling and an explicit delta

Verify a factor of the analytic base such that
\(A\succeq(1-\epsilon_A)LL^*\), \(0\le\epsilon_A<1\), and define

\[
 D=L^{-*}/\sqrt{1-\epsilon_A},\qquad \Psi=\Phi D,
 \qquad U=R_EQ\Psi.
\]

Then \(B^*A^{-1}B\preceq UU^*\). No replacement of \(A^{-1}\) by
\(1/\mu\) is used. Let \(\Pi_J\) be the full angular projector, with no
radial truncation, and choose the following concrete column approximation:

\[
 \begin{split}
 \widetilde Q_J\Psi={}&D_0\Psi
 -\tfrac12VN\Psi-\tfrac12N\Pi_JV^*\Psi\\
 &+\tfrac12VK\Psi+\tfrac12K^*\Pi_JV^*\Psi
                +b\operatorname{Asym}G\Psi,\\
 \widetilde U={}&R_E\widetilde Q_J\Psi .                    \tag{E13}
 \end{split}
\]

Keep direct band products in (E13) as piecewise angular functions. Only
the input to the two adjoint operators is truncated. Consequently

\[
 U-\widetilde U=-\tfrac12R_E(N-K^*)(I-\Pi_J)V^*\Psi.        \tag{E14}
\]

Since \(N,K\) preserve angular order, define the **entire** input-tail Gram

\[
 T_J=D^*\left[\Phi^*M_{|V|^2}\Phi-
       (\Pi_JV^*\Phi)^*(\Pi_JV^*\Phi)\right]D.             \tag{E15}
\]

Its first term is a finite sum of weighted band overlaps; its second uses
rectangular overlaps through \(J\). Radial-zone alignment makes the input
radial cells exact. Parseval accounts for *all* \(l>J\), not just a measured
annulus of angular orders. Enclose the subtraction in the safe direction;
interval cancellation can require extra precision.

If \(e_{U,r}\) bounds radial representation errors **after the factor D**,
and \(e_{U,q}\) bounds column evaluation errors in ordinary operator norm,
then a concrete bound is

\[
 \boxed{\delta\le\frac{(1+t_K(J))\sqrt{\lambda_{\max}(T_J)}/2
                          +e_{U,r}+e_{U,q}}{\sqrt{w_*}}.}   \tag{E16}
\]

For example, an enclosed error Gram of the scaled columns bounds
\(e_{U,r}^2\) by its largest eigenvalue; the sum of squared column-error
bounds is a safe, weaker substitute. Applying a large Frobenius bound to
unscaled columns and then dividing by \(\sqrt\mu\) is avoidable. An exact
weighted error Gram can also replace the \(1/\sqrt{w_*}\) loss. Projection
onto \(E\) costs at most one in the ordinary-norm estimate.

Equations (E14)–(E16) and the squared triangle inequality prove the requested
directional bound (11), for any \(t_c>0\):

\[
 B^*A^{-1}B\preceq(1+t_c)\widetilde U\widetilde U^*
                      +(1+t_c^{-1})\delta^2W_0.           \tag{E17}
\]

Scan \(t_c\) in the finite Gram computation; reducing it increases the
tail penalty. In particular, \(t_c=0.1\) costs \(11\delta^2\).
If the Gram gives \(k_0=1-\eta_T-z_w\), positivity requires
\(\delta<\sqrt{k_0/11}\), and reserving loss \(\ell_\kappa\) requires
\(\delta\le\sqrt{\ell_\kappa/11}\).

**Column count and quadrature.** There are exactly \(\dim S_m\) columns
before an independently verified rank reduction:

\[
 d_0=n(3L+1),\qquad d_m=3n(L-m+1)\quad(1\le m\le L).
\]

At \((64,128)\), this is **24,576 on the excited block**, 24,640 on
\(m=0\), and 1,609,792 columns over the nonnegative representative blocks.
Stream blocks and column tiles; there is no justification for calling
this a handful of columns. One complex excited-block Gram is about 9.66 GB.
The independent radial Green kernels are much smaller and reusable.

For (E15), angular integrals of diagonal local-frame components can use
polynomial antiderivatives in \(u=\cos\theta\), separately in each band.
Products of orders at most \(J,L\) have degree at most \(J+L+2\);
a Gauss rule with \(2q_u-1\ge J+L+2\) is a safe exact-polynomial target
*if its nodes/weights and evaluations are enclosed*. For the full column
Grams use \(2q_u-1\ge2J_{\rm col}+2\). The finite float checker uses the
existing theta quadrature \(q_\theta=J+L+16\), without a rigor claim.

For (E13), integrate each radial cell and tau subcell; split Green kernels
at \(r=s\). Use analytic static power integrals and scaled Bessel products
for dynamics. Start with 32 radial nodes, compare 64 for diagnostics, then
replace the comparison by an interval remainder. The output fields need
not be projected into constant cells: integrate their Gram directly. This
can remove \(e_{U,r}\) and leave only verified evaluation errors.

**Tonight and falsifier.** (E15), the analytic formula (E16), and their
dependence on \(J\) are computable tonight; the checker implements them in
floats. They may already reject a proposed cutoff/tolerance. On the small
\((8,16)\) base, \(\delta_{\rm angular}\) from this conservative formula is
2.511 at \(J=12\), 1.575 at \(J=24\), 0.860 at \(J=64\), and 0.589 at
\(J=128\), before radial or interval errors. The last still costs 3.81 in
kappa when \(t_c=0.1\). These are not target estimates, but they show that
this conservative construction needs a much larger cutoff or a tighter
weighted error Gram. A larger *upper-bound formula* does not prove that the true
delta is large. A finite lower bound on the norm of the error, exceeding
the allocated delta, does falsify that particular approximation.

For a decisive weight-route falsifier, refine the same analytic base and
weight, and compute \(\kappa_f=\lambda_{\min}(\Sigma_f,W_f)\) and
\(\Delta_{w,f}=s_f^*W_f^{-1}s_f/(2\kappa_f)\). If a verified finite
\(\Delta_{w,f}\ge20.8-d_S\), the corresponding best-scalar multiplication-
weight route cannot close. Both the inverse-weight energy and the loss
from \(1/\kappa\) can only get worse in the full complement. This conclusion
requires the same base, exact compressions, and the same fixed weight.
The measured \(\theta_{\rm rel}\approx0.41\) belongs to the 64-cell split;
the saved 32-cell excited split has about 0.774 at backoff 2e-6.

## Obligation 4: enclose the residual while preserving cancellation

For a numerical base solution \(x\), form the single continuum field
\(h=r-Q\Phi x\). Let \(e_S=r_S-Ax\), \(e_E=R_Eh\). Then exactly

\[
 s=e_E-B^*A^{-1}e_S.                                        \tag{E18}
\]

Use (E2) to compute the weighted energy of an approximation
\(\widetilde e_E\). If its ordinary field error is \(\varepsilon_e\),
and \(E_S\ge e_S^*A^{-1}e_S\), take

\[
 \rho_w=\sqrt{\Gamma_w(\widetilde e_E)}+
                \varepsilon_e/\sqrt{w_*}+\gamma_B\sqrt{E_S},
 \qquad
 \gamma_B\le\|W_0^{-1/2}\widetilde U\|+\delta.              \tag{E19}
\]

This is (7)–(8) with computable constants. The finite Gram supplies the
first coupling norm. Source/evaluation uncertainty in \(r_S,A\) must enter
\(E_S\); a tiny floating solve residual alone says nothing about it.

A practical construction uses the physical source truncated at \(M\), and
the *one-vector* version of (E13) for \(\Phi x\). Integrate the squared norm
of their combined residual, with actual signed/complex coefficients. Do
not add the separate norms of the large fields \(r_E\) and \(B^*x\).
Keep the direct band products exactly. One safe error budget is

\[
 \varepsilon_e\le
 (k/(2\rho_0)+\|\mathcal L\|)e_E^{\rm src}(M)/\sqrt2
 +\tfrac12(1+t_K(J))\|(I-\Pi_J)V^*\Phi x\|
 +e_{e,r}+e_{e,q}.                                         \tag{E20}
\]

The division by \(\sqrt2\) converts the two-sign source norm below to one
\(m=1\) block. It is safe to omit it. Compute the vector tail in (E20) by
the unscaled version of (E15), contracted with \(x\); this preserves the
directions and may be far smaller than an operator bound times \(\|x\|\).

**Source tail with a terminating formula.** Put \(X=kR\), \(x_s=kr_s\),
\(q=(R/r_s)^2=0.5625\), \(n=M+1\),
\(C_X=(1+X^2/3)^2+1\), and

\[
 S_0=\frac{q^n}{1-q},\quad
 S_1=q^n\left[\frac n{1-q}+\frac q{(1-q)^2}\right],\quad
 S_2=q^n\left[\frac{n^2}{1-q}+\frac{2nq}{(1-q)^2}
                                  +\frac{q(1+q)}{(1-q)^3}\right].
\]
\[
 [e_E^{\rm src}(M)]^2\le
 \frac{R e^{2x_s+X^2/(2M+5)}}{8\pi r_s^2}
 \left[X^2 S_0+C_X(S_0+2S_1/x_s+S_2/x_s^2)\right].          \tag{E21}
\]

This follows from the absolute regular-Bessel series and the finite
outgoing-Hankel formula in the earlier derivation. It bounds both signs
of the incident-field tail; \(\|f_{>M}\|\le k e_E^{\rm src}/(2\rho_0)\).
The rate is \(O(M(0.75)^M)\) in norm. Float evaluations give
\(2.5732\cdot10^{-6}\), \(3.7693\cdot10^{-10}\), and
\(4.9766\cdot10^{-14}\) at \(M=64,96,128\). These are evaluations of a
conservative upper-bound formula, pending outward rounding. Choose 96
for a cheap source-tail budget. A finite sum of the sharper Bessel bounds
before this termination improves it further.

**Band multiplication has only an algebraic angular guarantee.** Here is
an explicit proof and constant, including diagonal tensor weights at the
poles. It avoids assuming that the local theta/phi axes define a smooth
tensor at those points.

Let \(f(r,\theta,\phi)\) be a bandwise smooth finite angular field with
azimuthal index \(m\), expressed as a Cartesian vector. It may have jumps
at \(B\) interior latitude interfaces. Define computable envelope constants

\[
 M_f^2=\int_0^R r^2\sup_{\theta,\phi}|f|^2\,dr,\qquad
 D_f^2=\int_0^R r^2\sup_{\theta,\phi}|\partial_\theta f|^2\,dr,              \tag{E22}
\]

with one-sided suprema in each band. For our finite expansions they are
finite and can be enclosed by polynomial/interval bounds; differentiation
includes the local frame. Moreover
\(|\partial_\phi f|\le(|m|+1)|f|\), since rotation of the frame has norm one.

Choose \(\varepsilon\le1/2\) and at most one quarter of the smallest band
width. A cutoff \(\chi_\varepsilon\) rises linearly from zero at each
interface to one a distance \(\varepsilon\) away. It is zero in the polar
caps of radius \(\varepsilon\), rises to one by \(2\varepsilon\), and has
\(|\partial_\theta\chi|\le1/\varepsilon\). The collars are disjoint.
The smoothed field \(f_\varepsilon=\chi_\varepsilon f\) is globally \(H^1\),
and elementary area and gradient estimates give

\[
 \|f-f_\varepsilon\|\le M_f\sqrt{4\pi B\varepsilon+8\pi\varepsilon^2},
\]
\[
 \|\nabla_\Omega f_\varepsilon\|\le
 \sqrt{4\pi D_f^2+4\pi(|m|+1)^2 M_f^2\log(2/\varepsilon)}
                  +M_f\sqrt{4\pi B/\varepsilon+8\pi}.       \tag{E23}
\]

For clarity, the logarithm bounds \(\int_\varepsilon^{\pi-\varepsilon}
d\theta/\sin\theta\); it includes the possible axis singularity of the
Cartesian angular derivative of an anisotropic local-frame tensor.
Cartesian scalar harmonics through order \(J-1\), tensored with a constant
vector, lie in the vector-harmonic space through \(J\): the vector index
shifts total angular order by at most one. Applying the scalar spectral
Poincare inequality componentwise therefore proves

\[
 \boxed{\|(I-\Pi_J)f\|\le
 M_f\sqrt{4\pi B\varepsilon+8\pi\varepsilon^2}
 +\frac{\sqrt{4\pi D_f^2+4\pi(|m|+1)^2M_f^2\log(2/\varepsilon)}
           +M_f\sqrt{4\pi B/\varepsilon+8\pi}}{\sqrt{J(J+1)}}.}          \tag{E24}
\]

Take \(\varepsilon=1/J\) once the collar condition holds. This proves
**\(O(J^{-1/2})\) in norm, \(O(J^{-1})\) in squared norm**, for fixed input
degree and \(m\). The constants are not uniform as the input degree grows.
The polar contribution is \(O(\sqrt{\log J}/J)\) and does not worsen the
band-jump rate. A nonzero latitude jump prevents a general geometric
tail claim. Its coefficient energy typically has the same \(1/J\) scale;
we do not need that asymptotic as a proof.

This applies to \(V^*\Psi\), \(\mathcal L E_{\le M}\), and the direct band
products in (E13). Applying \(N\) to a tail gives no extra general decay.
For the analytic source add (E21) after a finite source truncation. For
column mixtures use a matrix-valued envelope or sum squared column
bounds. At practical cutoffs **Parseval (E15) is usually much sharper**
than (E24). Integrating the piecewise output field directly avoids paying
for its band tails twice.

**Tonight and falsifier.** The residual is only one excited field, so its
piecewise Gram, contracted Parseval tail, source tail, and base solve
residual are the cheapest continuum ingredients. They are realistic
tonight, including interval integration if the radial kernels are ready.
A verified finite residual-weighted correction already above \(20.8-d_S\)
rejects the fixed-weight route. A finite exact dual value above 20.8, or a
negative finite direction of \(Q\), rejects the multiplier itself. A
failure of the fitted \(h^2\) extrapolation alone rejects the prediction,
not either operator theorem.

## Obligation 1: interval assembly and finite arithmetic

The stored-float certificate must be augmented in the following places.

| Quantity | Exact integrals or data to enclose | Suggested treatment |
|---|---|---|
| Base Green blocks and source vectors | Regular-wave cell integrals; ordered double integrals of regular/outgoing Bessel products; contact term | Scaled power series and Hankel polynomials, triangular radial integration, 80–160-bit Arb balls initially |
| Base angular overlaps, source rectangular overlaps, weight and tail Grams | Band integrals of products of local-frame components | Polynomial antiderivatives in cos(theta); interval endpoints/normalizations; no theta sampling assumption |
| Compact radial tails | Squared kernels in (E11), derivatives when used, and the global integral (E9) | Split at r=s and tau knots; subtract electrostatic powers before evaluation; bound series remainders |
| Column/residual weighted Grams | Products of radial Green outputs, sqrt(tau), inverse piecewise weight; exact projections off S | Integrate each smooth subcell; enclose all Gram subtraction and finite solves in (E2) |
| Physical and witness data | pi, geometry, chi, tau knots, b, effective lambda and source truncation | State which decimal inputs are exact and which stored binary floats are exact; enclose conversion consistently |

On a triangle containing the origin use \(s=rt\), combine powers with
the volume measure, and cancel the static terms *symbolically*. Never
integrate an unscaled \(y_l(kr)\) over an origin cell. The exact radial
contact term is inserted separately. These steps also avoid catastrophic
cancellation in \(K=G+N\) at large \(l\).

For an analytic implementation use the absolute Bessel-series remainder
and finite Hankel formula from the earlier derivation, with certified
Taylor bounds for exponentials. Arb ball integration or interval Taylor
integration is appropriate. Ordinary high-precision `mpmath` plus
agreement between two precisions is a diagnostic; it becomes an enclosure
only with interval arithmetic and explicit quadrature/series remainders.
Plain 32-versus-64 Gauss agreement is not a proof either.

Deliver entrywise or factor-scaled assembly errors \(E_A,E_r\) to the
existing residual-verified arithmetic. For example, if \(\widehat A=LL^*\),
then an enclosure of
\(\|L^{-1}(A-LL^*)L^{-*}\|\le\epsilon_A<1\) supplies exactly the factor
required by obligation 3. Estimate this error directionally; a uniform
per-entry bound times a 24,576-dimensional block may consume the small
base eigenvalue. Use the verified quadratic residual formula for \(d_S\).

**Tonight and falsifier.** Interval radial kernels can be cached once per
\(l\), since they are shared across \(m\). The full \((64,128)\) factor/Gram
verification remains a large pod job; this checker is dense and does not
solve that storage problem. The cheapest falsifier is a finite negative
Rayleigh direction with uncertainty smaller than its magnitude. An
assembly uncertainty larger than a soft eigenvalue means that the proposed
precision/tolerance is inadequate, not that the analytic base is indefinite.

## Budget at 64 base cells, order 128, backoff 2e-6

There is a bookkeeping issue in the supplied “base about 16.456.” In the
saved weighted trace it is **16.455810 at order 24**. The order-128 value
on 64 cells has not been measured here. At 32 cells, the same-backoff
order-24 value is 16.405216, while the order-128 certificate is 16.422843:
an increase of **0.017627**. Carry that as a provisional angular-base
allowance; otherwise the budget hides roughly 0.018. Transfer of this
increment to 64 cells is a prediction, not a bound.

Let \(f_w\) denote weighted/exact correction looseness on the target model.
The latest supplied 32-to-64-cell, order-24 measurements are **9.47 for
the fitted tensor weight**, **about 10.8 for scalar tau**, with
\(\theta_{\rm rel}\simeq0.62\). Transfer of those numbers to the target
64-cell, order-128 base is still a prediction. In particular, theta_rel
is a finite relative-coupling measurement, not a proved continuum kappa.

A concurrent [32-to-64-cell tensor trace](../runs/20261107T230915Z-x3d-tensor-n64-l24-b/trace.jsonl)
became available during this task. At order 24 and backoff 2e-6 it reports
\(F_{\rm seed}\) looseness 9.5764 and \(F_{\rm fit}\) looseness 9.4739,
with corrections 0.48451 and 0.47932. These are a different base and a
weight on the fine cells; they do not establish the 64-cell target value.
The driver's default knots are the rounded **seed**, not the fitted witness.
Use `--tau-file` and its matching pre-backoff `--b` to test a saved fit; the
number 9.47 and `c0=0.002` do not specify those knots or prove positivity.

| Contribution in D units | Evidence / assumption | Tensor, f_w=9.47 | Scalar, f_w=10.8 |
|---|---|---:|---:|
| Requested provisional base | Rounded 64-cell order-24 float | 16.4560 | 16.4560 |
| Transfer base from order 24 to 128 | 32-cell measured increment, transferred heuristically | 0.0176 | 0.0176 |
| Remaining radial correction | (16.504 − 16.456) times f_w | 0.4546 | 0.5184 |
| Angular complement beyond 128 | Exact-value estimate 0.002 times f_w | 0.0189 | 0.0216 |
| Subtotal before enclosure loss | Radial/angular cross effects are still unmeasured | **16.9471** | **17.0136** |
| Loss of 10% of finite kappa | Multiply the joint correction by 1/0.9 | 0.0526 | 0.0600 |
| 2% increase in residual norm | Then multiply correction by 1.02² | 0.0213 | 0.0242 |
| Base interval/rounding allowance | Planning reserve, not measured | 0.0010 | 0.0010 |
| Source tail with M=96 | Formula (E21); w_* >= 0.002, kappa >= 0.1, residual norm <= 2, multiplier norm <= 3 | <0.000001 | <0.000001 |
| Planned total | **Conditional, not a certified upper bound** | **17.0220** | **17.0988** |
| Margin below 20.8 | | **3.7780** | **3.7012** |
| Margin below 18 | | **0.9780** | **0.9012** |

The 10% kappa reserve must cover *together* the weighted compact tail
\(z_w\), the coupling-tail penalty, finite Gram enclosure error, and
any decrease of the generalized minimum beyond the tested model. The 2%
norm reserve must cover \(e_{e,r},e_{e,q}\), the contracted angular tail,
and \(\gamma_B\sqrt{E_S}\). They are allocations, not separate measured
constants. Positivity errors are multiplicative through kappa; they
cannot be added as if their units were D.

The radial and angular rows are a planning decomposition only: the full
residual has cross terms. Evaluate one joint energy in (E19) for the proof.
With those illustrative reserves the rough formula is

\[
 D_{\rm plan}=16.4746+
       \frac{1.02^2}{0.9}\,0.0500 f_w,
\]

allowing **\(f_w<74.83\) for 20.8**, and **\(f_w<26.39\) for 18**.
For example \(f_w=70\) gives 20.5206 in this planning formula.
More usefully, fix \(f_w=9.47\) and replace 0.9 by the retained fraction
\(r_\kappa=\kappa_{\rm continuum}/\kappa_{\rm finite}\). Then
\[
 D_{\rm plan}=16.4746+0.4926294/r_\kappa.
\]
It would suffice to retain about **11.4%** of the finite margin for 20.8,
or **32.3%** for 18. Retaining 12% gives 20.5798; retaining 35% gives
17.8821. Thus the new target can pay for considerable proved slack.
It cannot pay for a nonpositive continuum kappa. The current completely
unstructured compact-norm fallback gives \(C/W_0\ge-791.114\), before
subtracting coupling. That bound is inconclusive; it demonstrates why a
useful finite comparison Gram and radial remainder still matter.

## Checker, small-run evidence, and pod sequence

[enclosure_check.py](../research/3d/enclosure_check.py) imports `zone_certify`
and `sphere_bound` without modifying them or `schur_probe`. It creates no
trace files, disables bytecode writes, fixes BLAS/OpenMP to one thread, and
prints JSONL tagged `float64_not_enclosed`. Its base/fine split includes
both omitted angular orders and omitted radial cells. The weight grid
stays on the base cells. All results are selected-m diagnostics; default
is just m=1.

Small command (a local timeout is intentional):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  timeout -k 1s 27s python -B research/3d/enclosure_check.py --lmax 8 --nrad 16
```

The final local run took **4.02 seconds after imports**, with a base of 384
columns and a fine matrix of dimension 1152. The tensor seed gave
\(\kappa_f=0.683071\), \(\theta_{\rm rel}=0.702509\), and weighted/exact
looseness 11.3897 on this small split. This small-base value does not
predict the target. The Schur value identity agreed to displayed precision;
independent base assembly versus fine compression differed by
\(3.36\cdot10^{-14}\) in Frobenius norm. The source constants and global
\(\mathcal K^2=5.0838681881\) are also printed. The two Gauss evaluations
of the latter differed by \(1.8\cdot10^{-15}\), which is an accuracy check,
not an interval radius.
For its finite residual field, the compressed inverse-weight energy was
12.45077, the continuum constrained energy (E2) was 12.54133, and the
unconstrained integral was 12.76422, in the expected order. These numbers
do not include the missing continuum residual field.
Separate m=0 and m=2 smoke checks completed together in 4.31 seconds;
both finite Schur complements were positive. The tails-only ladder
through J=128 completed in 2.44 seconds. Each local command had a
27-second timeout and one numerical thread.

On the pod, first do affordable tensor falsifiers and a coupling-tail
ladder; for example:

```sh
python -B research/3d/enclosure_check.py --lmax 24 --nrad 64 \
  --aux-lmax 32 --aux-nrad 128 --m 1 \
  --lam runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy

python -B research/3d/enclosure_check.py --lmax 24 --nrad 64 \
  --tails-only --tail-lmax 64 128 256 --m 1 \
  --lam runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy
```

These are pod commands, not local runs. `--lmax` and `--nrad` specify the
base; `--aux-*` specify the finite complement probe. `--tail-lmax` controls
the all-angular Parseval Gram separately. `--quad` changes only the K-tail
quadrature, not the base/fine assembly rules. `--tau-file` accepts a JSON list
of knots at the physical zone edges; `--b` is its pre-backoff comparison
shift. For an already backed-off input array, use `--backoff 0` and the
matching effective `--b`. Supply every m (or run separate jobs) before
making a finite all-block feasibility statement. A reported finite failure
has exit code 2; a completed diagnostic has code 0 and still explicitly
reports `continuum_certified: false`.

The checker implements (E1), (E8)–(E10)'s cheaper angular formula, (E15)–(E16)'s
angular part, (E21), and finite weighted Schur/residual diagnostics. It also
evaluates (E2) for the finite residual viewed as a continuum field. It does
**not** implement interval assembly, compact radial HS enclosures, the
continuum positive-square Gram, or radial errors in the coupling columns.
Those absent constants are not silently set to zero. Large target runs
need tiled/structured assembly; the dense reference implementation can
require hundreds of GB. The exact scaled tail Gram can be computed by
matrix actions and a verified norm bound without storing every rectangular
overlap at once; that optimization is outside this checker.

The productive order tonight is: fix the tensor witness; run the finite
joint angular/radial falsifier; evaluate source and contracted residual
tails; measure the scaled coupling-tail Gram versus cutoff; then spend
interval work on the compact-tail constants and the promising Gram blocks.
All four obligations now have finite data plus explicit analytic remainder
formulas. That is not a claim that all four will close tonight.

## Build status: what is verified and what is still float

[continuum_certify.py](../research/3d/continuum_certify.py) is a **partial,
fail-closed build**. It imports the existing modules read-only, forces one
numerical thread, disables bytecode, and prints JSONL. Ordinary runs write
no files. The optional `--export-effective-lam` creates a new file exclusively
and refuses to overwrite one. Missing enclosures or a nonpositive kappa give
exit code 2, with no `D_ball_upper` or certified-value statement. Dry plans
and self-tests give code 0 without asserting physical certification.

**Assembly choice: python-flint/Arb, using analytic series integration.**
This implements the full interval-assembly option, rather than an a-priori
error estimate for the old quadrature. The regular Bessel series has a
geometric bound on its first omitted term; the outgoing spherical Hankel
function is a finite Laurent polynomial times an exponential with an explicit
Taylor remainder. Integrate products exactly term by term, splitting the
Green kernel at the diagonal. On a diagonal cell the ordered integral is
\[
 \int_a^b r^{h+2}\!\int_a^r s^{j+2}\,ds\,dr
 =\frac{M_{h+j+5}(a,b)-a^{j+3}M_{h+2}(a,b)}{j+3},
 \quad M_p(a,b)=\int_a^b r^p\,dr.
\]
At the origin omit the zero lower-end term before evaluating singular
monomials. Include both orderings and the radial contact term. Products of
series errors are retained. Angular component products are polynomials in
cos(theta); Arb coefficient/moment matrices integrate each band, with exact
pi-based endpoints. Radius, distance and susceptibility are exact decimal
inputs. Binary64 multiplier and tau entries define exact witness numbers.
See the official [Arb ball API](https://python-flint.readthedocs.io/en/latest/arb.html)
and [complex matrix API](https://python-flint.readthedocs.io/en/latest/acb_mat.html).

The result is a binary64 midpoint and an entrywise modulus radius. The
additional analytic error in `Herm(Lambda U)` is bounded by
\(|\widetilde\Lambda|E_U+E_\Lambda(|\widetilde U|+E_U)\), symmetrized,
and added to `zone_certify`'s `eQ`, together with the beta error. The source
right-hand side gets its own interval assembly and omitted-source folding
error. Thus the old float quadrature is never silently treated as exact
physical data. This path is implemented but **not run with Arb locally**:
python-flint is absent, and the attempted install failed because network
name resolution was unavailable. Its pod smoke test is mandatory before a
large run; no target base interval value has been produced.

| Obligation | Implemented verified arithmetic | Outstanding work for a useful bound |
|---|---|---|
| 1 | Arb Green/Bessel and polynomial angular assembly, physical source tail, existing Cholesky/quadratic witnesses and analytic `eQ` addition | Execute and validate Arb path, then enclose the target base; no timing or result yet |
| 2 | `--comparison`: augmented Schur Cholesky witness, retained positive square, inverse-weight Gram, analytic HS projection residuals, Parseval column remainders, and analytic preflight falsifier | Execute the Arb path; obtain a positive reserve budget. Stored assembly verifies only its stored model. The older main diagnostic remains **A versus its base weight**, not Sigma |
| 3 | Arb Parseval difference, residual-checked inverse factor, relative factor error and scaled-tail Gram spectral witness; projected comparison also includes radial column tails | Execute Arb path, sharpen its global-norm losses, and scale beyond the dense CPU reference |
| 4 | Directed rational source tail; full-field residual fallback after an enclosed base solve, including all bands by multiplier norm | Cancellation-preserving continuum residual energy, its contracted band tails and output-integration errors |

The delta path defines its columns as **exact analytic radial fields** in
(E13), so there is no radial *projection* error in that definition. It does
not claim to have computed their continuum Gram. A residual-checked floating
inverse of L contributes a factor \((1-\eta_{\rm inv})^{-2}\) to both the
relative factor error and the scaled-tail norm, and the latter also carries
\((1-\epsilon_A)^{-1}\). This avoids treating a triangular solve as exact.

Local directed-arithmetic results for the rounded seed, with physical
decimals 0.3, 0.1, 10 and 0.01, are
\[
\begin{split}
 w_*&=0.002078819335817411\quad\text{(exact binary64 lower witness)},\\
 \mathcal K&\in[2.2547434860991853,\,2.2547434860991857],\\
 e_{\rm src}(96)&\le3.7692448939030303\,10^{-10},\\
 t_H(128)&\le0.010900183943062434,\qquad
 t_K(128)\le0.1401029432350181,\\
 z_*&\le1.646661779962448,\qquad
 1-z_*/w_*\ge-791.1139425591138.
\end{split}
\]
Here source/tail intervals enclose the **analytic bounds**, not measured
errors. K uses a Taylor polynomial, exact polynomial moments of the
ball-overlap volume, and an explicit remainder; it is not a Gauss-rule
convergence comparison. The effective multiplier's array hash is
`7bf7e2d099c8cb68064c31a3442f28f18b093a7d4dd01e08e206a6614aaa6ac1`.
The weight minimum is taken **after** rounding the individual weight cells
down to binary64, so every later use refers to the same weight.

The local self-test passed in **1.41 seconds after imports**. It checks
rational transcendental enclosures, every missing-hypothesis refusal,
nonpositive-kappa refusal, a synthetic complete theorem, finite Cholesky
witnesses, exact rational checks of complex matrix-product error bounds,
angular polynomial conventions against the existing implementation, and
independent float cross-checks of the analytic source/K formulas. An analytic
constants run took 1.71 seconds and correctly refused certification. Every
local numerical invocation had a 27-second timeout and one thread. These
tests do not validate the unavailable Arb implementation or the GPU path.

The base near 16.47, exact correction near 0.05, fitted looseness 9.47,
scalar looseness 10.8 and theta_rel 0.62 remain **finite floating evidence**.
So do the transferred target budget, 10% kappa reserve and 2% residual
reserve. No such number enters the certificate gate. The elementary
full-norm alternative includes every omitted mode but fails positivity;
no finite generalized eigenvalue is promoted into a continuum bound.

## Pod commands in order, with timing estimates

Run from the bounds directory, in an environment with NumPy/SciPy and the
existing CUDA/CuPy stack for the GPU steps. The new dependency is
**python-flint**, not mpmath. The following uses a new run directory and
freezes the effective multiplier before invoking the original certifier,
whose automatic backoff scale otherwise need not equal 1.9209.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
enclosure_run=$(mktemp -d runs/continuum-20261108-XXXXXX)
enclosure_lam=runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy

python -m pip install python-flint
timeout -k 1s 27s python -B research/3d/continuum_certify.py --selftest
timeout -k 1s 27s python -B research/3d/continuum_certify.py --selftest-arb
python -B research/3d/continuum_certify.py --lam "$enclosure_lam" \
  --backoff 2e-6 --export-effective-lam "$enclosure_run/lam-effective.npy"

RUN_DIR="$enclosure_run" python -B research/3d/zone_certify.py \
  --device gpu --dry-plan --lmax 128 --nrad 64 --rzones 16
python -B research/3d/continuum_certify.py --device gpu --dry-plan \
  --lmax 128 --nrad 64 --source-lmax 160 --tail-lmax 256
```

Install: usually 1–3 minutes. Rational self-test: measured about 1.5 seconds
locally after imports. Arb smoke: **unbenchmarked**, budget 5–25 seconds for
the tiny fixture; a timeout or failed cross-check means stop and investigate,
not increase dimensions. Dry plans and export: seconds. The local target
dry plan reports **38.674 GB** for `zone_certify`, **48.388 GB** including
the new driver's extra dense error-array allowance. Use an 80 GB GPU and
ample host RAM; the plan describes device arrays, not total host storage.

Next verify the actual GPU arithmetic, then obtain a stored-float target
reference using exactly the exported multiplier:

```sh
RUN_DIR="$enclosure_run" python -B research/3d/zone_certify.py \
  --device gpu --probe-gpu --lmax 128 --nrad 64 --rzones 16
RUN_DIR="$enclosure_run" python -B research/3d/zone_certify.py \
  --device gpu --stream --lmax 128 --nrad 64 --rzones 16 \
  --source-lmax 160 --lam "$enclosure_run/lam-effective.npy" --backoff 0
```

Probe: budget 2–10 minutes, unmeasured on this build. Stored-float target:
budget **30–90 minutes** including one-thread CPU assembly, an engineering
estimate. The previous 32-cell order-128 run measured 193 seconds of GPU
work per point and 1,244 seconds overall. Cubic scaling of the GPU portion
alone predicts about 26 minutes at 64 cells; the structured implementation
can change that estimate. This run still does **not** enclose physical
Green/quadrature entries; it is a reference for the next stage.

Profile one small interval block and its verified scaled-tail Gram, then
increase only after inspecting the enclosure radii:

```sh
python -B research/3d/continuum_certify.py --lmax 2 --nrad 16 --m 1 \
  --source-lmax 16 --tail-lmax 8 --lam "$enclosure_lam" --backoff 2e-6 \
  > "$enclosure_run/arb-small.jsonl"
python -B research/3d/continuum_certify.py --lmax 24 --nrad 64 --m 1 \
  --source-lmax 96 --tail-lmax 128 --lam "$enclosure_lam" --backoff 2e-6 \
  > "$enclosure_run/arb-delta-l24.jsonl"
```

Both commands currently end with code 2 because their continuum positivity
test fails and they only request m=1. Small block: budget 1–3 minutes until
measured. The order-24 CPU reference uses large dense matrices and verified
factor/Gram products: budget **1–6 hours**, with at least 32 GB host RAM.
This is a planning range, not a benchmark; stop after the small profile if
the projected cost is unsuitable. It produces an enclosed delta, not an
enclosed target kappa. Supply a fit's actual saved tau/b witnesses if using
the fitted tensor weight; the defaults are the seed.

Target **analytic base only**, after successful small Arb and GPU checks:

```sh
python -B research/3d/continuum_certify.py --device gpu --base-only \
  --lmax 128 --nrad 64 --source-lmax 160 --tail-lmax 256 \
  --lam "$enclosure_lam" --backoff 2e-6 \
  > "$enclosure_run/arb-base-l128-n64.jsonl"
```

Budget **2–12 hours** for this unbenchmarked Arb reference plus GPU
verification; profile a single `--m 1` block first to replace this very
uncertain range with actual timings. Arb angular moment matrices and radial
series are evaluated on one CPU thread. The existing GPU time does not
predict that cost. This command reports an interval-enclosed base if it
passes, then exits 2: `--base-only` is intentionally insufficient for a ball
certificate. It is not a credible promise of an overnight full proof.

**There is no demonstrated end-to-end certificate at this multiplier.**
The update below implements a sufficient projected comparison and compact
radial subtraction. Its coarse tail policy is falsified before large assembly;
a sharper weighted reserve is still needed. Useful continuum residual
integration and all-m verification also remain. The dense reference is not
a GPU implementation of the continuum comparison.

## Obligation-2 update: implemented projected comparison

This specifies the projected alternative in hypotheses 3–5 of the single
theorem above. It applies to sharp bands and the supplied smooth partition.
Pole isotropy is reported, never silently imposed. Concavity in multiplier
entries gives \(F_\tau(\sum_b\phi_bV_b)\ge\sum_b\phi_bF_\tau(V_b)\);
concavity in tau validates cell endpoint minima. For smooth bands use
\(w=\sum_b\phi_b w_b\), separately in each physical component. No empirical
root-exponential estimate enters the proof.

Let F contain the base S, have angular cutoff J, and use n_f radial cells
aligned to all zone faces. P and E embed S and \(F\ominus S\) orthonormally.
Volume ratios and the Householder complement use enclosed rational square
roots. Hats below are specified operators supported in F. In particular
\(\widehat H,\widehat K\) are exact binary64 midpoint operators, with all
differences from physical operators charged to epsilon_H/K. Set
\(a_F=FaF,\ N_F=FNF,\ V_F=FVF,\ C_F=F(V+\tau)/(2a)F\), and
\[
 \widehat Z=\tfrac12(\widehat H a_F-a_F\widehat H)
 +a_FN_F\widehat H-\widehat H N_Fa_F+\widehat H^2
 +\operatorname{Herm}(V_F\widehat K).                         \tag{E25}
\]

**Explicit P0.** Choose q exact binary64 input columns Y in F and prove
\(YY^*\preceq I\) by a shifted Cholesky witness on \(Y^*Y\). Then
\(P_0=X^*YY^*X\preceq X^*X\), with projected column approximation
\(D_X=N_Fa_FY-C_FY\). Selection is untrusted: coercivity mode grows Y along
\(X_FEv\) for worst generalized comparison directions v, with two
orthogonalization passes; oracle mode maps residual-ranked Schur directions.
Both recheck contraction after scaling. The --p0-dir option saves actual
complex128 inputs in new files; JSON records shape, contraction and SHA-256.
There are q columns per selected m. The exact physical columns are X* applied
to these inputs, not rounded outputs assumed to be exact continuum functions.

Also retain three positive columns per represented l≥1:
\(\sqrt{\eta_l}a\zeta_l,\sqrt{bk^3}u_l^M,\sqrt{bk^3}u_l^N\), where
\[
 \eta_l=\frac{l(l+1)}{(2l+1)^2},\qquad
 \zeta_l(r)=\frac{(l+1,\sqrt{l(l+1)})^Tr^{l-1}}
                  {\sqrt{l+1}R^{l+1/2}},\qquad
 N_l-N_l^2=\eta_l\zeta_l\zeta_l^*.
\]
D concatenates their projections and D_X. Exact norms are power moments or
regular-Bessel products; Parseval gives omitted energy. Drop all remaining
positive columns without penalty.

**Finite metric and witness.** The conservative Gram is
\[
 \Gamma=E^*W_0^{-1}E\preceq
 \overline\Gamma=E^*F M_{\sum_b\phi_b/w_b}FE,\qquad
 G_e=\overline\Gamma^{-1}.                                  \tag{E26}
\]
Dropping the nonnegative constraint term in (E2), then scalar Jensen, proves
this inequality. Thus \(E G_e E^*\preceq W_0\). Using \(E^*WE\) instead
would not justify this extension. The inverse is enclosed by a multiplication
residual and \(\overline\Gamma\succeq w_{\max}^{-1}I\).

Put \(A=P^*QP,\ B_F=P^*QE,\ D_E=E^*D\), choose 0<s<1 and t>0, and prove
\[
 \begin{pmatrix}
 A&\sqrt{1+t}B_F\\
 \sqrt{1+t}B_F^*&G_e+E^*\widehat ZE+(1-s)D_ED_E^*-\kappa_0G_e
 \end{pmatrix}\succ0.                                      \tag{E27}
\]
Physical entry radii, products, embeddings and inverse errors contribute a
spectral error radius. The existing shifted Cholesky verifier proves midpoint
positivity beyond that radius. Eigensolvers only propose directions and
kappa_0. A separate augmented witness encloses the actual finite kappa_F.
A Rayleigh witness also gives an upper bound: the reported finite obstruction
can reject these chosen columns even when a lower witness is loose. It does
not reject every P0 or the physical multiplier.

**Compact angular and radial tails.** Approximate a and 1/a on each tau zone
by degree-p binomial polynomials. For exponent alpha=±1/2, midpoint c and
relative radius q<1, a uniform remainder is
\(c^\alpha|{\alpha\choose p+1}|q^{p+1}/(1-q)\).
Evaluate it outward and integrate polynomials with Arb. With
\(H_p=[N,a_p]\), \(\|a-a_p\|\le\epsilon_a\), the exact HS norm is
\[
 h_{p,l}^2=2l(l+1)\int_{0<s<r<R}
 r^{-2l-2}s^{2l}|a_p(s)-a_p(r)|^2\,ds\,dr .
\]
Split at every zone and r=s, using polynomial/logarithmic moments; the
origin-zone diagonal is zero. Polynomial jumps are permitted:
\(\|H-H_p\|\le2\epsilon_a\) handles them. With midpoint error e_l and
captured Frobenius lower bound c_l, use
\[
 \epsilon_H=\max\left(t_H(J),\max_{l\le J}
 [\sqrt{\overline h_{p,l}^{\,2}-\underline c_l^2}
                              +2\epsilon_a+e_l]\right).
\]
For K use
\[
 R_K^2=\overline{\mathcal K^2}
       -\sum_{l=1}^J(2l+1)\underline{\|F_lK_lF_l\|_F}^{\,2},
 \quad\epsilon_K=\sqrt{R_K^2/3}+e_K,\quad
 t_K=\sqrt{R_K^2/(2J+3)}.                                   \tag{E28}
\]
Every l≥1 has multiplicity at least three and K_0=0. The error e_K bounds
each retained midpoint block. These HS residuals cover **every** omitted
radial function, including arbitrarily high radial frequencies, and all
angular orders. No h² convergence assumption enters. Negative verified norm
remainders cause refusal rather than silent clipping.

Use z_comp from (E4) with H-hat. For |m|>J the base and retained columns
vanish, leaving
\[
 \kappa_{\rm tail}=1-[3A_a t_H+t_H^2+v_*t_K]/w_* .           \tag{E29}
\]
Sharp interfaces remain bounded multiplications: no multiplier is
differentiated and no surface term is discarded.

**Complete column tails.** For inputs Y in F use scaled Parseval Grams
\(e_T(Y)^2\ge\lambda_{\max}Y^*[FT^*TF-T_F^*T_F]Y\).
They cover omitted angular and radial directions simultaneously. First Gram
terms are F tau F for a; \(N_F-D_{\zeta,F}D_{\zeta,F}^*\) for N;
\(F\sum_b\phi_b|V_b|^2F\) for V or V*; and
\[
 \tfrac14 F[\textstyle\sum_b\phi_b|V_b|^2/\tau+V+V^*+\tau]F
\]
for \(C=(V+\tau)/(2a)\). For D_0 use \(F\sum_b\phi_bD_{0,b}^2F\).
Band-square terms are Jensen upper bounds for smooth bands. Aligned radial
cells make averages and angular matrices separable; 1/tau uses an exact
logarithmic primitive. Smooth angular moments use Arb integration on
[eta,1−eta], split at 1/2. The omitted strips cost at most
\(4\epsilon\eta\exp[-1/\eta+1/(1-\eta)]\) per raw cos(theta) moment.
This controls flat endpoints; see the
[acb.integral API](https://python-flint.readthedocs.io/en/latest/acb.html).

The projection and positive-square reserves are
\[
\begin{split}
 z_{\rm proj}&=[e_a(\widehat H)+2e_a(N_F\widehat H)
                    +2A_a e_N(\widehat H)+e_V(\widehat K)]/w_*,\\
 e_X&=e_a(Y)+e_N(a_FY)+e_C(Y),\\
 z_{\rm sq}&=(s^{-1}-1)(e_X^2+e_{\rm extra}^2)/w_* .         \tag{E30}
\end{split}
\]
Here e_extra² sums the other positive-column tails. Expand products before
projection, then apply Young's inequality to concatenated columns.
In particular the unprojected parts of NaY and aN H-hat cannot be dropped.

**Coupling.** Verify an inverse-factor candidate Z_A using
\(d_A\ge\|I-Z_AAZ_A^*\|<1\). An exact binary64
\(c\ge(1-d_A)^{-1/2}\) defines \(Y_A=PZ_A^*c\), with
\(A^{-1}\preceq c^2Z_A^*Z_A\). Bound \(\|(I-F)QY_A\|\) by
\[
\begin{split}
q_A={}&e_{D_0}(Y_A)+e_{\rm rad}(Y_A)\\
 &+\tfrac12[e_V(N_FY_A)+v_*e_N(Y_A)
       +e_N(V_F^*Y_A)+e_{V^*}(Y_A)\\
 &\qquad+e_V(\widehat K Y_A)+v_*\epsilon_K\|Y_A\|
       +\epsilon_K\|V_F^*Y_A\|+\mathcal K e_{V^*}(Y_A)],\\
 \delta&=q_A/\sqrt{w_*},\qquad
 z_{\rm coup}=(1+t^{-1})\delta^2.                            \tag{E31}
\end{split}
\]
Radiation-column tails are orthogonal across l and sector. Contract their
diagonal tail-energy matrix with \(D_{{\rm rad},F}^*Y_A\) to bound e_rad².
Empty bases, L<|m|≤J, have delta=0. There are as many coupling columns as
base degrees of freedom, independently of q.

The result is
\[
 \boxed{\Sigma_m\succeq\kappa_mW_{0,m},\quad
 \kappa_m=\min(1,\kappa_0)-z_{\rm comp}-z_{\rm proj}
                                  -z_{\rm sq}-z_{\rm coup}.} \tag{E32}
\]
(E27) gives a supported comparison in G_e; (E26) extends it to W_0.
The four reserves cover all discarded products and tails. Taking the minimum
over m=0,…,J and (E29) proves the full-complement statement. The --all-m
option aggregates it; positivity certifies obligation 2, **not** D_ball.
Stored assembly always refuses the continuum conclusion. The Arb path awaits
execution and independent numerical validation on the pod.

## Previous-round tests and budget (superseded multiplier)

All local commands used one numerical thread and a 175-second timeout.
The expanded arithmetic self-test passed in 0.93 seconds. The L=8, 16→32
smoke passed in 4.99 seconds (seed tau, backoff 2e-6): kappa_F is about
[0.7490447,0.7497955], and q=128 gives kappa_0≥0.5378881 **before tails**,
or 0.717 kappa_F. With q=24 or 64 the comparison is negative.

The fixed-fine-grid L=8 test with fitted tau, c0=.002 and backoff zero
completed in 75.22 seconds. These are arithmetic enclosures on stored finite
operators; the source-specific oracle remains float. Lower bounds below
are rounded downward.

| Base → fine | kappa_F interval, rounded outward | Oracle rank for 2× | kappa_0, q=64 | q=128 | q=192 | q=256 |
|---|---|---|---|---|---|---|
| 16 → 64 | [0.46135,0.46184] | 112 | −1.03693 | 0.27894 | 0.39739 | 0.39773 |
| 32 → 64 | [0.87637,0.87726] | 45 | −0.20693 | 0.39222 | 0.65356 | 0.79611 |

The first tested rank reaching half kappa_F was 128 and 192 respectively.
Oracle improvement therefore does **not** establish shrinking rank for
uniform coercivity. At the 32-cell base the verified q=128 upper bound is
0.392622, below half the verified kappa_F lower bound. At q=192 the reserve
budget is about 0.215; q=256 leaves about 0.357. A clustered case in a separate
test caused LAPACK subset solvers to reject; candidate generation now falls
back to a full decomposition. Acceptance still requires the same witnesses.

There is a stronger analytic obstruction. The chosen epsilon_H is at least
t_H(J), so this compact reserve necessarily spends at least
\[
 z_{\rm compulsory}=[3A_at_H(J)+t_H(J)^2]/w_* .              \tag{E33}
\]
This lower-bounds the **chosen reserve formula**, not the physical commutator.
If it exceeds one, (E32) cannot be positive even with perfect arithmetic,
arbitrary q and zero other errors. The analytic preflight checks this before
assembly. Arb runs stop in that case; --evaluate-failing-reserve overrides
the stop for auditing a nonpositive bound.

Directed-arithmetic preflights at 64 base/128 auxiliary radial cells give:

| Tau / backoff | J | Compulsory compact reserve (rounded down) |
|---|---|---|
| Seed / 2e-6 | 24 | 29.73098 |
| Fit .002 / 0 | 24 | 25.50490 |
| Fit .002 / 2e-6 | 24 | 25.48176 |
| Fit .002 / 2e-6 | 128 | 4.74255 |
| Fit .002 / 2e-6 | 4096 | 0.14803 |

The last row evaluates scalar formulas, not a J=4096 matrix. Even there the
other reserves are unpaid. Dense enlargement to that cutoff is impractical.
Increasing P0 rank or radial resolution alone cannot repair this policy.
The needed improvement is an enclosed **weighted negative-part bound on the
compact remainder**, retaining radial and polarization directions instead
of dividing a global norm by w_min. Smooth pole-isotropic bands can reduce
multiplication tails but do not themselves remove this commutator loss.

The revised *conditional* budget from the user's L24, 64→128 data is:

| Term | Planning value | Status |
|---|---|---|
| Base plus previous bookkeeping | 16.4746 | Interval base still needed |
| Exact Schur correction | 0.05 | Float estimate transferred between models |
| Tensor looseness f_w | 5.25 | User's backoff-zero finite measurement |
| Residual-specific oracle target | 2 | Not a proved q-column coercivity result |
| kappa / kappa_F | 0.5 | Desired, not achieved |
| Residual norm inflation | 1.02 | Allowance, not enclosed |
| Correction, f_w=5.25 | 0.54621 | 0.05 × 5.25 × 1.02² / 0.5 |
| Total, f_w=5.25 | **17.02081** | Conditional; margin to 20.8 is 3.77919 |
| Total, f_w=2 | **16.68268** | Conditional |

At kappa_F≈0.7–0.8 the requested kappa is 0.35–0.40. All four reserves must
fit below kappa_0 minus that target. These measurements, backoff 2e-6 and a
future smooth reoptimized multiplier are not one instance. The current
proved budget fails positivity; no certified total is available.


## Pod commands and cost

Run from the repository root, in a pod Python environment with NumPy, SciPy
and python-flint. Keep one numerical thread. Only the two owned files were
changed; zone_certify.py, schur_probe.py and enclosure_check.py were imported
read-only. The comparison is a dense **CPU reference**, even though the
separate finite-base certifier supports the GPU.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
ob2_lam=runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy
ob2_run="runs/$(date -u +%Y%m%dT%H%M%SZ)-obligation2"
mkdir "$ob2_run"
python -m pip install python-flint
python -B research/3d/continuum_certify.py --selftest
python -B research/3d/continuum_certify.py --selftest-arb
python -B research/3d/continuum_certify.py --selftest-arb --comparison --band-smooth .05
```

The arithmetic self-test takes about a second locally. Budget 1–5 minutes
for each unbenchmarked Arb cross-check. They exercise independent radial
Green/static formulas, angular conventions, static positive-column identity
and polynomial commutator norms. Passing cross-checks does not replace the
interval proof. First run the inexpensive finite smoke:

```sh
python -B research/3d/continuum_certify.py --comparison \
  --lmax 8 --nrad 16 --aux-nrad 32 --m 1 \
  --p0-rank 0 24 64 128 --lam "$ob2_lam" --backoff 2e-6 \
  > "$ob2_run/smoke.jsonl"
```

Measured local time: 4.99 seconds. Next run the **analytic preflight**:

```sh
python -B research/3d/continuum_certify.py --comparison --analytic-only \
  --lmax 24 --nrad 64 --aux-nrad 128 --aux-lmax 24 --source-lmax 32 \
  --lam "$ob2_lam" --backoff 2e-6 --tau-fit .002 \
  > "$ob2_run/preflight.jsonl"
```

This takes about 1–3 seconds, requires no dense matrices, and intentionally
exits 2. It currently proves the compact reserve cannot close. **Do not
launch a large Arb comparison to try to overcome that obstruction.**

The finite falsifiers remain useful. First, a smaller pod case:

```sh
python -B research/3d/continuum_certify.py --comparison \
  --lmax 24 --nrad 32 --aux-nrad 64 --source-lmax 32 --m 1 \
  --p0-rank 0 24 64 128 192 256 --p0-batch 16 \
  --lam "$ob2_lam" --backoff 0 --tau-fit .002 \
  --p0-dir "$ob2_run/p0-n32" > "$ob2_run/finite-n32-n64.jsonl"
```

Then hold the fine model fixed and test the requested base refinement:

```sh
python -B research/3d/continuum_certify.py --comparison --dry-plan \
  --lmax 24 --nrad 64 --aux-nrad 128 --source-lmax 32
python -B research/3d/continuum_certify.py --comparison \
  --lmax 24 --nrad 64 --aux-nrad 128 --base-ladder 32 64 \
  --source-lmax 32 --m 1 --p0-rank 0 24 64 128 192 256 --p0-batch 16 \
  --lam "$ob2_lam" --backoff 0 --tau-fit .002 \
  --p0-dir "$ob2_run/p0-fixed128" > "$ob2_run/finite-fixed128.jsonl"
```

Use a fresh output directory and repeat with backoff 2e-6 for the intended
paper instance. The first zero-backoff run is for comparison with tonight's
measurements. The fitter and selection algorithm need not reproduce
schur_probe's exact witness, so compare the reported tau, b and array hashes.

| Pod job, one CPU thread | Dense auxiliary dimension for m=1 | Suggested RAM | Predicted time |
|---|---|---|---|
| L24, 32→64, stored, one base | 4,608 | 32 GB | 10–40 minutes |
| L24, 64→128, stored, one base | 9,216 | 64 GB | 1–4 hours |
| L24, fixed fine128, bases32/64 | 9,216 | 64 GB | 2–8 hours |
| L24, 64→128, Arb, one m, forced audit | 9,216 | 128 GB | 8–36 hours, very uncertain |

These extrapolate the local dense tests; none is a target measurement.
The dry plan estimates about 46.6 GB for stored assembly and 73.8 GB for Arb.
Changing the batch size changes selected columns; all accepted witnesses are
rechecked. The new reference is not an efficient overnight all-m certifier.

For a **small audit** of the physical comparison path, after Arb self-tests:

```sh
python -B research/3d/continuum_certify.py --comparison --comparison-assembly arb \
  --evaluate-failing-reserve --lmax 2 --nrad 16 --aux-nrad 32 \
  --m 0 1 2 --p0-rank 0 4 --lam "$ob2_lam" --backoff 2e-6 \
  > "$ob2_run/arb-small-nonpositive.jsonl"
```

Budget 1–10 minutes, unbenchmarked. This is expected to report a nonpositive
bound. Do not interpret its exit 0 as a successful certificate: inspect
obligation2_certified and the separate reserve fields. Arb will be refused
if any arithmetic prerequisite, enclosure, or spectral witness fails.

For the future smooth pole-isotropic multiplier, pass its new --lam path,
the exact --band-smooth EPS used in optimization, and the corresponding
backoff. Repeat the preflight first. The same construction supports that
class, without extrapolating the observed pole-tail decay. Once a sharper
reserve passes, the target Arb command is:

```sh
python -B research/3d/continuum_certify.py --comparison --comparison-assembly arb \
  --lmax 24 --nrad 64 --aux-nrad 128 --source-lmax 32 \
  --m 1 --p0-rank 0 24 64 128 192 256 --p0-batch 16 \
  --lam "$ob2_lam" --backoff 2e-6 --tau-fit .002 \
  > "$ob2_run/arb-target.jsonl"
```

At the current witness it exits before assembly. Replace --m 1 by --all-m
only after selected blocks and the uniform m-tail pass. A base with L=128
requires F to include it; the L24 commands are falsifiers, not a proof for
the L128 base. The existing structured GPU finite-base run is independent;
its arithmetic success supplies neither these continuum reserves nor the
physical entry errors. Its --device gpu --dry-plan remains in zone_certify.

## Previous-round assessment (before the new multiplier tests)

**Verified locally:** directed analytic constants and the preflight
obstruction; stored-matrix Schur lower/upper witnesses; the P0 contraction
and finite comparison inequalities; nested subspaces; sharp/smooth finite
branches, m=0 and source-free blocks, an empty base at m>L, and witness-file
output. The smooth branch smoke took 1.87 seconds. The L=4, 64→128 check
completed in 32.15 seconds: kappa_F is in [0.99870,0.99971], q=64 gives
kappa_0≥0.7758654 before tails, and q=24 is insufficient. On the same L4
fine128 grid the oracle rank actually grows from 20 at base32 to 54 at
base64; such low angular cutoffs do not establish the L24 rank trend.

**Still float or unexecuted:** all stored physical quadrature, oracle ranks
and the planning budget are float; the Arb physical-assembly and full-tail
code has not run locally because python-flint is unavailable. No positive
continuum kappa or D_ball certificate has been produced. Obligation 2 has
a complete sufficient enclosure construction and a tested finite verifier,
but its **positive comparison is not finished**.

My confidence that the **implemented reserve at J≤128** closes with
kappa≥0.5 kappa_F on the present 64-cell-base witness is **0.00**: (E33)
rules it out. My prospective confidence after a sharper weighted compact
estimate and the smooth pole-isotropic reoptimization is **0.30**. That
number concerns future mathematical work, not an uncomputed certificate.
The weakest link is now explicitly the compact weighted reserve, followed
by the scaled coupling tails. The available scalar budget would be ample
if that comparison were proved; increasing the finite rank alone is not
a substitute.

## Compact-term round: a verified obstruction for the new multipliers

This section supersedes the previous-round conclusions and commands. Tests
use the new zo16/32/64/128 arrays at **zero backoff**, not the 16.49 array.
The supplied finite ladder, 14.936625, 15.177499, 15.245759 and approximately
15.268, remains evidence about those finite spaces. It does not control
simultaneously large angular and radial frequencies. The local obstruction
below survives arbitrary radial refinement of an L=24 model.

### Necessary continuum condition and its verified falsifier

At an interior point away from a radial or angular interface, freeze the
local orthonormal frame and write
\[
 Q_\infty(x,\xi)=D_0(x)-\operatorname{Herm}(\mathcal L(x)P_\xi),
 \qquad P_\xi={\xi\xi^T\over|\xi|^2},\qquad
 D_0=3\gamma I-\alpha\Lambda_1+\gamma\Lambda_2.                \tag{E34}
\]
Here beta=3 gamma follows exactly from k=2 pi and the stated rho0.
This is a **necessary**, not sufficient, positivity test. The full Newton
operator is the compression of the whole-space Fourier projection P_xi.
The remainder K is compact. These facts give a direct proof without a
pseudodifferential estimate: choose a smooth normalized bump eta, a fixed
complex polarization z, and packets
\[
 u_\epsilon(x)=\epsilon^{-3/2}\eta((x-x_0)/\epsilon)
           e^{i\xi_0\cdot(x-x_0)/\epsilon^2}z .              \tag{E35}
\]
Their supports eventually avoid every interface. Their Fourier directions
concentrate at xi0, so
\(\|Nu_\epsilon-P_{\xi_0}u_\epsilon\|\to0\).
The coefficients converge uniformly on the shrinking support to their
values at x0. The packets converge weakly to zero and hence
\(Ku_\epsilon\to0\). Consequently their Q Rayleigh quotients converge to
\(z^*Q_\infty(x_0,\xi_0)z/\|z\|^2\).

For any fixed finite base S, its projection of these packets tends to zero.
If A is positive, B maps weakly null packets into a finite-dimensional
space, so the Schur subtraction also tends to zero. Thus a negative value
in (E34) disproves even Sigma >= 0 on the full complement. It disproves
Sigma >= kappa W0 for every kappa>0 and every uniformly positive W0. Any
fixed finite-rank P0 vanishes on the same sequence. Changing a proof weight
or treating a larger finite part of Z exactly cannot alter this conclusion.
This is a failure of these multipliers as full-ball dual witnesses; it does
not invalidate their finite certificates or show that a ball bound below
20.8 is impossible with a different multiplier.

The code searches a small set of rational directions in each coordinate
plane, at band midpoints and radial-zone midpoints. Floating eigenvectors
only propose witnesses. Each proposed binary64 polarization is then an
**exact rational vector**, and its Rayleigh quotient is enclosed using
160-bit directed rational arithmetic. No Green quadrature, Bessel function,
LAPACK eigenvalue, or fitted tau is used to prove negativity. Smooth-band
partition values are enclosed by rational exponential bounds. A successful
negative test is a continuum proof; an unsuccessful search proves no
positivity statement.

For sharp four-band zo16/32/64/128, all witnesses below are in zero-based
radial zone 15, band 1, at r/R=31/32 and theta/pi=3/8. Direction coordinates
are (r,theta,phi). The displayed upper endpoints are rounded upward; full
exact endpoints, multiplier hashes, polarizations and sparse linear cuts
are in [the audit records](../runs/20261108-ob2-symbol-audit/manifest.json).

| Multiplier | Direction xi | Verified local Rayleigh upper bound |
|---|---|---:|
| zo16 | (9,0,10) | -0.0063490249598990 |
| zo32 | (12,0,13) | -0.0041957908104714 |
| zo64 | (13,0,14) | -0.0036687390356055 |
| zo128 | (14,0,15) | -0.0035377943258408 |
| Reoptimized smooth EPS=.1, untied, 16 cells | (9,0,10) | -0.0064295468214687 |
| Reoptimized smooth EPS=.1, whole end bands tied, 16 cells | (5,0,6) | -0.0161707266707074 |

The two smooth arrays are the actual `e0.1-poff/lam.npy` and
`e0.1-pon/lam.npy` under `runs/20261108T002359Z-x3d-polar-e0.1`.
Their counterexample lies on an interior plateau, not at a pole or a ramp.
For the sharp zo32 coefficients, applying EPS=.1 without reoptimization
leaves this local witness unchanged. Backoff 2e-6 with the fixed scale
1.9209 changes its upper bound only to -0.0041919490104714.

The subsequently available nonuniform cap multipliers also fail. The
checker now accepts `--band-edges-deg` in **symbol-probe mode only**;
nonuniform physical comparison assembly is not implemented and is refused.
With edges 0,cap,45,90,135,180-cap,180 degrees, the 10-degree cap tests
(EPS=.04) give local upper bounds -0.0599902 untied and -0.0647523 tied;
the 5-degree tests (EPS=.02) give -0.2308020 and -0.1636700. These witnesses
lie at the midpoint of the north cap, away from its pole and its ramp.
Tying theta-theta to phi-phi removes the pole-tail problem but does not
impose the radial/tangential principal-symbol inequality.

There is also a separate falsifier of option (c). For component j, F_tau,j>=0
requires
\[
 [\tau-(2d_j-\lambda_{1j})]^2+(b-\lambda_{2j})^2
                  \le4d_j(d_j-\lambda_{1j}).                \tag{E36}
\]
At each radial knot, all adjacent-zone/band/component disks must intersect
at the same (tau,b). Verified disjoint disks rule out **any** scalar radial
tau, for **any** b, even before a positive c0 is requested. The zo32 test
has separation in [0.05629119594554715,0.05629119594554716]; zo16, zo64,
and zo128 also fail. This is stronger than failure of a particular fitter.
For these arrays there is no admissible positive F_tau tensor weight for
which to quote kappa_F or a relative compact reserve.

### A sharper commutator estimate, implemented for future feasible arrays

Option (b) does yield a useful algebraic improvement. Set T=N-N^2. Direct
expansion, without differentiating the multiplier or introducing interface
surface terms, gives
\[
 \boxed{J_a=\tfrac12[N,[N,\tau]]+\tfrac12[a,[a,T]].}          \tag{E37}
\]
The implementation retains this cancellation instead of estimating each
term through the global norm of [N,a]. Let
\[
 D_\tau=\mathop{\rm ess\,sup}_{0<r<R}r|\tau'(r)|,
 \quad M_R=R\|a'\|_\infty,
 \quad p_l=l+\tfrac12,\quad \nu_l=l(l+1).
\]
For uniform tau zones with knots tau_j,
\(D_\tau=\max_j(j+1)|\tau_{j+1}-\tau_j|\) and
\(M_R\le\max_j n_z|\tau_{j+1}-\tau_j|/(2\sqrt{\min(\tau_j,\tau_{j+1})})\).
Continuity of tau suffices; derivative jumps at its knots are allowed.

Under the unitary change to logarithmic radius, f(r) -> r^(3/2) f(r),
the noncontact static kernel for x>y is
\(e^{-p_l(x-y)}uv^T/(2l+1)\), with
\(u=(l,-\sqrt{\nu_l})\), \(v=(l+1,\sqrt{\nu_l})\).
These vectors are orthogonal and their norm product divided by 2l+1 is
sqrt(nu_l). The scalar contact term commutes with tau. Thus [N,tau] has an
off-diagonal Volterra form in the u,v frame. Young's convolution bound and
\(|\tau(e^x)-\tau(e^y)|\le D_\tau|x-y|\) give
\[
 \|[N_l,\tau]\|\le{D_\tau\sqrt{\nu_l}\over p_l^2}.
\]
Since 0<=N<=I, \(\|[N,A]\|\le\|A\|\), by centering N at I/2.
The first term in (E37) therefore costs half this amount.

For the second term, T_l=eta_l |zeta_l><zeta_l|, with eta_l<=1/4 and zeta_l
as in the earlier derivation. Subtract a(R) inside the double commutator.
For b_r=a(r)-a(R), |b_r|<=M_R(1-r/R), and the radial probability density of
zeta_l is (2l+1)x^(2l) dx on [0,1]. Its second and fourth moments give
\[
 \|J_{a,l}\|\le j_l:={D_\tau\sqrt{l(l+1)}\over2(l+1/2)^2}
 +{M_R^2\over4}\left[
 \sqrt{{24\over(2l+2)(2l+3)(2l+4)(2l+5)}}
       +{2\over(2l+2)(2l+3)}\right].                       \tag{E38}
\]
The l=0 and M-polarization blocks vanish. Both terms decrease for l>=1,
so j_(J+1) encloses every omitted angular order, uniformly in m and all
radial functions. This proves **O(J^-1)** for this unweighted J_a tail;
the boundary term is O(J^-2). It makes no claim that all of Z decays at the
same rate after band multiplication. `structured_commutator_tail` evaluates
these constants upward without libm or special-function assumptions.

This bound is connected to the existing comparison, not merely printed.
Let epsilon_H,r bound retained-order radial projection errors, and h_hat
bound the retained H norm. Since a and N preserve angular order, replace
the commutator part of the old compact reserve by
\[
 e_J=\max\{3A_a\epsilon_{H,r}+(2\widehat h+\epsilon_{H,r})\epsilon_{H,r},
          \min(j_{J+1},3A_at_H+t_H^2)\},
 \qquad z_{\rm comp}={e_J+v_*\epsilon_K\over w_*}.           \tag{E39}
\]
The projection, square and coupling reserves remain required. The uniform
|m|>J check uses min(j_(J+1),3 A_a t_H+t_H^2) in place of the old commutator
term in (E29). The preflight now reports both the previous and new angular
policies. The existing analytic K residual and retained radial enclosure
are unchanged; no unproved high-l Green asymptotic has been substituted.
The full Arb branch of (E39) has not been run locally.

This addresses (b) with a proved smaller tail policy. For (a), treating Z
exactly to any finite cutoff still leaves the negative symbol (E34), since
K and J_a vanish on (E35). For (c), (E36) rules out the proposed radial-tau
repair. For (d), the actual smooth and cap reoptimizations above also fail
(E34). A new optimization must constrain the principal part before the
weighted compact estimate becomes the limiting task again.

### Finite smoke, requested reserves, and the next optimization constraint

The finite falsifier uses the advertised L=8, nrad=16 **base parameters**,
then probes only l=m,...,J with m=J-8. Its 16 radial cells are deliberately
concentrated in the offending outer zone [15R/16,R], not spread over the
whole ball. This defines a valid 432-dimensional trial subspace. At both
cutoffs m>L, so it is already orthogonal to the base. The finite Green and
angular integrations remain float; only subsequent stored-matrix arithmetic
is enclosed. Entries in the next table are float Rayleigh values, not
physical spectral enclosures. Negativity of the continuum comes separately
from (E34), not from trusting these quadratures.

| Array | J=64, m=56 | J=128, m=120 | Admissible full weighted Z reserve at J=64 / J=128 |
|---|---:|---:|---|
| zo16 | -0.000653204 | -0.002572578 | unavailable / unavailable |
| zo32 | +0.000802213 | -0.000758717 | unavailable / unavailable |
| zo64 | +0.001158468 | -0.000315156 | unavailable / unavailable |
| zo128 | +0.001246920 | -0.000205031 | unavailable / unavailable |

For zo32 the stored arithmetic intervals are
[0.0008022127793,0.0008022128094] and
[-0.0007587174160,-0.0007587173863], rounded outward. Doubling both radial
quadrature and angular quadrature changes the candidate Rayleigh values by
less than 3e-15. This is a useful stability check, **not** an interval
quadrature proof. Increasing J at fixed radial resolution is not a
convergence test: the oscillatory radial scale also shrinks.

Each two-cutoff smoke takes about 0.4 seconds of driver time for sharp
bands, 0.6 seconds for uniform smooth bands and 0.85 seconds for cap bands,
plus interpreter/import time.
The refined-quadrature case takes about 0.8 seconds. All were run serially,
on one numerical thread, with per-process timeouts under 30 seconds.
The self-test also passes, including exact rational linear-cut evaluation,
nonuniform smooth partitions, the double-commutator identity, its constant-tau
zero case and monotone analytic bounds. The old feasible-witness finite
comparison still runs; absence of a negative symbol is never labeled a
positive continuum certificate.

The updated budget has no admissible continuum correction for these arrays.
A base near 15.27 leaves about 5.53 before 20.8 and 2.73 before 18, but these
are **planning margins only**. Adding a small compact/residual correction to
that base does not give a bound while Q has a negative principal symbol.
The requested reserve below 0.3 kappa_F is therefore not reported as zero,
infinity, or a successful estimate: the driver writes JSON null and exits 2.

For a fixed polarization z and direction, (E34) supplies a linear necessary
constraint for the optimizer. Put t_j=conj(z_j)(P_xi z)_j, n=z*z. Then
\[
 3\gamma+\sum_j
 {(-\alpha|z_j|^2-\Re t_j)\lambda_{1j}
       +(\gamma|z_j|^2-\Im t_j)\lambda_{2j}\over n}\ge0 .   \tag{E40}
\]
The emitted `linear_cut` contains exact rational coefficients for plateau
witnesses, not rounded display values. For smooth overlapping ramps it emits
coefficient intervals; robust incorporation must account for those radii.
For zo32 the four nonzero flattened indices are 63, 255, 95 and 287.
Their approximate coefficients are 0.0823178660, 0.0120528913,
-0.2905298464 and -0.0119528914, with constant 3 gamma. Use the exact JSON
fractions to enforce this cut. A loop that proposes a multiplier, screens
its local symbol, and adds violated cuts is cheap; a finite set of cuts is
still not a proof of nonnegativity for every direction. No optimizer files
have been edited in this round.

### Current commands and closing status

These falsifiers need NumPy and SciPy, not python-flint. Run them before any
large finite comparison or interval Green assembly. Exit 2 is expected for
all the new arrays tested here.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
python -B research/3d/continuum_certify.py --selftest
python -B research/3d/continuum_certify.py --symbol-probe --symbol-finite \
  --lmax 8 --nrad 16 --symbol-cutoffs 64 128 \
  --lam runs/20261108-H100-zo32-gpu/lam.npy --backoff 0
python -B research/3d/continuum_certify.py --symbol-probe --symbol-finite \
  --lmax 8 --nrad 16 --symbol-cutoffs 64 128 --symbol-quad 64 \
  --lam runs/20261108-H100-zo64-gpu/lam.npy --backoff 0
python -B research/3d/continuum_certify.py --symbol-probe --symbol-finite \
  --lmax 8 --nrad 16 --band-smooth .1 \
  --lam runs/20261108T002359Z-x3d-polar-e0.1/e0.1-pon/lam.npy
python -B research/3d/continuum_certify.py --symbol-probe --symbol-finite \
  --lmax 8 --nrad 16 --band-smooth .04 \
  --band-edges-deg 0 10 45 90 135 170 180 \
  --lam runs/20261108T003157Z-x3d-cap10/c10-e0.04-pon/lam.npy
```

Budget 1-3 seconds and under 0.2 GB per command on a pod CPU, including
imports; these are small reference jobs. Save stdout in new files to retain
the exact witness and hashes. For a newly reoptimized multiplier, use the
same symbol command first with its actual band edges and smoothing. A
subsequent `--comparison` automatically runs the symbol gate. The 64/128
radial-cell large comparisons from the previous round are not useful for
repairing the verified obstruction; no new large pod run is recommended
for these exact arrays. Nonuniform comparisons require further assembly
work beyond the supported symbol probe.

**Verified:** the negative continuum Rayleigh witnesses for all arrays
listed above, the independent scalar-tau disk obstructions, the exact
optimizer cuts on band plateaus, and the analytic commutator bound (E38).
Stored finite Rayleigh arithmetic is enclosed. The code refuses a positive
continuum comparison immediately when the local symbol fails.

**Still float or unexecuted:** physical Green/angular entries in the finite
smokes, candidate eigensolves and timing extrapolations; the Arb physical
comparison branch with (E39); a useful full weighted compact reserve and the
other outstanding continuum obligations. The negative local-symbol proof
needs none of those unexecuted pieces. A new full-ball certificate has not
been produced.

**Confidence that obligation 2 closes for these exact new multipliers,
including the 64-cell-base instance: 0.00.** The verified negative principal
part rules it out, independently of the cutoff and finite rank. This is not
a probability estimate about a future multiplier reoptimized with (E40),
or about whether a different certificate can beat 20.8 or 18.

## Overnight E34 round: radial interfaces survive the high-frequency limit

This section is the current assessment. It uses the smooth ten-band class
with EPS=.04, edges 0,10,30,50,70,90,110,130,150,170,180 degrees, tied
theta/phi cap entries, and the exact E34 lift floor 1e-6. The new tests
verify that floor independently with rational arithmetic using the saved
symbol-aux.npy files. They do not reuse the obsolete negative E34 witnesses.

### E36 is a proof-method restriction; the replacement weight needs interface control

E36 tests the existence of a **single radial scalar tau and a single constant
b**. Its failure rules out that sufficient comparison construction. It is
not a necessary-condition cut for continuum positivity, and must not be
added to zone_opt as if it were one. In particular, separate E34 site lifts
are allowed to use different tau and b. The checker now separates these
outcomes: a symbol-only probe with no negative symbol exits successfully
even when the shared-radial-tau method fails. That success means no
obstruction found by the symbol probe, not a ball certificate.

The first replacement to try is still **scalar**, but spatial:
tau=tau(r,theta)>0 and b=b(r,theta). Set a=sqrt(tau), V=Lambda+i b and use
the same pointwise F_tau and X. Without assuming b constant, the exact
identity is
\[
 Q=F_\tau+X^*X+a(N-N^2)a+Z_{\rm var},\qquad
 Z_{\rm var}=J_a-\frac{i}{2}[N,b]+\operatorname{Herm}(\Lambda K).
                                                               \tag{E41}
\]
The identity (E37) for J_a remains valid. If a and b are globally Lipschitz
on the closed ball, their scalar commutators with N are compact. Indeed,
the off-diagonal kernel is a difference of the scalar times a kernel of
order |x-y|^-3. Lipschitz continuity lowers this to |x-y|^-2; removing a
diagonal strip of width eta leaves an HS kernel, and the removed strip has
Schur norm O(eta). The contact term commutes with scalars. Equation (E41)
therefore supplies a valid compact-remainder route. It retains all of
Herm(Lambda K): one cannot discard a variable-b radiation product as though
b commuted with the Green operator.

A concrete sufficient construction is to select one (tau,b) at each
**band and radial knot**, feasible in the three component LMIs on **both**
neighboring radial zones. Interpolate the knot values linearly in radius
and with the same smooth angular partition as lambda. The lifted 2x2
matrices are affine in lambda,tau,b, so their positivity is preserved by
these convex interpolations. Require a common angular-independent witness
on the innermost radial zone to make a,b regular at the origin. This yields
a continuous scalar witness with computable Lipschitz constants; it does
not require an anisotropic tensor tau.

There are two cautions.

* Independent **zone-local** tau or b generally jumps at a radial interface.
  Its commutator with N is then noncompact. Keep that interface operator in
  the noncompact reference and prove its coercivity; do not put it in a
  remainder assumed to vanish as J grows.
* A genuine tensor a has principal commutator [P_xi,a], which is generally
  nonzero even when a is constant. Substituting it in the scalar argument
  does not produce a compact J_a. Smooth **band-dependent scalar** witnesses
  avoid this particular problem, but radial jumps and the origin still
  require treatment.

The common-knot construction is sufficient, not necessary. A preliminary
float fit for the n64 cap array has worst common-knot F about -0.0089353
at band 1/interface 15. Adding a uniform Q shift of 5e-5 still leaves it
negative. This fit is **not** a proof of infeasibility or an optimizer cut.
It shows why merely replacing one radial tau by interpolated site witnesses
is not yet a successful comparison. The verified obstruction below is
different and considerably smaller.

### A new necessary condition: the planar radial-interface operator

Freeze an interior radial interface r=r_j at a point on an angular plateau.
Use normal coordinate z, pointing toward larger r, and tangential Fourier
frequency of length one in either the theta or phi direction. In the
normal/tangential two-component space, the full-space Newton operator has
fiber symbol
\[
 \widehat N(s)=\frac1{1+s^2}
       \begin{pmatrix}s^2&s\\s&1\end{pmatrix}.
\]
Its normal-coordinate kernels are
\[
 N_{nn}=I-\tfrac12e^{-|z-z'|},\quad
 N_{tt}=\tfrac12e^{-|z-z'|},\quad
 N_{nt}=N_{tn}=\tfrac i2\operatorname{sgn}(z-z')e^{-|z-z'|}.
\]
These formulas include the contact term.

For rational p>0 and h_+,h_-, take the normalized half-line functions
\[
 f_+(z)=\sqrt{2p}\,e^{(-p+i h_+)z}\,1_{z>0},\qquad
 f_-(z)=\sqrt{2p}\,e^{( p+i h_-)z}\,1_{z<0}.
\]
Use each for both normal and tangential polarization. They form an
orthonormal four-dimensional trial space, ordered (+n,+t,-n,-t).
Its exact compression is
\[
 N_I=
 \begin{pmatrix}
 \mathcal B(p,h_+)&c\begin{pmatrix}-1&i\\i&1\end{pmatrix}\\
 \overline c\begin{pmatrix}-1&-i\\-i&1\end{pmatrix}&\mathcal B(p,h_-)
 \end{pmatrix},
\quad
 \mathcal B(p,h)=
 \begin{pmatrix}1-A_h&B_h\\B_h&A_h\end{pmatrix},
\quad
 A_h=\frac{1+p}{(1+p)^2+h^2},\quad B_h=\frac h{(1+p)^2+h^2},
\]
\[
 c=\frac p{(1+p+i h_+)(1+p+i h_-)}.
\]
Every real and imaginary entry is rational. For the worst simple witness,
p=1/20 and h_+=h_-=1, the diagonal block is
[[421,400],[400,420]]/841 and c=(820-16800i)/707281.

Put the two adjacent zones' diagonal multiplier entries in the same order,
Lambda_I=diag(lambda1-i lambda2), and D_I=diag(3 gamma-alpha lambda1+gamma
lambda2). A **necessary condition for full-ball positivity** is
\[
 \boxed{Q_I=D_I-\operatorname{Herm}(\Lambda_I N_I)\succeq0}
 \quad\hbox{for every such interface trial space}.             \tag{E42}
\]
There is no dynamic Green term in this necessary limit.

Here is a direct localization proof, including the interface. First
multiply the half-line profiles by a large tangential window modulated at
the chosen unit frequency. Let the window grow: its tangential Fourier
measure concentrates at that frequency, and boundedness of the Newton
projection gives the displayed fiber quadratic form. Truncate the normal
and tangential profiles at a sufficiently large finite distance, changing
the quadratic form arbitrarily little. Now dilate this fixed compactly
supported field about the physical interface point by a factor delta->0.
The Newton projection is translation/dilation invariant; the curved
interface converges to its tangent plane, and the bounded multiplier
converges almost everywhere to its two frozen side values. The local frame
also freezes. Dominated convergence for multiplication and boundedness of
N give the planar quadratic form as the limit. The localized fields are
weakly null, so K and every fixed finite-rank operator vanish on them.
Their projections onto any finite base vanish as well, as does the Schur
subtraction when A>0.

Thus a **strictly negative** Rayleigh value of Q_I disproves Sigma>=0 on
the continuum complement, independently of the finite base, angular cutoff,
tau, or P0. It is not merely a failure to bound a compact tail. It also
explains why ignoring a radial jump of the proof weight is invalid.

A positive minimum in this finite trial search proves nothing about other
normal profiles, tangential orientations or linear combinations of
exponential rates. E42 is a family of necessary tests, not an established
finite characterization of full interface coercivity. In particular, the
failure of the saved arrays does **not** rule out the entire smooth-cap
multiplier class: lambda=0, for example, gives Q=3 gamma I and satisfies E34.

### Exact results and optimizer cuts

The scan evaluates 243,000 small candidate matrices for the ten-band,
16-zone layout, using ten rational decay rates, nine signed normal
frequencies on each side, and two coordinate tangents. Float eigensolves
only select candidate vectors. Each candidate vector's binary64 coordinates
are then interpreted as exact rationals. Its normalized Rayleigh quotient,
including chi=10+.01i exactly, is replayed with Fraction arithmetic.
No numerical Green integration, large-order asymptotic or interval library
is needed for these negative witnesses.

All the following saved auxiliaries pass the exact E34 lift at 1e-6.
Upper endpoints in the last column are rounded upward.

| Saved cap multiplier | Supplied finite certificate | Verified interface Rayleigh upper bound |
|---|---:|---:|
| n16, L24 | 12.650231 | -0.0000404631034067266 |
| n32, L24 | 12.870314 | -0.0000362404253277961 |
| n64, L24 | 12.936678 | -0.0000345844651774660 |
| n128, L24 | 12.954397 | -0.0000341178567845620 |
| n32, L48 | 13.054900 | -0.0000413490616422694 |

For n16/32/64/128 the worst listed witness is at radial interface 15
(r=15R/16), band 1 (10-30 degrees, midpoint theta=20 degrees), with the
r/phi components. The L48 witness is at band 0 with r/theta components.
All these points are strictly inside smooth-band plateaus, away from poles
and angular ramps. The L64 n32 multiplier was not present locally during
this audit and is not included in the table.

Two additional diagnostics distinguish a class obstruction from these
specific failures. The sharp four-band E34 n64 array has no negative witness
in this interface family (smallest tested Rayleigh value about 7.30e-5).
The 24-equal-band, EPS=.03, tied-cap n16 array does fail, with a verified
interface Rayleigh upper bound -0.0001254690479897. Increasing the number of
bands does not automatically remove the radial-interface problem.

For n64 there are four negative site/component witnesses: the r/phi pair
in band 1, both tied r/tangential pairs in band 0, and the r/phi pair in band
3, all at interface 15. The full rational records are in
[caps-n64-cuts.json](../runs/20261108-ob2-e34-interface/caps-n64-cuts.json).
The combined
[caps-family-cuts.json](../runs/20261108-ob2-e34-interface/caps-family-cuts.json)
contains 19 valid necessary cuts from the five tested cap arrays.
Each cut remains necessary for future multipliers with the same geometry;
its generating multiplier hash is provenance, not a restriction to that
array.

For a fixed exact trial vector x, put n=x*x and t_j=conj(x_j)(N_I x)_j.
The exported inequality is
\[
 3\gamma+\sum_{j=1}^4
 \frac{(-\alpha|x_j|^2-\Re t_j)\lambda_{1j}
             +(\gamma|x_j|^2-\Im t_j)\lambda_{2j}}{n}\ge0 .
                                                               \tag{E43}
\]
These are affine cuts with eight scalar entries each. The loader rebuilds
their coefficients from the trial profiles and vector; it rejects a file
whose claimed coefficients do not match. For the n64 worst witness, the
flattened indices are 62,63,94,95,542,543,574,575 in the 960-entry layout.
Their approximate coefficients are respectively
0.04358164636, 0.03095286115, -0.15555723383, -0.10466624659,
0.001066076368, 0.004396166972, -0.007678535086, 0.002316291646.
Use the file's exact fractions, not these rounded displays.

The coefficient sum on the lambda2 half is exactly gamma. Therefore the
usual **absolute** anchor shift lambda2+=s/gamma adds exactly s to every
normalized interface cut. The n64 witness requires at least
s=0.0000345844651774660 to remove this particular negative direction.
That is a necessary lower bound on such a repair, not a sufficient backoff
for the continuum. Requiring cut value >1e-6 is an optional margin for
optimization, stronger than the necessary zero-floor condition.

The existing zone_opt has no generic cut-file argument. The new
[zone_opt_with_interface_cuts.py](../research/3d/zone_opt_with_interface_cuts.py)
adapter imports it read-only, adds the linear-cut log barrier, gradient,
Hessian, barrier degree and restoration deficit, and checks all exported
cuts exactly at the final point. It accepts multiple cut files and deduplicates
identical affine rows. Geometry and susceptibility must match, and output
directories must be new. It also saves the cut-file and source hashes and
the final exact cut check in interface-cuts-provenance.json.
zone_opt.py, zone_certify.py, schur_probe.py and enclosure_check.py are unchanged.

Local validation included an independent numerical Fourier-integral check
of all 16 entries of N_I (discrepancy below 9e-16), exact coefficient replay,
tampered-file refusal, and finite-difference checks of the adapter's gradient
and Hessian. The Fourier integral is a cross-check; the proof uses the
rational analytic formula. A two-iteration L8/nrad16 optimizer smoke took
1.33 seconds of optimizer time on one thread. Both the original E34 lift
and all four supplied interface cuts pass the exact final checks; their
smallest cut value is about 1.10000045e-6. This run intentionally stopped
at the iteration limit during initialization. It is an integration test,
not a converged optimization, a comparison bound, or evidence for its
low-order objective as a ball bound.

A fresh full interface scan of that L8 smoke iterate finds no negative
witness in the tested family (smallest tested Rayleigh value about
7.67e-7). This is a passed finite falsifier after the small repair, not a
verified lower bound for the complete interface operator. It does not
change the negative results for the original saved arrays.

### Reserve and budget status

There is no admissible positive continuum kappa for the five exact arrays
in the table, hence no successful full weighted compact reserve to report
at J=64, J=128 or any other fixed cutoff. The interface contribution survives
the limit, so increasing J cannot make it a compact tail. The driver reports
null reserves and exits 2 on a verified negative interface witness.

The n64 finite base leaves planning headroom 20.8-12.936678=7.863322
(and 18-12.936678=5.063322). None of this is a certified continuum correction
budget until the multiplier is feasible. The interface loss is an absolute
operator Rayleigh value, not an additive loss in D and not a value in units
of kappa_F. No conversion between those quantities is asserted.

After reoptimization, the next comparison must either construct the
continuous scalar witnesses for (E41), or retain the jump/interface operators
as a noncompact reference and prove a lower bound for that reference.
The latter route needs all interface normal profiles, plus the inner-origin
behavior if its scalar witnesses are not angularly constant. Only then can
the remaining compact action be retained through J and its tail budgeted
against 0.3 kappa_F. This round does not claim that missing coercivity proof.

### Morning commands, costs, and closing assessment

Use a fresh run directory. The first commands need only NumPy and SciPy;
neither Arb nor mpmath is needed for the necessary-condition proof.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
ob2_cuts=runs/20261108-ob2-e34-interface/caps-family-cuts.json
ob2_next="runs/$(date -u +%Y%m%dT%H%M%SZ)-interface-caps-n64"
python -B research/3d/continuum_certify.py --selftest
python -B research/3d/zone_opt_with_interface_cuts.py \
  --interface-cuts "$ob2_cuts" --interface-selftest
python -B research/3d/continuum_certify.py --interface-probe \
  --lmax 8 --nrad 16 --band-smooth .04 \
  --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180 \
  --lam runs/20261108-H100-e34-caps-n64/lam.npy
~~~

The last command intentionally exits 2: it reproduces the verified
obstruction. Do not put it in a shell chain that silently skips the intended
next repair job. Then inspect the GPU plan and reoptimize with the cuts:

~~~sh
python -B research/3d/zone_opt_with_interface_cuts.py \
  --interface-cuts "$ob2_cuts" --interface-margin 1e-6 \
  --device gpu --dry-plan --lmax 24 --nrad 64 --rzones 16 \
  --source-lmax 64 --band-smooth .04 --pole-iso \
  --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180
python -B research/3d/zone_opt_with_interface_cuts.py \
  --interface-cuts "$ob2_cuts" --interface-margin 1e-6 \
  --device gpu --lmax 24 --nrad 64 --rzones 16 --source-lmax 64 \
  --band-smooth .04 --pole-iso --symbol-margin 1e-6 \
  --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180 \
  --warm-from runs/20261108-H100-e34-caps-n64/lam.npy \
  --run-dir "$ob2_next" --backoff
python -B research/3d/continuum_certify.py --interface-probe \
  --lmax 8 --nrad 16 --band-smooth .04 \
  --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180 \
  --lam "$ob2_next/lam.npy" --interface-cuts-out "$ob2_next/new-interface-cuts.json"
~~~

Inspect the reoptimization's convergence status and exact cut check.
If the new scan finds further negative directions, append its cut file to
the adapter's --interface-cuts list and reoptimize into another new directory.
A scan with no negative direction is only a passed finite falsifier.
After it passes, check the finite certificate with the same geometry:

~~~sh
mkdir "$ob2_next/finite-cert"
RUN_DIR="$ob2_next/finite-cert" python -B research/3d/zone_certify.py \
  --device gpu --stream --screen --lmax 24 --nrad 64 --rzones 16 \
  --weights diag --source-lmax 64 --band-smooth .04 \
  --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180 \
  --lam "$ob2_next/lam.npy"
~~~

| Job | Predicted time | Memory / evidence |
|---|---|---|
| Arithmetic and adapter self-tests | 1-3 seconds each | one CPU thread, small matrices |
| Exact interface audit and cut export | 1-3 seconds including imports | about 0.7 seconds measured driver time, four-dimensional trials |
| H100 reoptimization, L24/n64, 19 cuts | 2-6 minutes per cut round | about 12 GB device plan; original E34-only solve took 113.54 seconds |
| H100 finite certificate, L24/n64 | 1-5 minutes | estimate; does not enclose continuum tails |
| Optional H100 L24/n128 repeat | 5-15 minutes per cut round | about 21 GB device plan; original E34-only solve took 303.37 seconds |
| Optional H100 L48/n32 repeat | 3-10 minutes per cut round | about 12 GB plan; original solve took 156.59 seconds |

GPU times with the adapter are predictions, not local measurements. The
adapter is a dense reference implementation; native GPU paths are inherited
from zone_opt and have not been exercised locally in this round. Do not
launch large Arb comparison assemblies for the currently rejected arrays:
interval arithmetic cannot restore their positivity.

**Verified:** all five saved cap E34 lifts; the negative interface Rayleigh
values and exact affine cuts; the cut loader's analytic reconstruction;
and the final E34/cut checks of the small optimizer smoke. The continuum
obstruction follows from the localization proof and does not depend on
floating Green quadrature.

**Float or unfinished:** candidate eigensolves, optimizer derivatives and
objectives, the common-knot fit, timing estimates, complete interface
coercivity, and a useful compact reserve. Neither kappa>=0.5 kappa_F nor a
ball upper bound has been certified for the new class.

**Confidence:** 0.00 that obligation 2 closes for the five exact saved
multipliers tested here, because a necessary condition is violated.
Prospectively, after reoptimization and a proof controlling interfaces,
my confidence in a full chain below 20.8 is **0.35**, and below 18 is **0.25**.
Those are judgments about further work, not probabilities attached to the
verified negative witnesses. The present mathematical bottleneck is the
noncompact radial-interface comparison, before compact-tail sharpness.

## Iterated interface cuts: repair follow-up, 2026-11-08

This section supersedes the preceding one-shot repair instructions. The
CPU-pod repair with 19 cuts converged at D_float=12.650479516687426 and
certified its stored finite model at 12.650484054127055. All 19 old cuts and
the E34 lift pass exact replay. Nevertheless, the next separation scan finds
three additional negative site/plane witnesses; the worst has rational
Rayleigh upper bound -1.9563661172074852e-5. Its location is band 0, interface
15, r/theta, with p=1/20 and h_plus=h_minus=-1. Thus the repaired array still
violates the necessary continuum condition (E42). A small finite objective
cost is encouraging evidence about repair cost, not a coercivity proof.

### Driver and acceptance semantics

[interface_cut_loop.py](../research/3d/interface_cut_loop.py) implements the
loop using the unchanged zone_opt, zone_certify, interface_cuts, and cut
adapter. The only change to continuum_certify in this round is polar-edge
argument normalization. Explicit decimal words already parsed locally;
the common parser now also accepts a quoted whitespace list, a comma list,
or a bracketed comma list, preserving exact decimal edges. NaN, infinity,
nonincreasing edges, and a literal unexpanded ellipsis are rejected with
the offending token identified. The 24-band list ending 172.5,180 was tested
through a full E34/interface probe, not just argument parsing.

The loop does the following:

1. Validate/reconstruct every supplied cut, match its geometry and exact
   susceptibility, and scan the warm start to seed any missing violations.
2. Save a complete cut snapshot and run zone_opt with the existing cut
   adapter. When there are zero cuts, use zone_opt directly. Pass the
   preceding round's full multiplier as `--warm-from`; E34 auxiliary
   candidates are regenerated by the optimizer.
3. Verify the saved E34 lift and every enforced affine cut with rational
   arithmetic. Run the interface separation oracle, save its complete
   output, append every newly returned negative witness, and deduplicate
   only exactly equal reconstructed affine rows. Approximate vectors are
   never merged by a tolerance.
4. Stop when the oracle returns no negative witness, the round budget is
   exhausted, or optimization/exact constraint verification fails. A
   nonconverged optimizer is explicitly incomplete even if its current
   feasible point passes the falsifier. No claim of an optimized D follows
   from that point.
5. Always attempt zone_certify on the last available point, including at a
   round limit or an optimizer failure. Verify the returned multiplier hash.
   Recheck the **certified multiplier**, including any backoff, against E34,
   all saved cuts, and a fresh interface scan. Candidate shifted E34 lifts
   are accepted only after exact replay. Save any newly found witnesses too.

The fixed oracle grid is 10 rational decays and 9 rational frequencies on
each side, for both coordinate tangent directions. It selects the worst
floating eigenvector candidate per (band, radial interface, tangent plane),
then replays that Rayleigh quotient exactly. Here “every new witness” means
every negative witness returned by this oracle, without its usual 64-cut
export cap: at most 300 per scan for 10 bands/16 zones, or 720 for 24 bands.
It does not mean every negative eigenvector of every sampled matrix, or an
exhaustive search over profiles and tangent directions. The scan counts
are respectively 243,000 and 583,200 four-dimensional trial matrices.

`$RUN_DIR/trace.jsonl` records the seed audit, subprocess commands/timings,
and each round's D_float, incoming/outgoing cut counts, number added, worst
Rayleigh enclosure/vector, exact-check flags, and optimizer status. All
rounds retain `cuts-in.json`, `new-witnesses.json`, `cuts-out.json`, the
optimizer log/arrays, and `probe.json`. Final outputs include:

- `interface-cuts.json`: all retained cuts, directly readable by the adapter;
- `lam.npy` and `symbol-aux.npy`: last optimization point and lift, if available;
- `lam-certified.npy`, `symbol-aux-certified.npy`, and
  `certified-point-probe.json`: the actual certified finite point and its audit;
- `finite-cert/`, `cert.log`, `cut-loop-config.json`, and `summary.json`.

Files are exclusively created; choose a fresh run directory. Optimizer and
certifier workers use isolated Python startup to avoid the local select.py
shadowing the standard-library module during SciPy import. All BLAS/OpenMP
thread limits are forced to one. The pod can still use `--device gpu`.

Exit 0 means **converged optimizer + passed finite falsifier + exact E34 and
saved-cut checks + stored-model certificate**. Exit 2 means incomplete or
refused, with available artifacts retained. At a round limit, newly added
cuts may still be violated by the last point; the summary explicitly reports
this rather than claiming that the final cut set is satisfied. Even exit 0
keeps `continuum_certified=false` and `obligation2_certified=false`.
The printed bound is `D_finite_certified`, never D_ball. It inherits
zone_certify's stored-entry scope; neither physical quadrature error nor
the missing continuum comparison is enclosed by this driver.

### Locality does not imply finitely many scalar cuts

Condition (E42) is local to each **physical multiplier jump**. Blow up a
neighborhood of r=r_j, freeze its angular point/frame, and Fourier transform
in the tangent plane. The two adjacent multiplier values determine the
limiting half-space operator Q_I. Compact K and any fixed finite-rank P0
vanish on the localized high-frequency sequence. Consequently Q_I>=0 is
necessary for continuum positivity, including positivity on a complement
of any fixed finite-dimensional base.

There are only 15 radial interfaces when rzones=16. Refining nrad from
16 to 64 or 128 while keeping those same 16 multiplier zones introduces no
new physical radial interfaces. Reoptimizing on that refined discretization
changes the adjacent values and can expose fresh violating profiles.
Increasing rzones introduces additional interfaces and requires the
corresponding new cuts; the present loader intentionally rejects a cut file
with a different zone layout rather than guessing an index remapping.

Even at one fixed interface, normal profiles and tangent polarizations form
an infinite family. Even for a **single fixed four-dimensional compression**,
PSD is a curved, nonpolyhedral constraint: finitely many scalar Rayleigh
inequalities do not generally represent it. Eigenvectors can rotate as the
optimizer moves. Thus new witnesses can keep appearing on a fixed layout,
not only after refinement. There is no proved small-cut bound or finite
termination guarantee for this loop. A positive safety margin often makes
a fixed-grid cutting-plane loop practical, but is not itself a termination
theorem. Enforcing the sampled 4x4 LMIs directly would eliminate eigenvector
separation for those samples; it would still leave unsampled profiles.

For the smooth-band class, a proof for the **entire** interface operator at
every band vertex and every tangent direction extends across a smooth ramp
by convexity, since Q_I is affine in the two adjacent multipliers and the
partition is shared by the radial zones. Our two coordinate-plane trial
families do not provide that proof: mixed tangent directions and general
normal profiles remain. Sharp angular bands also have angular jump models
which this radial-interface loop does not test. No compact reserve or
positive kappa is inferred from a passed scan.

### Local validation and current cost evidence

The actual capped L8/nrad16 smoke is recorded in
[smoke-v3/summary.json](../runs/20261108-interface-cut-loop-smoke-v3/summary.json).
It takes **5.37 seconds** on one thread, with two optimizer iterations:

| Quantity | Result / scope |
|---|---|
| Initial cuts | 19 supplied + 3 new seed witnesses = 22 |
| D_float after two iterations | 11.830749017895199 |
| Stored finite D upper bound | **11.830749026862808**, all m=0,...,8 checked |
| E34 | exact saved-lift verification passes |
| All 22 retained cuts | exact minimum lower bound 1.1000014573385059e-6 |
| Fresh interface search | no negative witness; smallest candidate lower bound 1.087324758390564e-6 |
| Optimization / continuum status | iteration-limited; **incomplete**, no continuum certificate |

Two longer exploratory local runs were individually limited to 65/70 seconds
per optimizer subprocess and finished within 74 seconds including final
checks. They did not converge. The first low-order optimization drifted to
a point with a much larger interface violation, about -0.0097588, despite
satisfying the initial cuts. The second's final audit correctly retained the
negative obstruction even though the stored finite model certified at
11.110773446684917. These are failure-path tests and a warning against
extrapolating an early feasible L8 smoke to the optimized L24 multiplier;
they are not a measurement of the final L24 cut cost. A small initial barrier
parameter did not improve that exploratory repair; production commands
below keep the optimizer's default barrier initialization.

[test_interface_cut_loop.py](../research/3d/test_interface_cut_loop.py) passes
seven tests in 3.77 seconds. These cover decimal parsing, exact row deduplication
and coefficient tamper refusal, removal of the 64-cut cap, E34/cut rejection,
fail-closed summary flags, exclusive output, and a two-round controller replay.
The replay substitutes saved points for the expensive optimizer calls,
explicitly simulates their convergence statuses, and checks the warm-start
path and cut-set growth. Its E34/interface checks and final zone_certify call
are real. It is a control-flow test, not independent evidence of optimizer
convergence. It skips if those optional local research fixtures are absent.

The measured L24/n16 capped cost so far is only
12.650484054127055 - 12.650231 = **0.0002530541** relative to the earlier
rounded finite certificate. My planning prediction for the *fixed oracle's*
completed cut repair is total additional D of **0.001-0.02** for these caps,
and **0.005-0.10** for the 24-band EPS=.03 layout. These are judgment ranges,
not enclosures or sensitivity bounds. They predict capped D around
12.651-12.670 and 24-band D around 11.956-12.051 at L24/n16. The much larger
L8 violations above are a reason to keep these forecasts tentative.
Satisfying the full interface condition could cost more; its cost is unknown.

### Commands and resource predictions

From the bounds directory, the short smoke is:

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export RUN_DIR="runs/$(date -u +%Y%m%dT%H%M%SZ)-interface-loop-smoke"
python -B research/3d/interface_cut_loop.py \
  --lam runs/20261108T052532Z-x3d-interface-repair/caps16/lam.npy \
  --interface-cuts runs/20261108-ob2-e34-interface/caps-family-cuts.json \
  --lmax 8 --nrad 16 --rzones 16 --source-lmax 64 \
  --band-smooth .04 --pole-iso \
  --band-edges-deg '0 10 30 50 70 90 110 130 150 170 180' \
  --max-rounds 2 --optimizer-max-iters 2 --stage-timeout 30
~~~

The expected exit is 2 because optimization is deliberately iteration-limited;
inspect summary.json for the separate exact checks and finite certificate.
The production **CPU pod** command for the capped L24/n16 layout is:

~~~sh
export RUN_DIR="runs/$(date -u +%Y%m%dT%H%M%SZ)-interface-loop-caps16"
python -B research/3d/interface_cut_loop.py \
  --device cpu --lmax 24 --nrad 16 --rzones 16 --source-lmax 64 \
  --lam runs/20261108T052532Z-x3d-interface-repair/caps16/lam.npy \
  --interface-cuts runs/20261108-ob2-e34-interface/caps-family-cuts.json \
  --band-smooth .04 --pole-iso --symbol-margin 1e-6 --interface-margin 1e-6 \
  --band-edges-deg '0 10 30 50 70 90 110 130 150 170 180' \
  --max-rounds 8 --optimizer-max-iters 300
~~~

The new three witnesses are collected automatically by the seed scan. For
the saved **24-band EPS=.03** array (not EPS=.04), use:

~~~sh
export RUN_DIR="runs/$(date -u +%Y%m%dT%H%M%SZ)-interface-loop-eq24"
python -B research/3d/interface_cut_loop.py \
  --device cpu --lmax 24 --nrad 16 --rzones 16 --source-lmax 64 \
  --lam runs/20261108T020504Z-x3d-e34L-eq24-l24/eq24/lam.npy \
  --band-smooth .03 --pole-iso --symbol-margin 1e-6 --interface-margin 1e-6 \
  --band-edges-deg '0 7.5 15 22.5 30 37.5 45 52.5 60 67.5 75 82.5 90 97.5 105 112.5 120 127.5 135 142.5 150 157.5 165 172.5 180' \
  --max-rounds 8 --optimizer-max-iters 300
~~~

The 24-band seed scan found five verified negative witnesses, worst upper
bound -0.0001254690479897243; its E34 lift passes. No initial cut file is
needed. To continue a limited run, choose a new RUN_DIR and pass that old
run's `lam.npy` and `interface-cuts.json` with the same geometry. The driver
always performs the final certificate; there is no separate manual certifier
command to remember. On an H100 replace `--device cpu` with `--device gpu`;
`--cert-device cpu` can independently keep the final certificate on CPU.
Append `--dry-plan` to validate the driver arguments without creating files.

| Job | Predicted wall time | Memory / basis |
|---|---|---|
| Short capped L8/16 smoke | 5-10 s | one thread; measured 5.37 s |
| Exact cap / 24-band oracle and E34 audit | 0.5-2 s / 1-4 s | tiny 4x4 matrices; measured full 24-band standalone probe 1.80 s |
| CPU capped L24/16 optimization | 5-15 min per round | approximately 2-4 GB; pod's previous 69-iteration repair took 424.91 s |
| CPU 24-band L24/16 optimization | 15-45 min per round | approximately 3-6 GB; saved E34-only 172-iteration solve took 1495.24 s |
| CPU final finite certificate, either layout | 0.5-3 min | one block at a time; prediction |
| H100 capped / 24-band optimization | 1-5 / 2-12 min per round | dry plans 8.674 / 9.551 GB device including 8 GB allowance, plus cut buffers |
| H100 final certificate | 0.5-3 min | prediction; arithmetic gate included |

For an eight-round CPU budget, allow roughly 40-120 minutes for caps or
2-6 hours for 24 bands, plus the final certificate. Actual counts can be
smaller if the oracle passes early, or larger if a new run is needed. These
are resource forecasts, not measured convergence rates. Local full
production optimizations were not attempted beyond the stated time limits.

**Verified this round:** exact E34 and interface witnesses for the repaired
and 24-band inputs; all 22 cuts and E34 at the short smoke's final certified
point; the stored finite-model bound 11.830749026862808. Decimal-edge parsing,
warm-start/cut retention control flow, and refusal paths have been tested.

**Float or unfinished:** optimizer/eigenvector search, objective minima and
cost/time forecasts; positivity of the full interface operator; kappa and
the compact reserve; physical quadrature and the remaining continuum chain.
A no-negative scan remains a falsifier result, not a positive enclosure.

**Confidence judgments:** **0.75** that the capped L24/n16 fixed-grid loop
can pass with D_finite<12.70 after enough rounds; **0.60** that the 24-band
loop can pass with D_finite<12.10. For the full rigorous continuum chain,
my confidence remains **0.35 below 20.8** and **0.25 below 18**. The verified
negative witnesses rule out the presently tested negative arrays themselves;
these prospective numbers concern their future repaired replacements.
