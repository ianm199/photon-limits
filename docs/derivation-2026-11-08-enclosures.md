# Computable continuum enclosures for the weighted complement

8 November 2026. **This is an enclosure specification and a floating checker,
not a continuum certificate.** The finite evidence makes a value below 17
plausible. It does not yet make a sufficiently sharp, computable Schur lower
bound plausible at the same level of confidence.

The notation and equations (7)–(12) below refer to the
[weighted-complement derivation](derivation-2026-11-07-weighted-complement.md).
The electrostatic kernels, comparison identity, and source formulas come from
the [6 November derivation](derivation-2026-11-06-continuum-complement.md), called
“the earlier derivation” here. Numerical evidence is in
[A2 in the continuum and C19](../research/3d/README.md).

Use the multiplier in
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
 \boxed{D_\infty\le d_S+\frac{\rho_w^2}{2\kappa_1}<17.}     \tag{E3}
\]

Here \(\rho_w\) encloses the norm of the full Schur residual. Other blocks
need positive \(\kappa_m\), even when their sources vanish. The factor \(1/2\)
counts the two equal signs of \(m=1\); add the vacuum one only in \(d_S\).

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
\(\Delta_{w,f}\ge17-d_S\), the corresponding best-scalar multiplication-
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
A verified finite residual-weighted correction already above \(17-d_S\)
rejects the fixed-weight route. A finite exact dual value above 17, or a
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
The measured scalar-tau value is 9.5479 on the 64-to-128-cell, order-24
split. The tensor value on the target is presently unknown. The table
uses \(f_w=9.55\) as a stress test and \(f_w=5\) as an explicit tensor
acceptance scenario, not as a measured tensor prediction.

A concurrent [32-to-64-cell tensor trace](../runs/20261107T230915Z-x3d-tensor-n64-l24-b/trace.jsonl)
became available during this task. At order 24 and backoff 2e-6 it reports
\(F_{\rm seed}\) looseness 9.5764 and \(F_{\rm fit}\) looseness 9.4739,
with corrections 0.48451 and 0.47932. These are a different base and a
weight on the fine cells; they do not establish the 64-cell target value.
They also do not support treating the fivefold tensor scenario as measured.

| Contribution in D units | Evidence / assumption | Scalar stress test | Tensor scenario |
|---|---|---:|---:|
| Requested provisional base | Rounded 64-cell order-24 float | 16.4560 | 16.4560 |
| Transfer base from order 24 to 128 | 32-cell measured increment, transferred heuristically | 0.0176 | 0.0176 |
| Remaining radial correction | (16.504 − 16.456) times f_w | 0.4584 | 0.2400 |
| Angular complement beyond 128 | Exact-value estimate 0.002 times f_w | 0.0191 | 0.0100 |
| Subtotal before enclosure loss | Radial/angular cross effects are still unmeasured | **16.9511** | **16.7236** |
| Loss of 10% of finite kappa | Multiply the joint correction by 1/0.9 | 0.0531 | 0.0278 |
| 2% increase in residual norm | Then multiply correction by 1.02² | 0.0214 | 0.0112 |
| Base interval/rounding allowance | Planning reserve, not measured | 0.0010 | 0.0010 |
| Source tail with M=96 | Formula (E21); w_* >= 0.002, kappa >= 0.1, residual norm <= 2, multiplier norm <= 3 | <0.000001 | <0.000001 |
| Planned total | **Conditional, not a certified upper bound** | **17.0266** | **16.7636** |
| Margin below 17 | | **−0.0266** | **0.2364** |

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

requiring \(f_w<9.09\). If 16.456 actually becomes the verified order-128
base value, remove the 0.0176 allowance; this raises the allowable
looseness to about 9.39. Neither reading gives the measured scalar weight
comfortable room. The tensor test needs to establish its own kappa and
residual energy, especially on newly omitted angular directions.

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

## Closing assessment

**Weakest link: obligation 2's useful continuum weighted Schur margin,
with obligation 3's scaled column tails a close second.** Interfaces are
covered by the operator identity; the outstanding issue is sharpness and
cost, not an omitted interface assumption. The crude available tail bounds
can consume the entire margin, and the tensor weight has not yet been
tested on the target complement. Obligation 4 is comparatively tractable
because only one residual field is excited.

My subjective confidence that this multiplier and a practical tensor/finite-
rank weighted enclosure will close **below 17 is 0.45**. That is confidence
in this proof route, not a probability estimate derived from the floats.
The physical continuum value being below 17 looks more likely than obtaining
a sufficiently sharp certificate with these constants. A target finite
tensor looseness below about five, plus a demonstrably affordable delta
ladder, would raise the proof-route confidence substantially.
