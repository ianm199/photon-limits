**A weighted Schur complement certificate. 7 November 2026.**

The direct Schur theorem removes the failed scalar coupling hypothesis. It does not remove the need to bound the coupling in the continuum. The earlier comparison identity supplies a useful starting point for that proof. It does not yet supply a useful weighted Schur lower bound.

For a first implementation using a scalar tau weight, I would budget for **64 radial cells and angular order 128**. The cheaper **32-cell, order-128** base remains worth testing. Its acceptance should depend on the weighted correction, not on complement positivity alone. Neither choice is currently a continuum certificate below 17.

All statements concern the unchanged multiplier
`runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy`.
Its recorded SHA-256 is
`8a21356d7d19bd7c1507ff732f13533abbfcd2efe4ae88b1d8f41bf910009ac4`.
The physical parameters and operator conventions are those in the
[previous derivation](derivation-2026-11-06-continuum-complement.md).
Only small trace summaries were computed for this note.

**The finite evidence.** The [Schur trace](../runs/20261107T174734Z-x3d-schur-n128-lam1649/trace.jsonl) contains several appended experiments. The following rows use its first instance: this multiplier, 128 fine cells, and angular order 24. Later instances at other multipliers are excluded.

| Base cells | Full base value, including 1 | Exact Schur correction in D units | Scalar Schur correction in D units | Smallest eigenvalue of A on m = 1 |
|---|---:|---:|---:|---:|
| 32 | 16.34833928 | 0.14145751 | 2.74979397 | 3.3531e-5 |
| 64 | 16.40664411 | 0.08315269 | 1.07498011 | 9.1891e-6 |

Both splits give the floating value 16.48979679 on the fine model. Its stored-instance certificate is 16.489803141432227, rounded upward. On the 32-cell split, the scalar coupling ratio ranges from 21.13 to 29.58. The smallest eigenvalue of C ranges from 0.002303 to 0.002631. On m = 1 the Schur minimum is 0.00148549.

The scalar Schur value estimate is 19.44 times the exact correction. This is a separate loss from the failed coupling hypothesis. Fixing only the positivity proof will not fix the value estimate.

**Theorem.** Let H be a Hilbert space. Let S be a finite dimensional closed subspace. Write E = S-perp, and let P and R be the orthogonal projections onto S and E. Let Q be bounded and self-adjoint. In this decomposition, put

\[
 Q=\begin{pmatrix}A&B\\B^*&C\end{pmatrix},\qquad
 r=(r_S,r_E),\qquad
 \Sigma=C-B^*A^{-1}B,\qquad
 s=r_E-B^*A^{-1}r_S.
\]

Assume, for the exact operators,

\[
 A\succeq\mu I_S,\quad \mu>0,\qquad
 \Sigma\succeq W\succeq w_* I_E,\quad w_*>0.
 \tag{1}
\]

Here W is a bounded self-adjoint operator on E. Then Q has a bounded positive inverse, and

\[
 \boxed{\langle r,Q^{-1}r\rangle
 =\langle r_S,A^{-1}r_S\rangle+\langle s,\Sigma^{-1}s\rangle
 \le \langle r_S,A^{-1}r_S\rangle+\langle s,W^{-1}s\rangle.}
 \tag{2}
\]

In particular, let W = kappa W0, where W0 is coercive and kappa > 0. If d_S bounds the base dual value, then

\[
 D_\infty\le d_S+
 \sum_{m\ge0}\frac{\operatorname{mult}_m}{4\kappa_m}
       \langle s_m,W_{0,m}^{-1}s_m\rangle.
 \tag{3}
\]

For the present source, only m = 1 contributes. Its multiplicity is two. Thus its correction is one half of the quadratic form divided by kappa. The vacuum one belongs in d_S only once. Different m blocks may use different positive kappa values. Unexcited blocks still need positivity. An infinite block decomposition also needs a uniform tail coercivity estimate.

**Proof.** B maps E into S. The triangular operator below is bounded and invertible. Direct multiplication gives

\[
 Q=
 \begin{pmatrix}I&0\\B^*A^{-1}&I\end{pmatrix}
 \begin{pmatrix}A&0\\0&\Sigma\end{pmatrix}
 \begin{pmatrix}I&A^{-1}B\\0&I\end{pmatrix}.
 \tag{4}
\]

The middle factor is coercive by (1). Inverting the factors gives the equality in (2). The factorization is the usual Schur identity; see [Boyd and Vandenberghe, Appendix A.5.5](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf). The same multiplication applies to bounded operators here.

For any coercive T,

\[
 \langle v,T^{-1}v\rangle
 =\sup_y\{2\operatorname{Re}\langle v,y\rangle-\langle y,Ty\rangle\}.
\]

Replacing T = Sigma by its lower bound W increases this supremum. This proves the inequality and (3). No comparison of the largest eigenvalue of B* A-inverse B with the smallest eigenvalue of C is needed.

Uniform positivity of W matters. Merely requiring a positive quadratic form, with spectrum approaching zero, does not justify a bounded inverse. A version with inverse quadratic forms is possible, but requires separate domain and finiteness conditions.

**What a multiplication weight means.** Let M_w multiply by a scalar function or Hermitian tensor w(x), with

\[
 0<w_{\min}I\preceq w(x)\preceq w_{\max}I.
\]

The correct weight on E is W0 = R M_w R restricted to E. In general, M_w does not preserve E. Thus W0-inverse is not multiplication by 1/w. The safe integral bound is

\[
 \langle s,W_0^{-1}s\rangle
 \le\langle s,M_w^{-1}s\rangle
 =\int_{B_R}s(x)^*w(x)^{-1}s(x)\,dx.
 \tag{5}
\]

This follows by restricting the preceding supremum to E. There is also an exact finite correction to this integral. Let Phi embed an orthonormal basis of S. Set

\[
 G_w=\Phi^*M_w^{-1}\Phi,\qquad t=\Phi^*M_w^{-1}s.
\]

Solving M_w y = s + Phi z under the constraint Phi* y = 0 gives

\[
 \langle s,W_0^{-1}s\rangle
 =\langle s,M_w^{-1}s\rangle-t^*G_w^{-1}t.
 \tag{6}
\]

G_w is positive definite. This formula retains the orthogonality constraint. It uses weighted integrals and a finite solve. If S is invariant under M_w, the subtraction vanishes for s in E. Smooth tau usually does not have that property on cell indicators.

**What must be proved in the continuum.** There are four distinct obligations.

1. Enclose the analytic base A and r_S. Prove A >= mu I and the bound d_S. The stored-float certificate in `zone_certify.py` does not enclose Green-function quadrature, angular integration, or the physical source truncation. Add those errors. Use volume-normalized cells, align every radial zone boundary, and include every required m block.
2. Prove a lower bound for C. It must cover all radial functions omitted from S and every omitted angular order. It must also cover zone interfaces. A lower bound for the interior pointwise symbol is insufficient.
3. Control B* A-inverse B in the same directions and weight as C. This term is positive and finite rank, but can be large. On the measured 32-cell m = 1 block, its largest eigenvalue is 0.06825. The base minimum is only 3.35e-5. Replacing A-inverse by I/mu is liable to destroy the needed directional information.
4. Enclose the weighted residual s. Preserve the cancellation in r_E - B* A-inverse r_S. Include the source tail and the angular tails made by band multiplication. Smooth incident fields do not make band-weighted fields have geometric angular tails.

For a numerical base solve x, put e_S = r_S - Ax and e_E = R(r - Qx). Then

\[
 s=e_E-B^*A^{-1}e_S.
 \tag{7}
\]

If a verified constant gamma_B bounds
\(\|W_0^{-1/2}B^*A^{-1/2}\|\), a safe residual enclosure is

\[
 \|W_0^{-1/2}s\|
 \le \|W_0^{-1/2}e_E\|+
       \gamma_B\sqrt{\langle e_S,A^{-1}e_S\rangle}.
 \tag{8}
\]

The last base energy can itself use the finite quadratic checker. A direct enclosure of (7) may be tighter. Any extra field error delta in ordinary norm costs at most delta/sqrt(w_min) in this weighted norm.

**What tau supplies, and what it does not.** Write the earlier multiplier as \(\mathcal L=\Lambda_1-i\Lambda_2\). Reserve W for the Schur weight. Retain the earlier definitions G = -N + K and 0 <= N <= I. Also set \(D_0=\beta I-\alpha\Lambda_1+\gamma\Lambda_2\), where \(\chi^{-1}=\alpha-i\gamma\). Define

\[
 a=\sqrt\tau,\quad V=\mathcal L+ibI,\quad b\ge0,
 \quad F_\tau=D_0-\frac{(V+\tau I)(V^*+\tau I)}{4\tau},
 \quad X_\tau=aN-\frac{V^*+\tau I}{2a}.
\]

For continuous, positive, piecewise Lipschitz radial tau, constant near zero, the earlier identity is

\[
 Q=M_{F_\tau}+X_\tau^*X_\tau+a(N-N^2)a
       +b\operatorname{Asym}G+Z,\qquad
 Z=J_a+\operatorname{Herm}(VK).
 \tag{9}
\]

Z is compact. The three terms before Z, apart from M_Ftau, are positive. Endpoint inequalities prove F_tau >= c0 I across the actual zone interfaces. The earlier commutator and dynamic-kernel estimates can enclose Z.

This gives a route to a weighted bound, as follows. Choose w and prove pointwise

\[
 F_\tau(x)\succeq\alpha_0 w(x).
 \tag{10}
\]

For w = tau I, alpha0 = c0/tau_max is one valid choice. Directly minimizing F_tau/tau may improve it. One can instead use a positive scalar or tensor lower envelope of F_tau per zone. A weight suggested only by sampled symbol eigenvalues remains a diagnostic until an interface-safe inequality such as (10) is proved.

Choose a finite-rank positive operator P0 below the positive terms in (9). For example, retain X_tau* F X_tau for an auxiliary finite projector F. The finite pieces of a(N-N^2)a and b Asym G can also be kept. Suppose

\[
 \|Z-Z_F\|\le\epsilon_Z.
\]

Next obtain a directional finite-rank upper bound for the coupling. One explicit construction uses a verified factor of A. If

\[
 A\succeq(1-\epsilon_A)LL^*,\qquad 0\le\epsilon_A<1,
\]

define U = B* L^{-*}/sqrt(1-epsilon_A). Then B* A-inverse B <= UU*. U consists of finitely many continuum column fields. They are linear combinations of R Q phi_i. They include all omitted angular and radial components.

Let U_tilde approximate those fields with columns in E, and prove

\[
 \|W_0^{-1/2}(U-\widetilde U)\|\le\delta.
\]

For any t > 0, the squared triangle inequality gives

\[
 B^*A^{-1}B\preceq
 (1+t)\widetilde U\widetilde U^*
 +(1+t^{-1})\delta^2W_0.
 \tag{11}
\]

This is an operator inequality. It retains the coupling directions. The previous column-tail and Gram-integral machinery can bound delta, after applying the base factor. Errors along the soft base modes are amplified. They must be enclosed after this scaling, or with an equivalent directional error bound.

Enclose the finite-rank operator

\[
 T=R(P_0+Z_F)R-(1+t)\widetilde U\widetilde U^*
 \succeq-\eta W_0\quad\hbox{on }E.
\]

Combining (9)--(11) proves

\[
 \boxed{\Sigma\succeq\kappa W_0,\qquad
 \kappa=\alpha_0-\eta-\epsilon_Z/w_{\min}
                    -(1+t^{-1})\delta^2.}
 \tag{12}
\]

Require kappa > 0. A direct weighted enclosure for Z - Z_F can improve epsilon_Z/w_min. If T = D M D*, its weighted nonzero spectrum is the spectrum of
\(\Gamma^{1/2}M\Gamma^{1/2}\), where
\(\Gamma=D^*W_0^{-1}D\).
Include zero when finding a lower bound. Formula (6) makes this a finite Gram calculation. All columns must be actual continuum fields, not silently projected products.

This is a sufficient continuum construction for W. It has not been evaluated. Dropping the positive square while subtracting the full coupling may make it fail. The probe's small gain from a(N-N^2)a concerns that one term; it does not measure the gain from X_tau* X_tau.

A scalar C >= cI only implies C >= (c/tau_max) W_tau. It implies nothing comparable for Sigma without the coupling proof. Even positivity of the essential spectrum leaves finitely many dangerous directions. Conversely, a separately proved Sigma >= sigma I would imply Sigma >= (sigma/tau_max) W_tau. That conversion is valid but may be too loose. The current tau and commutator evidence establishes no useful positive kappa for the continuum Schur complement.

**The finite test on the pod.** Extend the calculation inside `schur_probe.py:probe_block` in a pod copy. The local source files were not changed. Use the existing A, B, C, P, Pp, rS and rP. First reproduce the unchanged-multiplier, 128-fine-cell experiment at order 24, with both 32 and 64 coarse cells.

In the fine normalized radial basis, the exact compression of multiplication by tau is diagonal. Its entries are

\[
 \overline\tau_i=\frac1{V_i}\int_{a_i}^{b_i}r^2\tau(r)\,dr,
 \qquad V_i=(b_i^3-a_i^3)/3.
 \tag{13}
\]

Split at tau knots. On a piece with tau(r) = u r + v, the integral is
\(u(b^4-a^4)/4+v(b^3-a^3)/3\).
Use the volume-weighted average of tau, not the square of an average of sqrt(tau). With na angular components in the block,

\[
 W_{\tau,f}=I_{na}\otimes\operatorname{diag}(\overline\tau_i),
 \quad W_{\tau,E}=P_p^*W_{\tau,f}P_p,
 \quad M=B^*\operatorname{solve}(A,B),\quad\Sigma_f=C-M.
\]

For each m, compute

\[
 \kappa_m^*=\lambda_{\min}(\Sigma_f,W_{\tau,E})
 =\inf_{v\ne0}\frac{v^*\Sigma_fv}{v^*W_{\tau,E}v},
 \quad s=r_P-B^*\operatorname{solve}(A,r_S),
 \tag{14}
\]

\[
 \Delta_\tau=\frac{\operatorname{mult}_m}{4\kappa_m^*}
                   s^*\operatorname{solve}(W_{\tau,E},s),
 \quad\Delta_{\rm exact}=\frac{\operatorname{mult}_m}{4}
                   s^*\operatorname{solve}(\Sigma_f,s).
 \tag{15}
\]

Kappa-star is the largest valid scalar for that finite weight. Rescaling the weight changes kappa inversely and leaves Delta_tau unchanged. Report Delta_tau/Delta_exact, not kappa alone. On the 32-cell m = 1 split, compare against 0.14145751444. On the 64-cell split, compare against 0.08315268591.

Pseudocode follows. `wbar` and `winvbar` are the exact cell averages of w and 1/w, evaluated numerically for this exploratory test. This version takes a positive scalar radial weight. A tensor or band weight needs the corresponding angular overlaps as well.

```python
# Insert after the existing split. No explicit matrix inverse is needed.
def herm(H):
    return (H + H.conj().T) / 2

cfA = sla.cho_factor(A)
M = herm(B.conj().T @ sla.cho_solve(cfA, B))
Sc = herm(C - M)
Wf = np.kron(np.eye(na), np.diag(wbar))
We = herm(Pp.conj().T @ Wf @ Pp)
kappa = sla.eigh(Sc, We, eigvals_only=True,
                 subset_by_index=[0, 0])[0]
report(m=blk["m"], kappa=kappa)
if kappa <= 0:
    refuse_this_weight_on_this_model()
    return

if blk["mult"]:
    r, _ = zc.rhs(blk, l1, l2, inst["rho0"])
    rS, rP = P.conj().T @ r, Pp.conj().T @ r
    x = sla.cho_solve(cfA, rS)
    s = rP - B.conj().T @ x
    fac = blk["mult"] / 4       # 1/2 here; both signs of m included
    Efinite = np.vdot(s, sla.cho_solve(sla.cho_factor(We), s)).real
    Dweighted = fac * Efinite / kappa
    Dexact = fac * np.vdot(s, sla.cho_solve(sla.cho_factor(Sc), s)).real

    # Also measure the continuum weight norm of this finite residual field.
    # Formula (6); this does not restore its missing continuum source tail.
    sf = Pp @ s
    Rf = np.kron(np.eye(na), np.diag(winvbar))
    Gw = herm(P.conj().T @ Rf @ P)
    tw = P.conj().T @ Rf @ sf
    Eintegral = np.vdot(sf, Rf @ sf).real
    Econtinuum = Eintegral - np.vdot(
        tw, sla.cho_solve(sla.cho_factor(Gw), tw)).real
    report(D_weighted=Dweighted, D_exact=Dexact,
           looseness=Dweighted / Dexact,
           D_continuum_weight_proxy=fac * Econtinuum / kappa,
           D_integral_proxy=fac * Eintegral / kappa)
```

In exact arithmetic, Efinite <= Econtinuum <= Eintegral. This comparison measures another possible loss in transferring the finite diagnostic to the continuum. None of the three expressions supplies the missing continuum kappa.

To certify the finite test, choose kappa below the floating estimate. Verify
\(\begin{pmatrix}A&B\\B^*&C-\kappa W_e\end{pmatrix}\succeq0\)
with a residual-checked factorization and enclosed assembly and basis errors. For A > 0 this is equivalent to Sc >= kappa We. The eigenvalue estimate alone is not a proof.

Test the flattest admissible tau and the original tau seed. Keep the full precision witnesses. The trace prints rounded knots; those rounded knots need a fresh endpoint check before use in a proof. Also test a positive zone scalar or tensor weight. Assemble its fine matrix with the same overlaps O used by `zone_certify.assemble`:

\[
 W_f=\sum_{b,j}\operatorname{kron}
       (O_{b,j},\operatorname{diag}(w_{b,j,z(i)})).
\]

Require all physical component weights to be positive. Calibrate its kappa by (14). A zone weight can preserve angular and component information that radial tau discards.

Two useful controls are already available on these matrices. Taking W0 = C gives
\(\kappa_C=1-\lambda_{\max}(M,C)\).
The current source reports the latter eigenvalue as `theta_rel`; the saved first experiment does not contain it. Taking W0 = Sigma_f gives kappa = 1 and the exact correction. The latter is an algebra check, not a continuum witness.

If the result is loose, inspect the generalized eigenvectors. With We = LL*, diagonalize H = L-inverse Sc L^{-*}. Put z = L-inverse s. If H u_j = lambda_j u_j, then

\[
 \Delta_{\rm exact}=\frac{\operatorname{mult}_m}{4}
             \sum_j\frac{|u_j^*z|^2}{\lambda_j},\qquad
 \Delta_w=\frac{\operatorname{mult}_m}{4\lambda_{\min}}
             \sum_j|u_j^*z|^2.
 \tag{16}
\]

Small residual overlap with the worst modes explains a loose weight. It suggests a tensor weight or a positive finite-rank addition to the weight. Such an addition still needs a joint operator lower bound.

For fixed analytic S, finite complement compression can only increase the infimum in (14). Thus its kappa-star is an upper bound on the continuum kappa-star. A verified negative finite direction rejects positivity. A positive floating kappa only selects a candidate. Repeat with a larger fine space. Increasing angular order must also include angular functions outside the base; the present `radial_split` probes only radial refinement at equal angular order. Embed the coarse angular indices into the larger fine basis and complete their volume-weighted radial columns orthogonally. Test all m blocks for acceptance. Check the base source compression against its independent assembly.

**A limit on scalar tau weights.** There is a cheap bound on how much (15) can improve. Suppose w_min I <= We <= w_max I, and sigma_min is the smallest eigenvalue of Sc. Then

\[
 \kappa^*\le\sigma_{\min}/w_{\min},\qquad
 s^*W_e^{-1}s\ge\|s\|^2/w_{\max}.
\]

Consequently,

\[
 \Delta_w\ge\frac{w_{\min}}{w_{\max}}
          \frac{\operatorname{mult}_m\|s\|^2}{4\sigma_{\min}}.
 \tag{17}
\]

The flattest tau has approximately tau_min = 0.022321 and tau_max = 0.118146. Its range ratio is only 5.293. On the measured order-24 split, (17) gives a lower limit of about **0.5195** for 32 cells, and **0.2031** for 64 cells. These are limits on this sufficient weighted estimate, not on the true correction. Actual weighted estimates can be much larger. The figures use rounded witness extrema and are diagnostic only.

Thus the 32-cell tau-only test cannot attain a correction of 0.3 on the measured split. A radial weight does not encode the electrostatic direction or polarization. The sharp 0.1415 Schur value does not imply that a multiplication weight will approach it. These limits must be recomputed when the base angular order changes.

**Base choice and the budget below 17.** Angular order 128 is the sensible first target for the present commutator route. Order 48 certifies the finite base, but leaves omitted orders where the negative commutator exceeds c0. Order near 60 barely breaks even. It gives little allowance for K, the coupling, or enclosure errors. Order 128 leaves about half of c0 before those costs.

For J_a alone, radial and angular omissions belong to orthogonal l sectors. Their negative bounds combine by a maximum, not by addition. Using the supplied exploratory residues gives

\[
 \eta_J(32,128)\approx\max(0.0009,0.0010)=0.0010,
 \qquad
 \eta_J(64,128)\approx\max(0.0005,0.0010)=0.0010.
\]

These are unweighted estimates for one part of C. They are not Schur margins. Doubling the cells does not improve this worst scalar estimate while the angular tail dominates. Its reason is to reduce the weighted residual and coupling correction.

I would use **(64 cells, l_max = 128)** as the initial certificate target if the intended weight is scalar tau. The same-multiplier finite evidence shows a smaller exact residual correction, a better scalar Schur estimate, and a less restrictive lower limit in (17). It provides more room for a weight that is imperfect. It also makes the base softer, so the inverse and assembly enclosures need more care.

I would run the weighted order-24 diagnostic first. If a zone tensor or a weight retaining positive finite-rank terms gives a small correction from 32 cells, I would use **(32,128)** instead. Its largest block has 12,320 coefficients. The 64-cell version has 24,640. Doubling cells costs about four times the dense storage and eight times the dense factorization work per block. Stream m blocks on the pod. An auxiliary basis used to enclose compact tails is a separate choice and may need higher cutoffs.

The [32-cell, order-48 certificate](../runs/20261107T174736Z-x3d-cert-n32-l48-lam1649/trace.jsonl) gives 16.361207869065464 at zero backoff. It leaves 0.63879213 below 17. The order-24 exact radial correction 0.14146 is encouraging, but cannot be added to that certificate as a rigorous order-48 correction. The split and residual changed.

Use an explicit acceptance budget at the final base:

\[
 \boxed{d_S+\Delta_{\rm weighted,cert}<17.}
 \tag{18}
\]

Here d_S encloses the analytic base. Delta_weighted,cert includes all omitted modes, residual errors, and the certified kappa loss. For planning, a 64-cell target of d_S <= 16.45 and Delta_weighted,cert <= 0.45 gives 16.90. A 32-cell target of d_S <= 16.40 and correction <= 0.50 gives the same value. These are acceptance targets, not predictions or measured bounds. The latter target already demands a correction below the scalar tau limit on the measured order-24 split.

First certify the chosen base at the same multiplier. Then test (12) and (18). If either fails, refine the weight, retain more positive terms, or enrich the base. No cell count or angular cutoff in the present evidence guarantees a result below 17. A multiplier change would require a new base value, source, and complement proof.

**Open risks.** The numerical evidence has several specific limits.

- `commutator_probe.py` uses constant cells after the unitary map f -> r f into L2(dr). The physical constant cells instead map to r times a cell indicator. Its `J + 10 Pb` penalty is also a finite penalty, not an exact complement compression. Its products use compressed N and averaged a. These distinctions need enclosures before its residue numbers can serve as continuum bounds.
- The measured high-l decay is not a uniform tail proof. Prove a bound for every omitted l, including radial approximation error. The previous crude analytic estimate can still require auxiliary orders far above 128. Check the dynamic K term as well.
- Bands mix angular orders. J_a is diagonal in l; the full Q, the residual, and the coupling are not. Separate radial and angular Schur corrections cannot simply be added while dropping their cross terms.
- A small base eigenvalue amplifies errors in both the coupling columns and the source. The 64-cell base has a smaller m = 1 eigenvalue than the 32-cell base. A positive floating generalized eigenvalue is not enough near this scale.
- A low generalized eigenvalue in a weakly excited direction can defeat every simple multiplication weight. Retained positive square terms, a richer weight, or selective base enrichment may be necessary.
- Unexcited m blocks and interface-localized fields still need positivity. For large |m|, the finite-rank base coupling vanishes. A uniform comparison and compact-tail estimate must then certify the remaining blocks.

The next decisive measurement is the pair consisting of kappa-star and the weighted residual energy at the unchanged multiplier. The next decisive proof is their continuum enclosure. Neither is supplied by the pointwise margin alone.
