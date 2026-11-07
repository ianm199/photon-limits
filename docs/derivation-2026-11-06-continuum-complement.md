# A continuum complement certificate for the spherical zone dual

6 November 2026. This is a sufficient certificate with explicit, evaluable constants, not a certification of the reported 16.47. Its operator estimates include interfaces and every azimuthal block. The remaining work is to evaluate the stated inequalities with enclosures. In particular, a finite certificate alone cannot imply a finite continuum value at the same multiplier.

The proposed split “radial contact term plus a nonlocal remainder vanishing at large angular order” is false. Replace it by **the full electrostatic operator plus a compact dynamic remainder**. A continuous radial comparison function makes the troublesome electrostatic part coercive modulo a compact commutator. This supplies the complement lower bound needed by the Schur argument.

Lengths below are in wavelengths: \(k=2\pi\), \(R=0.3\), \(d=0.1\), \(\chi=10+0.01i\). Formulas also apply to general positive \(k,R,d\) and passive \(\chi\). Herm and Asym mean \((X+X^*)/2\) and \((X-X^*)/(2i)\).

**1. Spaces, signs, and the exact finite problem.** Write \(B=B_R\),
\(\mathcal H=L^2(B;\mathbb C^3)\), with inner product \(\langle u,v\rangle=\int_Bu^*v\), linear in its second argument. Let \(\mathcal E\) extend a field by zero to \(\mathbb R^3\). Define

\[
 \mathcal P=\mathcal F^{-1}\frac{\xi\xi^T}{|\xi|^2}\mathcal F,
 \qquad N=\mathcal E^*\mathcal P\mathcal E,
 \qquad 0\preceq N\preceq I.                                      \tag{1}
\]

The value at \(\xi=0\) is immaterial. The outgoing Green operator, including its distributional contact term, is

\[
 G=\mathcal E^*(k^2I+\nabla\nabla^T)
       \left(\frac{e^{ik|\cdot|}}{4\pi|\cdot|}*\right)\mathcal E
   =-N+K.                                                        \tag{2}
\]

Thus \(U=\chi^{-1}I+N-K\). Put \(\chi^{-1}=\alpha-i\gamma\),
\(\gamma>0\), \(\rho_0=k^2/(12\pi)\), and \(\beta=k\gamma/(2\rho_0)\).
The two multipliers are bounded Hermitian multiplication operators; here their entries are real and diagonal in the local \((\hat r,\hat\theta,\hat\phi)\) frame. Set

\[
 W=\Lambda_1-i\Lambda_2,\quad
 D_0=\beta I-\alpha\Lambda_1+\gamma\Lambda_2,\quad
 Q=D_0-\operatorname{Herm}(WN)+\operatorname{Herm}(WK),\quad
 r=f-WE.                                                        \tag{3}
\]

Here \(E\) is the physical incident field and \(f\) has spherical-basis coefficients \(-\overline g/(2\rho_0)\), exactly as in the code. This definition avoids changing the complex spherical-harmonic convention by conjugating a Cartesian field. Both fields belong to \(\mathcal H\), since the dipole is a positive distance \(d\) outside the ball. The objective is \(1-\langle P,QP\rangle+\operatorname{Re}\langle r,P\rangle\).

Use the code's orthonormal vector harmonics \(T_{lm},\Psi_{lm},Y_{lm}\hat r\), with only \(Y_{00}\hat r\) at \(l=0\). The radial space is \(L^2((0,R),r^2dr)\). On a cell \(I_i=(a_i,b_i)\),

\[
 V_i=(b_i^3-a_i^3)/3,\qquad e_i(r)=1_{I_i}(r)/\sqrt{V_i}.           \tag{4}
\]

Let \(\Pi\) project onto all these functions for \(l\le L\), every \(-l\le m\le l\), and the chosen cells; put \(\Pi_\perp=I-\Pi\). This defines \(S\) isometrically with the stored Euclidean coefficient space. Every physical radial-zone boundary must be a cell edge. Otherwise split that cell or enclose the additional product-projection error.

With aligned edges, the code's product of compressed matrices is the exact compression of the product, before numerical assembly error:
\(\Pi\Lambda_jU\Pi=\Pi\Lambda_j\Pi U\Pi\).
Indeed, \(U\) preserves angular order, and radial cell averaging commutes with \(\Lambda_j\). The part of \(U\Pi\) lost by radial averaging is therefore annihilated after applying \(\Pi\Lambda_j\). The source is instead \(\Pi\Lambda_jE\); the rectangular source overlaps are necessary.

For \(l\ge1\), the exact radial kernels, integrated against \(s^2ds\), are

\[
 G_l^M(r,s)=ik^3j_l(kr_<)h_l^{(1)}(kr_>),\quad
 G_l^N(r,s)=ik^3w_l^h(r)w_l^j(s)^T\quad(r>s),                    \tag{5}
\]

with the transpose kernel for \(r<s\),
\(w_l^z=(D_l^z(kr),\sqrt{l(l+1)}z_l(kr)/(kr))^T\), and
\(D_l^z(x)=(xz_l(x))'/x\). Add \(-\operatorname{diag}(0,1)I\) in the \((\Psi,Y)\) sector. Equivalently its kernel is
\(-\operatorname{diag}(0,1)\delta(r-s)/s^2\). The \(l=0\) radial operator is exactly \(-I\). These are the conventions in `sphere_bound.blocks`, not a Cartesian \(-I/3\) contact term added a second time.

**2. The finite-to-continuum theorem.** In the decomposition \(S\oplus S^\perp\), write

\[
 Q=\begin{pmatrix}A&B\cr B^*&C\end{pmatrix},\quad
 r=(r_S,r_\perp),\quad T=BB^*.
\]

Suppose bounded arithmetic proves, for the exact analytic operators,

\[
 A\succeq\mu I>0,\qquad C\succeq cI>0,\qquad
 T\preceq\vartheta c A,\quad 0\le\vartheta<1.                    \tag{6}
\]

Suppose also \(d_S\ge1+\langle r_S,A^{-1}r_S\rangle/4\). For any finite vector \(x\in S\), enclose

\[
 e_S=r_S-Ax,\qquad e_\perp=\Pi_\perp(r-Qx),\qquad
 \rho\ge\|e_\perp\|+\sqrt{\vartheta c/\mu}\,\|e_S\|.
\]

Then, **at this same multiplier**,

\[
 \boxed{D_\infty(\lambda)\le d_S+
              \frac{\rho^2}{4c(1-\vartheta)}.}                  \tag{7}
\]

All norms here include both excited \(m=\pm1\) blocks. Equivalently apply the formula blockwise, multiply the \(m=1\) correction by two, and add the vacuum one only once. Unexcited blocks require (6), but contribute zero to the value.

Proof: (6) gives \(B^*A^{-1}B\preceq\vartheta cI\), hence
\(C-B^*A^{-1}B\succeq c(1-\vartheta)I\). Completing the square gives the exact identity

\[
 D_\infty=D_S+\frac14\left\langle z,
       (C-B^*A^{-1}B)^{-1}z\right\rangle,
 \qquad z=r_\perp-B^*A^{-1}r_S.                                 \tag{8}
\]

Finally \(z=e_\perp-B^*A^{-1}e_S\), and
\(\|B^*A^{-1}e_S\|\le\sqrt{\vartheta c}\|A^{-1/2}e_S\|\).
This proves (7). It is substantially sharper than separately adding source-tail and \(\|B\|\|x\|\) estimates: their cancellation remains in \(e_\perp\).

A negative direction of \(Q\) makes \(D_\infty=+\infty\), even if it is unexcited. No finite correction can repair that multiplier. Conditions (6) are sufficient, not necessary; their failure alone is not an infeasibility proof.

**3. An interface-safe construction of \(c\).** Choose a scalar \(b\ge0\) and a positive, continuous, piecewise Lipschitz radial function \(\tau(r)\); make it constant near zero. Put

\[
 a(r)=\sqrt{\tau(r)},\quad V=W+ibI=\Lambda_1-i(\Lambda_2-bI),
\quad A_a=\|a\|_\infty,\quad M_a=\mathop{\rm ess\,sup}|a'|.
\]

For linear interpolation of positive knots \(\tau_i\) at radii \(r_i\), use
\(A_a=\sqrt{\max_i\tau_i}\) and
\(M_a=\max_i|\tau_{i+1}-\tau_i|/[2(r_{i+1}-r_i)\sqrt{\min(\tau_i,\tau_{i+1})}]\).
Also \(\|V\|_\infty=\max_{z,j}\sqrt{\lambda_{1,z,j}^2+(\lambda_{2,z,j}-b)^2}\); set \(b=0\) in this norm formula to obtain \(\|W\|_\infty\).

The first, inexpensive certificate is the pointwise inequality

\[
 F_\tau(x):=D_0(x)-\frac{(V(x)+\tau(x)I)(V(x)^*+\tau(x)I)}{4\tau(x)}
       \succeq c_0 I,\qquad c_0>0.                              \tag{9}
\]

For diagonal weights it consists only of the scalar inequalities

\[
 \beta-\alpha\lambda_{1,z,j}+\gamma\lambda_{2,z,j}
 -\frac{(\lambda_{1,z,j}+\tau)^2+(\lambda_{2,z,j}-b)^2}{4\tau}
 \ge c_0.                                                       \tag{10}
\]

If \(\tau\) is linear between radial-zone edges, test both endpoints of each zone for every band and component. The left side is concave in \(\tau>0\), so this suffices for the whole interval, on both sides of every interface. Only these finitely many tests need interval arithmetic. The comparison function is a proof witness, not a change to the multiplier.

Define the electrostatic commutator \(H=[N,a]=Na-aN\), so \(H^*=-H\), and the self-adjoint compact operator

\[
 J_a=\tfrac12(Ha-aH)+aNH-HNa+H^2.                              \tag{11}
\]

The exact completion-of-squares identity is

\[
 \begin{split}
 D_0-\operatorname{Herm}(VN)
 &=F_\tau+
 \left(aN-\frac{V^*+\tau I}{2a}\right)^*
 \left(aN-\frac{V^*+\tau I}{2a}\right)\\
 &\quad+a(N-N^2)a+J_a.
 \end{split}                                                    \tag{12}
\]

Products/divisions by \(a,\tau,V\) in the square are pointwise. To verify (12), first expand the square; its remainder is
\(\operatorname{Herm}(a^2N)-Na^2N\). Then use
\(Na=aN+H\) to obtain \(a(N-N^2)a+J_a\).
Since \(N-N^2\succeq0\), (9) controls the entire noncompact part.

Moreover \(\operatorname{Asym}G\succeq0\), and
\(\operatorname{Asym}K=\operatorname{Asym}G\). In each \((l,m,M/N)\) sector with \(l\ge1\), the former is exactly
\(k^3|w_l^j\rangle\langle w_l^j|\), including the radial measure; the \(l=0\) block is zero. Therefore

\[
 Q\succeq c_0I+J_a+\operatorname{Herm}(VK),                       \tag{13}
\]

where the discarded term is \(b\operatorname{Asym}G\succeq0\).
Removing the nearly uniform imaginary multiplier this way also improves the compact-error constant from \(\|W\|\) to \(\|V\|\).

Choose an auxiliary projector \(F\), of the same type as \(\Pi\), with angular order \(J\ge L\) and possibly finer cells. It is used to enclose compact operators; it need not enlarge the base finite solve. Construct

\[
 H_F=FHF,\quad K_F=FKF,\quad
 J_F=\tfrac12(H_Fa-aH_F)+aNH_F-H_FNa+H_F^2,
 \quad Z_F=J_F+\operatorname{Herm}(VK_F).                         \tag{14}
\]

These are finite-rank operators on the full space; multiplication by \(a,V\) and application of \(N\) in (14) are **not** silently recompressed to \(F\). If
\(\|H-H_F\|\le\epsilon_H\), \(\|K-K_F\|\le\epsilon_K\), then

\[
 \epsilon_Z=
 3A_a\epsilon_H+(2\|H_F\|+\epsilon_H)\epsilon_H
                 +\|V\|_\infty\epsilon_K
 \quad\hbox{satisfies}\quad
 \|J_a+\operatorname{Herm}(VK)-Z_F\|\le\epsilon_Z.                \tag{15}
\]

Enclose

\[
 \eta\ge\max\{0,-\inf\sigma(\Pi_\perp Z_F\Pi_\perp)\},\qquad
 \boxed{c=c_0-\eta-\epsilon_Z>0.}                               \tag{16}
\]

This proves the middle condition in (6). Keeping only the negative part in \(\eta\), rather than the norm of \(Z_F\), is useful.

For an explicit finite computation, let \(\Phi\) embed an orthonormal basis of \(F\), and write
\(H_F=\Phi h\Phi^*\), \(K_F=\Phi k_F\Phi^*\). Use the column functions
\(\mathcal Z=(\Phi,a\Phi,aN\Phi,V\Phi)\). Then \(Z_F=\mathcal Z M\mathcal Z^*\), where the only nonzero blocks of the Hermitian matrix \(M\) are

\[
 M_{11}=h^2,\quad M_{12}=h/2,\quad M_{21}=-h/2,\quad
 M_{31}=h,\quad M_{13}=-h,\quad
 M_{41}=k_F/2,\quad M_{14}=k_F^*/2.                              \tag{17}
\]

The Gram matrix is
\(\Gamma=\mathcal Z^*\mathcal Z-(\Pi\mathcal Z)^*(\Pi\mathcal Z)\).
The nonzero spectrum in (16) is that of \(\Gamma^{1/2}M\Gamma^{1/2}\). Enclose these finite integrals and eigenvalues, retaining the additional zero eigenvalue. A coarser safe alternative is \(\eta\le\|M\|\|\Gamma\|\). Singular Gram matrices cause no mathematical problem.

**Recommended strengthening:** avoid losing the positive terms of (12) on the troublesome finite-frequency directions. Let \(X_\tau=aN-(V^*+\tau I)/(2a)\). Add the positive finite-rank operator \(X_\tau^*F X_\tau\) to \(Z_F\); its columns are
\(X_\tau^*\Phi=Na\Phi-(V+\tau I)\Phi/(2a)\).
One can also add the terms through \(l=J\) of
\[
 \sum_{l,m}\frac{l(l+1)}{(2l+1)^2}|a\zeta_{lm}\rangle\langle a\zeta_{lm}|
 +bk^3\sum_{l,m,\sigma=M,N}|w_{lm}^{j,\sigma}\rangle\langle w_{lm}^{j,\sigma}|,
 \qquad
 \zeta_l(r)=\frac{(l+1,\sqrt{l(l+1)})^T r^{l-1}}
                  {\sqrt{l+1}\,R^{l+1/2}}.                    \tag{17a}
\]
The first sum is exactly \(a(N-N^2)a\); the second is \(b\operatorname{Asym}G\). For the first identity, the exterior Newton field has one radial profile per \((l,m)\), so \(N-N^2\) has rank one in that sector. Formula (18) gives its normalized vector \(\zeta_l\) and \(N\zeta_l=l\zeta_l/(2l+1)\), proving the coefficient. Both sums start at \(l=1\). Their discarded tails are positive, requiring no tail penalty. These additions only enlarge the finite Gram calculation and can decrease \(\eta\); (15) is unchanged. They are useful when the simpler bound discards precisely the positive energy stabilizing a low-order mode.

**4. Explicit electrostatic and dynamic remainder constants.** Here are formulas that avoid an unproved large-order Bessel asymptotic. All radial kernels below use \(r^2dr\). For \(l\ge1\), let \(\nu=l(l+1)\),
\(u=(l,-\sqrt\nu)^T\), \(v=(l+1,\sqrt\nu)^T\). The exact static blocks are

\[
 N_l^M=0,\quad N_0=I,\quad
 N_l^N=\operatorname{diag}(0,1)I+\mathcal N_l,\qquad
 \mathcal N_l(r,s)=\frac{r^{-l-2}s^{l-1}}{2l+1}uv^T\quad(r>s),    \tag{18}
\]

with transpose kernel for \(r<s\). This follows by taking the leading powers of \(j_l,h_l\) in (5), or by differentiating the Newton-potential addition formula. It agrees with (1), which fixes the contact convention and the bound \(\|N\|\le1\).

In particular \(H_l(r,s)=(a(s)-a(r))\mathcal N_l(r,s)\), with zero \(M\) and \(l=0\) blocks. For fixed \(l\), this is Hilbert–Schmidt. Constancy of \(a\) near zero removes the origin singularity completely. Let

\[
 h_l^2=\int_0^R\!\int_0^R r^2s^2\|H_l(r,s)\|_F^2\,dr\,ds.
\]

For a radial cell projector \(F_l\), the exact Hilbert–Schmidt projection identity gives

\[
 \|H_l-F_lH_lF_l\|^2\le h_l^2-\|F_lH_lF_l\|_F^2.                \tag{19}
\]

Both terms are finite elementary integrals of powers and \(a\). Subtract their interval enclosures in the safe direction.

For the angular tail, conjugating by the unitary map \(f(r)\mapsto rf(r)\) gives the kernel majorant
\(\sqrt\nu M_a(r-s)s^l/r^{l+1}\) for \(r>s\), and its transpose majorant for \(r<s\). The row integral is at most

\[
 M_aR\sqrt{l(l+1)}
 \left\{\frac1{(l+1)(l+2)}+\frac1{l(l-1)}\right\},\quad l\ge2.
\]

The scalar majorant is symmetric, so Schur's test applies. A convenient uniform bound, valid for \(J\ge1\), is

\[
 \|H_{l>J}\|\le t_H(J):=
 M_aR\left\{\frac1{J+3}+\frac{J+2}{J(J+1)}\right\}.             \tag{20}
\]

Take \(\epsilon_H\) as the maximum of (20) and the square roots of the upper bounds in (19), for \(1\le l\le J\). This proves compactness of \(H\), with a rate and no unexamined \(m\). The majorant can be quite pessimistic; integrating the actual \(|a(r)-a(s)|\) against (18) gives a sharper Schur bound.

For \(K\), set \(g_k(t)=e^{ikt}/(4\pi t)\), \(q(t)=g_k(t)-1/(4\pi t)\). Its Cartesian kernel has tangential and radial eigenvalues

\[
 k_t(t)=k^2g_k(t)+q'(t)/t,\qquad
 k_r(t)=k^2g_k(t)+q''(t).                                      \tag{21}
\]

They are \(O(k^2/t)\), so \(K\) is Hilbert–Schmidt. An exact scalar formula for its squared Hilbert–Schmidt norm is

\[
 \mathcal K^2=4\pi\int_0^{2R}t^2
 \frac{\pi(4R+t)(2R-t)^2}{12}
       (2|k_t(t)|^2+|k_r(t)|^2)\,dt.                            \tag{22}
\]

The geometric factor is the overlap volume of two radius-\(R\) balls at separation \(t\). The apparent singularity in this integrand is removable. Use the Taylor series
\(q(t)=(4\pi)^{-1}\sum_{n\ge1}(ik)^nt^{n-1}/n!\) near zero. For derivative order \(d=0,1,2\), successive nonzero absolute terms have ratio
\(kt\,n/[(n+1)(n-d)]\). Starting with an omitted term of index \(N>d\), a uniform ratio bound is \(2kR/(N-d)\); if this is below one, the first omitted absolute term divided by one minus that bound encloses the tail. Cancel powers of \(t\) in (22) before evaluating at zero.

Obtain \(K_l\) by adding (18) to (5), canceling the contact terms and the leading static powers **before** interval evaluation. Put

\[
 \kappa_l^2=\|K_l^M\|_{HS}^2+\|K_l^N\|_{HS}^2,
 \qquad \mathcal K^2=\sum_{l\ge1}(2l+1)\kappa_l^2.               \tag{23}
\]

Every \(\kappa_l\) is a two-dimensional radial integral. A completely explicit alternative to a claimed \(l^{-2}\) operator estimate is

\[
 t_K(J)^2=
 \frac{\mathcal K^2-\sum_{l=1}^J(2l+1)\kappa_l^2}{2J+3},\qquad
 \|K_{l>J}\|\le t_K(J).                                       \tag{24}
\]

For each retained \(l\), use
\(\kappa_l^2-\|F_lK_lF_l\|_F^2\) for the squared radial error, summing its \(M,N\) pieces. Their maximum together with (24) gives \(\epsilon_K^2\). In (24) use an upper bound for \(\mathcal K^2\) and lower bounds for the subtracted terms. These computable bounds tend to zero as the auxiliary basis is refined; no asymptotic constant is implicit. They may be less economical than a sharper analytic large-\(l\) estimate.

For comparison, the original high-\(l\) claim has a direct falsifier. Take
\(p_l=\nabla(\varphi(r)Y_{lm})\) with \(\varphi\) supported in an interior annulus. Its zero extension is a gradient, so \(Np_l=p_l\); its normalized radial component tends to zero as \(l\to\infty\). Thus
\(\|(N-\hat r\hat r^T)p_l\|/\|p_l\|\to1\).
Subtracting only the radial contact term cannot leave an operator of norm \(O(l^{-2})\). At fixed \(l\), dilation toward the origin also prevents the static off-diagonal kernel from being treated as a globally smooth radial kernel.

**5. Radial averaging and special functions.** For any absolutely continuous scalar/vector \(v\) with finite weighted derivative norm, weighted cell averaging satisfies

\[
 \int_{a_i}^{b_i}r^2|v-\bar v_i|^2dr
 \le p_i^2\int_{a_i}^{b_i}r^2|v'|^2dr,
\quad
 p_i^2=\frac1{V_i}\int_{a_i}^{b_i}\!\int_{a_i}^{r}rs(r-s)\,ds\,dr. \tag{25}
\]

For the origin cell, \(p_i^2=b_i^2/10\). For other cells the numerator is
\((b_i^5-a_i^5)/30-a_i^2(b_i^3-a_i^3)/6+a_i^3(b_i^2-a_i^2)/6\).
Proof: use the pairwise variance identity and
\(|v(r)-v(s)|^2\le(1/s-1/r)\int_s^rt^2|v'(t)|^2dt\).
The positive integral formula avoids cancellation in thin cells.

Apply (25) to the **output kernels** \(H_l,K_l\), or their adjoints, not to arbitrary omitted \(L^2\) polarizations. For example, a two-sided radial Hilbert–Schmidt error is bounded by the sum of
\(p_i^2\int_{I_i}\int_0^Rr^2s^2\|\partial_rK_l(r,s)\|_F^2dsdr\)
and its input-variable counterpart. Use weak derivatives, split at \(r=s\) and comparison-function knots, and use the exact integral difference (19) if a derivative integral is not finite. There is no Poincaré gain on the full static operator.

Here is a bounded-arithmetic special-function prescription for every finite angular order in these formulas. For real \(x\ge0\),

\[
 j_l(x)=\frac{x^l}{(2l+1)!!}
 \sum_{p\ge0}\frac{(-x^2/2)^p}
 {p!\prod_{q=1}^p(2l+2q+1)},\qquad
 |j_l(x)|\le J_l(x):=\frac{x^l}{(2l+1)!!}
                       e^{x^2/[2(2l+3)]}.                    \tag{26}
\]

After term \(p=P\), the first omitted absolute term divided by
\(1-X^2/[2(P+2)(2l+2P+5)]\) bounds the tail uniformly on \([0,X]\), provided that denominator is positive. Recurrences such as
\(D_l^j=(l+1)j_l/x-j_{l+1}\) give derivative enclosures; at zero evaluate the scaled power series instead of dividing intervals containing zero. Differentiating the series also supplies any derivative needed in (25). This uses the exact [DLMF spherical-Bessel power series](https://dlmf.nist.gov/10.53).

For \(x>0\), the [finite outgoing Hankel formula](https://dlmf.nist.gov/10.49) is

\[
 h_l^{(1)}(x)=e^{ix}\sum_{q=0}^l
 i^{q-l-1}\frac{(l+q)!}{2^qq!(l-q)!}\,x^{-q-1}.                 \tag{27}
\]

Thus, with \(A_{lq}=(l+q)!/[2^qq!(l-q)!]\),

\[
 |h_l^{(1)}(x)|\le\sum_{q=0}^l A_{lq}x^{-q-1}
 \le(2l-1)!!\,x^{-l-1}e^x,\quad
 |D_l^h(x)|\le(1+l/x)\sum_{q=0}^l A_{lq}x^{-q-1}.              \tag{28}
\]

The second inequality follows by reversing the sum and using
\(A_{l,l-j}/A_{ll}\le1/j!\). All coefficients are exact rationals/integers. Enclose the exponential/trigonometric functions by certified Taylor remainders or an interval library. The [Wronskian identity](https://dlmf.nist.gov/10.50) is exactly
\(j_l(h_l^{(1)})'-j_l'h_l^{(1)}=i/x^2\); no numerical Wronskian estimate is needed. Together with outgoing regularity it fixes (5) and the contact term.

Never integrate a separately unscaled irregular wave over the origin cell. In each ordered triangle use \(s=rt\), \(0\le t\le1\), combine powers with \(r^2s^2drds\), and cancel static terms algebraically. Equations (18), (26), (27) then give integrable series and explicit remainders. The existing floating Gauss rules alone do not enclose these analytic integrals.

For these diagonal weights, angular integrals can be evaluated without quadrature. Set \(u=\cos\theta\) and use
\(Y_{lm}(\theta,0)=(-1)^m\sqrt{(2l+1)(l-m)!/[4\pi(l+m)!]}(1-u^2)^{m/2}P_l^{(m)}(u)\),
with the exact Rodrigues polynomial \(P_l(u)=(2^ll!)^{-1}(d/du)^l(u^2-1)^l\).
Insert this and \(\partial_\theta=-\sqrt{1-u^2}\partial_u\) in `frame_components`. For fixed integer \(m\), products of two radial components, or two tangential components, are polynomials in \(u\) times their normalization constants; the diagonal tensors never pair a radial and tangential component. The \(m=0\) tangential derivative products contain a factor \(1-u^2\); the terms proportional to \(m\) vanish. Thus every square or rectangular overlap is \(2\pi\) times a finite polynomial antiderivative between \(\cos\theta_2\) and \(\cos\theta_1\), with square roots and endpoints enclosed. This also covers the weighted Gram integrals in (17), (32), and (33).

**6. Source tails and finite coupling constants.** This section makes the remaining quantities in (6)–(7) computable without assuming exponential decay after multiplying by a band indicator.

For the tangential dipole let \(r_s=R+d\), \(x_s=kr_s\), \(X=kR\), and \(C_l=\sqrt{(2l+1)/(16\pi)}\). For one excited \(m\), the exact source coefficients are those of `source_m`: \(|s_M|=|t_M|=C_l|h_l(x_s)|\), \(|s_N|=|t_N|=C_l|D_l^h(x_s)|\), with the stated signed phases retained when assembling fields. Define

\[
 U_l^M\le\frac{e^{X^2/(2l+3)}k^{2l}R^{2l+3}}
                  {[(2l+1)!!]^2(2l+3)},\quad
 U_l^N\le\frac{e^{X^2/(2l+3)}k^{2l-2}R^{2l+1}
             \{B_l^2+l(l+1)\}}{[(2l+1)!!]^2(2l+1)},\quad
 B_l=l+1+X^2/(2l+3).                                           \tag{29}
\]

These bound the squared radial norms of the regular \(M,N\) waves. Consequently

\[
 e_E(M)^2=2k^4\sum_{l>M}C_l^2
       \{|h_l(x_s)|^2U_l^M+|D_l^h(x_s)|^2U_l^N\}               \tag{30}
\]

with upper bounds substituted on the right is a bound for the squared source tail. The factor two counts \(m=\pm1\). Also
\(\|f_{>M}\|\le k e_E(M)/(2\rho_0)\), so the remainder in \(r\) is at most
\([k/(2\rho_0)+\|W\|]e_E(M)\).

For an explicitly finite termination of (30), put \(q=(R/r_s)^2<1\), \(n=M+1\), and \(C_X=(1+X^2/3)^2+1\). Equations (28)–(29) give the deliberately loose bound

\[
 e_E(M)^2\le\frac{R e^{2x_s+X^2/(2M+5)}}{8\pi r_s^2}
 \sum_{l=n}^\infty q^l\{X^2+C_X(1+l/x_s)^2\}.                 \tag{31}
\]

Evaluate the sum from
\(S_0=q^n/(1-q)\),
\(S_1=q^n[n/(1-q)+q/(1-q)^2]\), and
\(S_2=q^n[n^2/(1-q)+2nq/(1-q)^2+q(1+q)/(1-q)^3]\).
For tighter bounds, sum a finite range using (30), then use (31) only beyond that range.

To compute \(T\), use columns \(q_i=Q\phi_i\) for an orthonormal basis \(\phi_i\) of \(S\):

\[
 T_{ij}=\langle q_i,q_j\rangle-(A^2)_{ij}
       =\langle\Pi_\perp q_i,\Pi_\perp q_j\rangle.              \tag{32}
\]

The second form is preferable near cancellation. Compute \(Q\phi_i\) using (3), (5), and (18). The only infinite angular inputs are weighted fields such as \(W^*\phi_i\). For an auxiliary angular projection \(F_{\rm ang}\), their tail norms are given exactly by Parseval:

\[
 \|(I-F_{\rm ang})W^*\phi_i\|^2
 =\|W^*\phi_i\|^2-\|F_{\rm ang}W^*\phi_i\|^2.                 \tag{33}
\]

The first norm is a finite sum of zone integrals, and the second uses rectangular overlaps. Radial cells can be retained exactly for this input when the auxiliary cells refine the base cells. Applying \(N\) to its omitted part costs at most its norm; applying \(K\) costs at most \(\mathcal K\) times its norm. Thus dropping that tail in the two adjoint terms of \(Q\phi_i\) costs at most \((1+\mathcal K)/2\) times (33)'s square root. Additional radial/function-evaluation errors are enclosed in the same column norm. The constant imaginary part of \(W\) has no angular tail.

If approximate complement columns have Gram matrix \(\widetilde T\) and total squared column error at most \(\delta_q^2\), then for any \(s>0\),

\[
 T\preceq(1+s)\widetilde T+(1+s^{-1})\delta_q^2I.                \tag{34}
\]

Add a certified matrix error for the Gram integration. Certify
\(\vartheta cA-T_{\rm upper}\succeq0\) by a residual-verified factorization. This avoids estimating \(\vartheta\) from the unweighted norm \(\|B\|^2/\mu c\), which can be very pessimistic. Directional column errors can replace the scalar slack in (34).

Finally form the single field \(r-Qx\), project its retained component, and integrate the squared norm of its complement. Use (30)–(33) to enclose remaining source and weighted-field tails. Multiplication by discontinuous bands produces algebraic angular tails even when \(E\) itself has geometric tails. This is why \(\|r_\perp\|\) cannot be estimated from the bare incident-field tail alone.

**7. Interfaces and all \(m\).** A positive interior symbol is not a sufficient interface condition. For a concrete counterexample take a flat interface, scalar \(\Lambda_1=0\), and \(\Lambda_2=b_\pm I\) on its two sides. Every interior symbol equals
\(d_\pm I=(\beta+\gamma b_\pm)I>0\). The static cross-half-space longitudinal projection has norm \(1/2\) at each nonzero tangential Fourier frequency. This follows directly from its kernel: the normal exponentials each have squared norm \(1/(2|\xi_t|)\), and the rank-one matrix factor has norm \(2\), with prefactor \(|\xi_t|/2\). On the corresponding two singular vectors the quadratic form is a \(2\times2\) matrix with diagonal \(d_+,d_-\) and off-diagonal modulus \(|b_+-b_-|/4\). It is negative when

\[
 d_+d_-<(b_+-b_-)^2/16.                                       \tag{35}
\]

Localized short-wavelength packets at a smooth internal zone interface approach this model; the compact dynamic term vanishes on that sequence. This supplies an interface falsifier despite strictly positive symbols on both sides.

Condition (9), the commutator estimate, and (16) are a sufficient replacement. Their proof uses only bounded multiplication by the actual weights, with no derivative of those weights and no omitted surface distributions. It covers radial interfaces, polar interfaces, their intersections, the outer ball boundary, and the coordinate-axis exceptional sets. Values assigned on the interfaces themselves do not affect an \(L^2\) operator.

Axisymmetry preserves every integer \(m\). For the diagonal weights, spatial reflection gives unitary equivalence of \(+m\) and \(-m\); it is not necessary to assume complex conjugation preserves an outgoing Green operator. Check (6) for every built \(m=0,\ldots,L\), including \(l=0\). The auxiliary finite-rank operator (14) has support only in \(|m|\le J\): multiplication by the axisymmetric weights never changes \(m\). Thus (16) covers \(L<|m|\le J\) without a base solve, and for \(|m|>J\) it gives directly \(Q_m\succeq(c_0-\epsilon_Z)I\). If an intermediate block makes (16) fail, enlarge the base space or strengthen the estimate. No unbuilt block is waived because its source is zero.

**8. Analytic assembly versus stored floats; checker recipe.** `zone_certify.py` proves a statement about exact values denoted by its stored arrays. First enclose their differences from the analytic \(A,r_S\), including angular/radial quadrature, source truncation, \(k,\chi,\beta,\rho_0\), and cell edges. Saved multiplier floats can themselves define the exact multiplier; no optimizer-error term is required.

For example, if the stored instance has \(A_f\succeq\mu_fI\), certificate \(d_f\), and
\(\|A-A_f\|\le\epsilon_A<\mu_f\), \(\|r_S-r_f\|\le\epsilon_r\), then

\[
 \mu=\mu_f-\epsilon_A,\qquad
 d_S=1+\frac{\bigl[2\sqrt{d_f-1}+\epsilon_r/\sqrt{\mu_f}\bigr]^2}
                  {4(1-\epsilon_A/\mu_f)}                     \tag{36}
\]

are safe aggregate bounds. Directly recertifying the enclosed analytic matrices is usually sharper. Very small stored margins may make (36) unusable.

Inputs: the exact saved multiplier; physical parameters and zone boundaries; \(L\) and base cells; the finite certificate and a trial solve \(x\); a comparison witness \((b,\tau,c_0)\); auxiliary angular/radial and source cutoffs. The finite trial solve and choices of witnesses are untrusted and can be supplied from another machine.

1. Enclose analytic assembly and obtain \(\mu,d_S\) and \(\|e_S\|\). Align cells with zones; include all required finite \(m\).
2. Verify (10) at zone endpoints. Compute \(A_a,M_a,\|V\|\) by scalar bounded arithmetic.
3. Assemble the static and compact auxiliary matrices. Enclose (19), (22)–(24), using (25) if advantageous. Obtain \(\epsilon_H,\epsilon_K,\epsilon_Z\).
4. Enclose the finite Gram matrices in (17) block by block, obtain \(\eta\), and verify \(c>0\) in (16). There are no infinite eigenvalue computations.
5. Enclose the coupling Gram matrix (32)–(34) and verify \(T\preceq\vartheta cA\) with \(\vartheta<1\), including unexcited base blocks.
6. Enclose the omitted residual, use (7), and round the reported value upward. Record all margins, cutoffs, interval widths, hashes, and source-tail bounds. If a condition fails, report refusal, not a continuum number.

All integrations and inequalities in steps 1–6 require outward error bounds. Floating estimates may select cutoffs, factors, \(\tau\), and \(\vartheta\), but cannot establish the acceptance conditions. The finite matrix residual machinery in `zone_certify.py` can be reused after adding analytic assembly errors. This is a recipe for later execution; no large matrices or Green blocks were built for this note.

The anchor has its advertised full-space effect:

\[
 \Lambda_2\mapsto\Lambda_2+(t/\gamma)I
 \implies Q\mapsto Q+tI+(t/\gamma)\operatorname{Asym}G\succeq Q+tI,
 \quad r\mapsto r+i(t/\gamma)E.                                \tag{37}
\]

It changes the multiplier and the source. It cannot be advertised as a certificate for the old \(\lambda\), nor can one simply add a scalar penalty to the old dual value. Recompute its finite value and the conditions above. In (9) one may simultaneously increase \(b\) by \(t/\gamma\), leaving \(V\) unchanged and increasing \(F_\tau\) by exactly \(tI\).

**9. Expected cost and unresolved checks.** The reported 32-, 64-, and 128-cell numbers involve additional anchor shifts. They are not a convergent sequence of dual values at a single fixed multiplier. In particular, the original near-wall 32-cell point cannot be assigned a finite continuum correction if an enlarged-space negative witness is verified. The archived 128-cell trial with relative backoff \(3\times10^{-6}\) reads 16.47182389676908; its predecessor is refused at zero extra backoff. These are stored-instance facts from `runs/20261106T220249Z-x3d-xfer-n64-to-n128/trace.jsonl`.

A cheap scalar exploration of the nearby saved 16.489803 point (`runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy`) found a useful seed for (9). Use \(b=2.56249\) and piecewise-linear \(\tau\) at \(r/R=j/16\) with values

```
0.01966, 0.01966, 0.01981, 0.02033, 0.02148, 0.02535,
0.02819, 0.03633, 0.04339, 0.05118, 0.06021, 0.06236,
0.06308, 0.06709, 0.08776, 0.11379, 0.11960.
```

Endpoint evaluation gave a minimum about 0.002075, suggesting \(c_0=0.002\) is feasible for this witness. This subsecond scalar calculation was ordinary arithmetic on read multiplier data, **not an interval certificate**, and refers to the named 16.489803 multiplier, not automatically the 16.471824 point. Its importance is that the interface-safe sufficient condition has a plausible positive margin; the compact and Schur checks remain unevaluated.

The conservatism is material: this seed has \(A_a\approx0.346\), \(M_a\approx2.34\). At auxiliary \(J=24\), (20) gives \(t_H\approx0.0565\); the term \(3A_a t_H\approx0.0586\) alone exceeds \(c_0\). This crude version therefore refuses at that auxiliary cutoff. Its leading large-\(J\) penalty is about \(1.46/J\), suggesting auxiliary orders of order \(10^3\) before other errors, unless sharper commutator estimates are used. The positive additions in (17a) improve \(\eta\) but do not erase this error allowance. This is a real implementation obstacle, not evidence that the multiplier is infeasible.

If an \(h^2\) value error were established, the last radial increment \(0.07\) would predict \(0.07/3\simeq0.023\) beyond 128 cells. Allowing an angular/repair cost comparable to the observed 0.02 gives a heuristic remaining correction of **about 0.04–0.10**, suggesting roughly **16.51–16.57** from the 16.47 base. From 16.12 this would be about 0.4–0.5 including multiplier repair, not a fixed-multiplier tail bound. Neither the \(h^2\) law nor these error bars are established by the transfer data.

There is 0.528 of room below 17 at the 16.472 base. For illustration, if (16) and (6) yield \(c=0.002\), \(\vartheta=1/2\), then (7) stays below 17 when the aggregate residual bound is below \(\sqrt{4(0.001)(0.528)}\simeq0.046\); the corresponding per-\(m=1\) threshold is about 0.0325. A 0.05 correction requires aggregate residual about 0.0141. These are acceptance targets, not measured residuals. Near a finite eigenvalue \(\mu\sim10^{-6}\), (6) permits coupling of that normalized soft direction only on the scale \(\sqrt{\vartheta c\mu}\sim3\times10^{-5}\). Directional enclosures matter.

Thus a value below 17 with a 128-cell base is numerically plausible, but the supplied numbers cannot decide whether it certifies. The crude tail constants (especially (20)) may require an auxiliary angular order far above 24, sharper operator estimates, or an enlarged base. Increasing auxiliary resolution is distinct from increasing the polarization solve. Finer radial cells alone do not settle the interface and high-angular-order questions. This is a sufficient test, not a complete decision procedure: even continuum positivity does not guarantee that these particular conservative estimates will pass. Without evaluating them, the given data impose no finite upper limit on the continuum correction.

The theorem and sufficient estimates above have no assumed geometric-tail or symbol-to-operator step. The following are the open application gaps, each with an explicit way to reject the intended claim:

| Unresolved item | Decisive check / falsifier |
|---|---|
| **Useful complement and Schur margins for the exact chosen multiplier** | Evaluate (16) and (6). Failure rejects this sufficient certificate; a bounded-arithmetic negative quadratic witness in any enlarged space proves the multiplier's continuum dual infinite. |
| Analytic assembly enclosure of the stored finite certificate | Bound the errors in (36), or recertify analytic assembly. An analytic negative finite direction disproves feasibility; a corrected value at or above 17 defeats the proposed numerical threshold. |
| Small omitted residual, including discontinuous weighted-source tails | Enclose (30)–(34) and the joint residual. If its certified correction exceeds 0.528 at the 16.472 point, this certificate does not establish a value below 17. |
| The heuristic 0.04–0.10 prediction | A fixed-multiplier, analytically enclosed refinement outside that range, or failure of an established regularity/error estimate, invalidates the prediction. The existing backoff sequence is not such an estimate. |

This implements the complement requirement in P6 and the review's “Third” plan item while preserving the finite-only scope of README claims C12–C17. The main missing result is numerical and specific: a verified useful pair \((c,\vartheta)\) for the actual multiplier, not another positive sample of its pointwise symbol.
