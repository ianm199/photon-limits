**The spherical calculation reproduces the paper: approximately 4.96 at \(R=0.2\lambda\) and 63.35 at \(R=0.3\lambda\).** My small, single-thread Galerkin checks therefore favor **H2 / FDFD discretization error over H1**. I also found an extra absorption-scaling factor in `global_dual.py`.

The formulation below retains arbitrary polarization inside the ball. A basis containing only one regular M and N wave per \((\ell,m)\) would impose an additional restriction.

**1. Conventions and the restricted vacuum Green operator**

Use \(e^{-i\omega t}\), \(c=\epsilon_0=\mu_0=1\), \(k=\omega=2\pi/\lambda\), and \(P=\chi E\). Define
\[
\mathcal G=\left(I+\frac{\nabla\nabla}{k^2}\right)
\frac{e^{ik|\mathbf r-\mathbf r'|}}{4\pi|\mathbf r-\mathbf r'|},
\qquad G_0=k^2\mathcal G.
\]
Thus
\[
(\nabla\times\nabla\times-k^2)E=ikJ+k^2P,
\qquad E=E_{\rm inc}+G_0P.
\]

With orthonormal, Condon–Shortley \(Y_{\ell m}\), let
\[
L=\ell(\ell+1),\quad
\mathbf Y_{\ell m}=\hat{\mathbf r}Y_{\ell m},\quad
\mathbf\Psi_{\ell m}=\frac{\nabla_\Omega Y_{\ell m}}{\sqrt L},\quad
\mathbf T_{\ell m}=\mathbf\Psi_{\ell m}\times\hat{\mathbf r}.
\]
For \(z_\ell=j_\ell\) or \(h_\ell^{(1)}\), define
\[
D_\ell^z(x)=\frac{[xz_\ell(x)]'}x,\qquad
\mathbf M_{\ell m}^{z}=z_\ell(kr)\mathbf T_{\ell m},
\]
\[
\mathbf N_{\ell m}^{z}
=D_\ell^z(kr)\mathbf\Psi_{\ell m}
+\frac{\sqrt L\,z_\ell(kr)}{kr}\mathbf Y_{\ell m}
=\frac1k\nabla\times\mathbf M_{\ell m}^{z}.
\]

Expand arbitrary polarization as
\[
P=\sum_{\ell m}
\left[p_{\ell m}^{M}(r)\mathbf T_{\ell m}
+p_{\ell m}^{t}(r)\mathbf\Psi_{\ell m}
+p_{\ell m}^{r}(r)\mathbf Y_{\ell m}\right].
\]
The M block has one radial function; the N sector has **two independent radial functions**, \((p^t,p^r)\). Its inner product uses \(r^2dr\).

Put
\[
w_\ell^{M,z}(r)=z_\ell(kr),\qquad
w_\ell^{N,z}(r)=
\begin{pmatrix}D_\ell^z(kr)\\ \sqrt L\,z_\ell(kr)/(kr)\end{pmatrix}.
\]
For either sector \(\tau=M,N\), the nonsingular radial kernel is
\[
K_\ell^\tau(r,r')=ik^3
\begin{cases}
w_\ell^{\tau,h}(r)w_\ell^{\tau,j}(r')^T,&r>r',\\
w_\ell^{\tau,j}(r)w_\ell^{\tau,h}(r')^T,&r<r'.
\end{cases}
\]
Its action is
\[
(G_\ell^\tau p)(r)=
\int_0^R K_\ell^\tau(r,r')p(r')r'^2dr'
-\Pi_\tau p(r),
\]
where
\[
\Pi_M=0,\qquad
\Pi_N=\begin{pmatrix}0&0\\0&1\end{pmatrix}.
\]

Equivalently, the N kernel includes
\[
-\begin{pmatrix}0&0\\0&1\end{pmatrix}
\frac{\delta(r-r')}{r'^2}.
\]
This radial contact term belongs to the radially ordered representation. Do **not** additionally subtract \(I/3\). The full longitudinal response includes both the contact term and the integral kernel.

There is also an unexcited \(\ell=0\) radial sector with \(G_0=-I\). Retain its dual positivity condition.

This kernel agrees with the spherical expansion in the paper’s cited predecessor, which also describes radial Arnoldi enrichment and origin-related numerical difficulties. [2001.11531, §III.1 and Appendix VII.1](https://arxiv.org/html/2001.11531v3)

**A concrete radial discretization.** Use normalized, shellwise constant functions
\[
b_i(r)=\frac{\mathbf1_{[a_i,b_i]}(r)}{\sqrt{V_i}},
\qquad V_i=(b_i^3-a_i^3)/3.
\]
Use them independently for both N components. Define
\[
J_i=\int_{a_i}^{b_i}r^2w^j(r)\,dr,\qquad
H_i=\int_{a_i}^{b_i}r^2w^h(r)\,dr.
\]
For shell \(i\) outside shell \(j\),
\[
G_{ij}=\frac{ik^3H_iJ_j^T}{\sqrt{V_iV_j}},
\qquad G_{ji}=G_{ij}^T.
\]
For a diagonal block, calculate
\[
F_i=\int_{a_i}^{b_i}r^2w^h(r)
\left[\int_{a_i}^{r}r'^2w^j(r')^Tdr'\right]dr,
\]
\[
G_{ii}=\frac{ik^3(F_i+F_i^T)}{V_i}-\Pi_\tau.
\]
Integrate the triangle using \(r'=a_i+(r-a_i)t\), \(0<t<1\). This handles the origin without evaluating divergent factors separately. In particular, **never calculate \(H_0\) separately**; it is unnecessary.

I used this Galerkin construction with 32-point Gaussian integration. Naive point-sampled diagonal kernels can introduce spurious modes near the origin even while driven Mie fields appear to converge.

**2. External dipole and objective coupling**

Put the source at \(\mathbf r_s=a\hat z\), \(a=R+d\), and use a **unit current dipole**
\[
J=\hat e\,\delta(\mathbf r-\mathbf r_s).
\]
Then
\[
E_{\rm inc}=\frac{i}{k}G_0(\mathbf r,\mathbf r_s)\hat e,
\qquad
\rho_0=\frac{k^2}{12\pi}.
\]
This matches the repository’s \(-\tfrac12\Re E_s\) convention. An electric dipole moment instead has \(J=-ikp\,\delta\).

Write
\[
E_{\rm inc}=-k^2\sum_{\ell m\tau}s_{\ell m}^\tau
\mathbf W_{\ell m}^{\tau,j},
\qquad \mathbf W^{M,j}=\mathbf M^j,\quad \mathbf W^{N,j}=\mathbf N^j.
\]
Let
\[
x_s=ka,\quad A_\ell=\sqrt{\frac{2\ell+1}{4\pi}},\quad C_\ell=A_\ell/2.
\]
The nonzero coefficients are:

| Source | Sector, \(m\) | \(s_{\ell m}^\tau\) | Return coefficient \(t_{\ell m}^\tau\) |
|---|---|---|---|
| \(\hat e=\hat x\), tangential | M, \(m=\pm1\) | \(iC_\ell h_\ell(x_s)\) | \(-iC_\ell h_\ell(x_s)\) |
| tangential | N, \(m=\pm1\) | \(-mC_\ell D_\ell^h(x_s)\) | same |
| \(\hat e=\hat z\), radial | N, \(m=0\) | \(A_\ell\sqrt L\,h_\ell(x_s)/x_s\) | same |

All other source coefficients vanish.

The returned scattered field is
\[
E_{{\rm sc},s}=gP
=ik^3\sum_{\ell m\tau}t_{\ell m}^\tau
\int_0^R w_\ell^{\tau,j}(r)^Tp_{\ell m}^\tau(r)\,r^2dr.
\]
For the Galerkin basis, define \(u_i=J_i/\sqrt{V_i}\). Thus
\[
E_{\ell m}^\tau=-k^2s_{\ell m}^\tau u,\qquad
g_{\ell m}^\tau=ik^3t_{\ell m}^\tau u^T.
\]

There is **no conjugation of the outgoing Hankel function** in these expressions. Reciprocity gives
\[
t_{\ell m}^\tau=(-1)^m s_{\ell,-m}^\tau,\qquad
g_{\ell m}^\tau=-ik(-1)^m(E_{\ell,-m}^\tau)^T.
\]
In real spherical harmonics, this simplifies to \(g=-ikE_{\rm inc}^T\).

**3. Absorption and normalization**

Set
\[
\gamma_\chi=\frac{\Im\chi}{|\chi|^2}.
\]
For arbitrary polarization,
\[
P_{\rm abs}=\frac{k}{2}\gamma_\chi\|P\|^2,
\]
so the normalized radiated power is
\[
\boxed{\eta_{\rm rad}
=1-\frac{\Re(gP)}{2\rho_0}
-\beta\|P\|^2,\qquad
\beta=\frac{k\gamma_\chi}{2\rho_0}.}
\]
The orthonormal Galerkin coefficients already include volume weighting.

**Repository discrepancy:** [global_dual.py:42](./research/3d/global_dual.py:42) uses
```python
beta = 0.5*k*h**3*chi.imag/abs(chi)**2 * scale/rho_vac
```
For the stored, scaled polarization, it should be
```python
beta = 0.5*k*h**3*chi.imag/abs(chi)**2 / rho_vac
```
because the stored `rho_vac` already contains `scale**2`. The linear coefficient’s `scale` is correct. This agrees with [ball.py:44](./research/3d/ball.py:44) and `voxel_ipm.py`; therefore it compromises the independent dual comparison, **not automatically the reported IPM results**.

**4. Two-multiplier dual and block reduction**

Let
\[
U=\chi^{-1}I-G,\qquad
H=\frac{U+U^\dagger}{2},\qquad
A=\frac{U-U^\dagger}{2i}.
\]
The sole complex constraint is \(C=P^\dagger(UP-E)=0\). Adding \(\lambda_1\Re C+\lambda_2\Im C\) gives
\[
\mathcal L=-P^\dagger QP+\Re(r^\dagger P),
\]
\[
\boxed{Q=\beta I-\lambda_1H-\lambda_2A,\qquad
r=-\frac{g^\dagger}{2\rho_0}-\lambda_1E+i\lambda_2E.}
\]
Consequently,
\[
\boxed{\eta_{\rm bound}
=1+\inf_{\lambda_1,\lambda_2}
\frac14\sum_{\ell m\tau}r_{\ell m\tau}^\dagger
Q_{\ell\tau}^{-1}r_{\ell m\tau}.}
\]
There are **two shared multipliers**, not separate multipliers for each block.

Every block must satisfy \(Q\succeq0\), including unexcited blocks. At a singular boundary, replace the inverse by \(Q^+\) and require \(r\in\operatorname{Range}Q\); otherwise the dual is infinite. Boundary optimality alone does not establish a duality gap.

For tangential excitation, sum only \(m=\pm1\) contributions—equivalently twice either one. For radial excitation, only N, \(m=0\), contributes. Other blocks still constrain feasibility.

A useful identity is
\[
\operatorname{Asym}G_{\ell\tau}=k^3uu^\dagger,
\qquad A=-\gamma_\chi I-k^3uu^\dagger.
\]
This makes each evaluation inexpensive. Choose the first radial basis vector along \(u\), and diagonalize \(H\) on \(u^\perp\):
\[
H=\begin{pmatrix}h_{00}&v^\dagger\\v&\operatorname{diag}(d_j)\end{pmatrix}.
\]
With \(t=\beta+\lambda_2\gamma_\chi\), define
\[
S=t-\lambda_1h_{00}+\lambda_2k^3\|u\|^2
-\lambda_1^2\sum_j\frac{|v_j|^2}{t-\lambda_1d_j}.
\]
Strict feasibility requires \(t-\lambda_1d_j>0\) and \(S>0\). Since \(r=\alpha u\),
\[
D_{\ell m\tau}=\frac{|\alpha|^2\|u\|^2}{4S}.
\]
Precompute the eigendecompositions once. The two-dimensional optimization then needs only scalar sums.

**5. Self-checks and the small calculations performed**

For the filled ball, solve
\[
UP_{\rm ball}=E.
\]
This is a feasible primal point. Independently obtain its internal field from Mie boundary matching. With \(n=\sqrt{1+\chi}\), \(x=kR\), and all unmarked exterior functions evaluated at \(x\):
\[
\begin{aligned}
\text{M:}\quad
j+t_Mh&=d_Mj(nx),&
D_j+t_MD_h&=n\,d_MD_j(nx),\\
\text{N:}\quad
D_j+t_ND_h&=d_ND_j(nx),&
j+t_Nh&=n\,d_Nj(nx).
\end{aligned}
\]
Then
\[
P_{\rm ball}
=\chi\sum_{\ell m\tau}(-k^2s_{\ell m}^\tau)
d_\tau\,\mathbf W_{\ell m}^{\tau,j}(nk r).
\]
The usual Mie coefficients are \(b_\ell=-t_M\), \(a_\ell=-t_N\). Compare total LDOS against [mie_ldos.py](./builder/mie_ldos.py), and subtract the internal absorption integral independently.

My tangential \(R=0.3\lambda\) checks gave:

| Calculation | Total LDOS | Radiated power |
|---|---:|---:|
| Independent Mie | 0.561124 | 0.554208 |
| Galerkin, 64 radial functions/component | 0.563489 | 0.556569 |
| Galerkin, 128 radial functions/component | 0.561714 | 0.554797 |

The driven global-constraint residual was about \(10^{-16}\). The radial error decreases approximately fourfold when resolution doubles.

The **dual**, with \(\ell_{\max}=32\), gave:

| Radial functions/component | Bound at \(R=0.3\lambda\) |
|---:|---:|
| 64 | 63.2405 |
| 128 | 63.3314 |
| 256 | 63.3542 |

At 128 radial functions, the \(\ell_{\max}=12,16,24,32\) sequence was
\[
61.7067,\quad63.0751,\quad63.3264,\quad63.3314.
\]
At \(R=0.2\lambda\), 64 radial functions and \(\ell_{\max}=24\) gave **4.96118**.

Also check:

- \(G_{\ell\tau}=G_{\ell\tau}^T\) and \(\operatorname{Asym}G=k^3uu^\dagger\succeq0\).
- The source/return reciprocity relation above.
- Both radial refinement and angular refinement, including feasibility of unexcited blocks.
- Nested, accurately integrated Galerkin spaces should give nondecreasing optimized dual values. Generic quadrature refinements need not.

These are numerical truncation results, **not certified continuum bounds**; certification additionally needs control of omitted angular/radial sectors.

**6. Interpretation of H1/H2**

**H1 is unlikely to explain this discrepancy.** Resolving through \(\ell=32\) gives approximately 63.35, within the paper’s figure-reading uncertainty around 62. The change from \(\ell=24\) to 32 is only 0.005 at fixed radial resolution.

**H2 is better supported, but “surface protrusion” is too narrow a diagnosis.** The repo already demonstrates large sensitivity to voxel membership. The strict rule still represents a staggered, discretized Maxwell problem: component locations inside the sphere do not establish an exact continuum-domain inclusion. Its increasing values therefore do not contradict convergence toward a lower continuum answer.

Two additional effects deserve attention:

- **Bulk FDFD dispersion and resonance shifts.** At \(\chi=10+0.01i\), resolutions 20–24 give only about 6–7 cells per material wavelength. Discrete self-consistency tests cannot detect this continuum error.
- **Absorption scaling and dual minimization.** Correct the concrete `global_dual.py` factor above before using it diagnostically. Separately, verify minimization near small eigenvalues rather than interpreting every feasible dual value as the optimum.

The paper does not specify its orientation or truncation settings in the reviewed material. Nevertheless, the independent tangential spherical result now matches both numerical anchors without invoking a severe angular truncation. No repository files were changed.