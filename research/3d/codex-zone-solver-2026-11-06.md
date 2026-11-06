I recommend a **structured exact interior-point method, with block constraint generation**: initially include \(m=1\), add other blocks whenever they violate PSD, and verify every block before reporting. This is the strongest next implementation for accurate bounds. A spectral bundle method could be faster at moderate accuracy, but the fastest choice cannot be established without benchmarking.

The failed barrier is not evidence against this approach: its Hessian omits eigenvector rotation terms, even if `keig` were increased to the full dimension.

**1. Formulation and cost.** For the current tangential source, absorb the multiplicity into \(b=r/\sqrt2\). Solve
\[
\min_{\lambda,t}t,\qquad
S_1=\begin{bmatrix}Q_1&b\\b^H&t\end{bmatrix}\succeq0,\qquad
Q_m\succeq0\quad(m\ne1).
\]
Then \(t=D\) at optimality. The augmented constraint also enforces \(r\in\operatorname{range}(Q_1)\) when \(Q_1\) is singular.

A useful implementation simplification: minimizing the epigraph log barrier over \(t\) gives \(t=D+\mu\), leaving exactly
\[
\phi_\mu(\lambda)=D(\lambda)-\mu\sum_m\log\det Q_m(\lambda).
\]
Thus you can retain the existing exact derivatives of \(D\), replace the approximate barrier Hessian, and implement feasible Newton path following. This uses the same Schur curvature as dual scaling; structured and low-rank matrix handling are established features of the [DSDP approach](https://www.mcs.anl.gov/hs/software/DSDP/DSDP5-P1289-0905.pdf).

Let \(B=7\cdot5=35\), \(R=16\), \(Z=BR=560\), and \(p=2Z=1120\). Here
\[
n_0=1168,\quad n_1=1152,\quad n_{24}=48,\qquad
\sum_m n_m^2=12{,}653{,}824,\quad
\sum_m n_m^3=11{,}546{,}693{,}632.
\]

Approximate **real-flop counts**, not timings:

| Work per Newton iteration | All 25 blocks | \(m=1\) only |
|---|---:|---:|
| Cholesky factorizations | \(1.5\times10^{10}\) | \(2.0\times10^9\) |
| Exact barrier Hessian contractions below | \(5.6\times10^{11}\)–\(1.1\times10^{12}\) | \(7.1\times10^{10}\)–\(1.3\times10^{11}\) |
| Dense \(1120\times1120\) Newton factorization | \(4.7\times10^8\) | same |

Inverse construction and objective derivatives add roughly another \(10^{11}\) flops for all blocks, or a few \(10^{10}\) for \(m=1\). The contraction ranges reflect exploiting symmetry versus processing every ordered radial pair.

Consequently:

- **Block generation matters more than optimizing the multiplier-system solve.** An all-block feasibility scan is much cheaper than all-block Hessian assembly.
- Do not materialize every coefficient matrix: that would occupy about **227 GB**. Shared factors and block streaming need well below that, approximately sub-GB working storage here.
- Exploit \(U\)'s existing angular block structure. Multiplication by \(U\) costs \(O(Rn^2)\) for a dense matrix operand, rather than \(O(n^3)\).
- Use `scipy.linalg.solve_triangular`/`cho_solve`. `np.linalg.solve(L, ...)` does not exploit triangular structure.

A spectral bundle method is the alternative if many blocks become active and this cost is excessive. It needs retained eigenvector **subspaces**, aggregate information, and adaptive rank—not six independent eigenvalue cuts. Its fast local convergence depends on complementarity and capturing the solution rank; see [Ding–Grimmer](https://arxiv.org/abs/2008.07067).

**2. Exact contractions and algorithm.** Write
\[
P_{bk}=S_kO_bS_k^H,\qquad
A_{1,bk}=-\operatorname{Herm}(P_{bk}U),\quad
A_{2,bk}=-\operatorname{Asym}(P_{bk}U).
\]
Here \(S_k\) selects radial cell \(k\). Both derivatives share the factors
\[
A_{a,bk}=
-\tfrac12[S_k,\ U^HS_k]
\begin{bmatrix}0&c_aO_b\\\bar c_aO_b&0\end{bmatrix}
[S_k,\ U^HS_k]^H,\qquad(c_1,c_2)=(1,-i).
\]
Their rank is at most \(2A\), but **sharing these factors across all 35 weights** is the important saving.

For each included block, compute
\[
X=Q^{-1},\qquad Y=UX,\qquad W=UXU^H.
\]
Use Cholesky solves to obtain \(X\). Let \(M_{kl}=S_k^HMS_l\). Define
\[
T_{bc}^{kl}=\operatorname{tr}(O_bY_{kl}O_cY_{lk}),\qquad
V_{bc}^{kl}=\operatorname{tr}(O_bW_{kl}O_cX_{lk}).
\]
Then the exact Hessian of \(-\log\det Q\), between zones \((b,k)\) and \((c,l)\), is
\[
H_{\rm bar}^{kl}=\frac12
\begin{bmatrix}
\Re(T+V)&\Im(T-V)\\
\Im(T+V)&\Re(V-T)
\end{bmatrix}.
\]
Its gradient is
\[
g_{\rm bar}=
\begin{bmatrix}\Re d\\\Im d\end{bmatrix},
\qquad d_{bk}=\operatorname{tr}(O_bY_{kk}).
\]

NumPy-style assembly, preserving the code’s ordering \(z=bR+k\):

```python
# O.shape == (B, A, A); X, Y, W use the existing angular-major order.
def sub(M, k, l):
    return M.reshape(A, R, A, R)[:, k, :, l]

for k in range(R):
    ii = np.arange(B)*R + k
    d = np.einsum("bij,ji->b", O, sub(Y, k, k))
    g[ii]   += mu*d.real
    g[ii+Z] += mu*d.imag

    for l in range(R):             # use k <= l and transpose for production
        jj = np.arange(B)*R + l
        Tc = sub(Y,k,l) @ O @ sub(Y,l,k)  # batched matrix products
        Vc = sub(W,k,l) @ O @ sub(X,l,k)
        T = np.einsum("bij,cji->bc", O, Tc)
        V = np.einsum("bij,cji->bc", O, Vc)

        H[np.ix_(ii,   jj)]   += .5*mu*(T+V).real
        H[np.ix_(ii,   jj+Z)] += .5*mu*(T-V).imag
        H[np.ix_(ii+Z, jj)]   += .5*mu*(T+V).imag
        H[np.ix_(ii+Z, jj+Z)] += .5*mu*(V-T).real
```

This costs
\[
R^2\sum_m\left(4BA_m^3+2B^2A_m^2\right)
\]
complex multiply-accumulates before symmetry savings. It avoids \(p\) separate matrix solves and \(p^2\) separate low-rank factorizations.

Use the following outer algorithm:

```text
Construct a strictly feasible anchor.
Embed the best smaller-set solution; repair it toward the anchor.
Keep the best fully feasible point as an incumbent.
active = {1}

Repeat:
    Minimize phi_mu over active blocks:
        Assemble D, g_D, H_D using the existing objective formulas.
        Add the exact barrier gradient/Hessian above.
        Equilibrate the Newton system by its diagonal.
        Solve H s = -g, with refinement/adaptive regularization if needed.
        Backtrack until every active Q passes Cholesky and
            phi_mu(lam + alpha*s) <= phi_mu(lam) + .01*alpha*g@s.
        Center before reducing mu; use (-g@s)/mu as the Newton decrement².

    Check every omitted block.
    Add violating blocks, including whole near-zero eigenvalue clusters.
    If blocks were added, repair toward the anchor and recenter.
    Otherwise reduce mu, e.g. by 0.5.

Stop on the requested gap scale AND small SDP KKT residuals.
Certify and compare repaired candidates; return the best one.
```

At exact centering, \(D-D^*_{\rm active}\le\mu\sum_{\rm active}n_m\). A fully feasible candidate therefore has the same gap guarantee for the complete problem. With floating-point centering, **\(\mu\sum n_m\) alone is not a certificate**.

For checking the SDP residuals, put \(y=Q_1^{-1}b\). The corresponding primal matrices are
\[
\mathcal X_1=
\begin{bmatrix}\mu Q_1^{-1}+yy^H&-y\\-y^H&1\end{bmatrix},
\qquad
\mathcal X_m=\mu Q_m^{-1}.
\]
Their multiplier equality residual is \(-\nabla\phi_\mu\).

**Strict feasibility and the reported bound.** There is a better anchor than a shell optimizer. For passive material, choose uniform
\[
L_1=0,\qquad L_2=aI,\quad a>0.
\]
Because \(\operatorname{Asym}U=-\gamma I-\operatorname{Asym}G\),
\[
Q_a=\beta I+a(\gamma I+\operatorname{Asym}G)
\succeq(\beta+a\gamma)I.
\]
For example, \(a=1/\gamma\) gives a comfortably positive anchor. Verify the assembled matrices as well.

Repair the candidate using
\[
\lambda_\alpha=(1-\alpha)\lambda_*+\alpha\lambda_a.
\]
Choose fixed block scales \(s_m\) and a target margin, say \(10^{-9}s_m\); increase \(\alpha\) until every block satisfies it. If certified bounds \(Q_*\succeq-\epsilon_mI\) and \(Q_a\succeq d_mI\) are available, it suffices that
\[
\alpha\ge\max_m\frac{\delta_m+\epsilon_m}{d_m+\epsilon_m}.
\]

To establish an actual numerical margin, factor \(Q_m-\tau_mI=LL^H+E_m\). Then
\[
\lambda_{\min}(Q_m)\ge
\tau_m-\|E_m\|_F-\epsilon_{\rm assembly,m}.
\]
Use bounds on rounding in these residuals for a rigorous certificate; a successful unshifted Cholesky is insufficient.

Finally, avoid under-reporting \(D\) through solve error. For any approximate \(y\), with \(e=b-Q_1y\) and certified \(Q_1\succeq\delta_1I\),
\[
\boxed{\quad
\eta\le 1+
2\Re(b^Hy)-y^HQ_1y+\frac{\|e\|^2}{\delta_1}
\quad}
\]
with rounding allowances on the scalar evaluation. Report this repaired upper value, its margins, multipliers, and convergence status.

**3. Remaining correctness issues.**

- **False convergence and possible objective increases remain.** [Lines 350–398](./research/3d/sphere_zones.py:350) ignore QP status, allow negative `pred` to relax the acceptance test, then terminate on `pred < tol`. This can explain returning something worse than a nested warm start. Require a valid QP solution, positive predicted descent, and KKT-based stopping; retain the best feasible incumbent.
- **The source term remains truncated.** [Line 309](./research/3d/sphere_zones.py:309) uses \(P_zE_L\), whereas the physical projected constraint needs \(E_z=S_L^H\Pi_zE_{\rm physical}\). Precompute rectangular angular overlaps against a converged larger source expansion. Replace `PE` in both \(r\) and its derivatives; the barrier contractions above remain unchanged.
- **The lift/repair anchor is not guaranteed.** [Lines 497–519](./research/3d/sphere_zones.py:497) can overwrite `start` with an infeasible warm start. Even the shell optimizer has no established strict margin or all-\(l\) guarantee. The bisection assumes a feasible endpoint and seeks the wall rather than a prescribed interior margin.
- **Certification is still only for the finite model.** The high-frequency tensor-symbol conditions are absent, and those necessary conditions plus a \(2l_{\max}\) lift would still not prove continuum positivity. A continuum certificate needs control of omitted modes, their coupling, and source tails. Finite-model optimization accuracy cannot resolve that gap.
- **Minor reproducible bug:** plain `--iters 0` returns a two-element diagnostic tuple, but [line 532](./research/3d/sphere_zones.py:532) accesses its third element.

The current file already rejects `full` and saves multipliers, so those audit findings are addressed. Tiny single-thread checks verified the Hessian contractions against dense traces to \(7.1\times10^{-15}\); no large solve was run.