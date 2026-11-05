# Verified SDP bounds at tiny PD margins: literature review for the photonics certifier

2026-11-04. Scope: how the literature proves rigorous floating-point bounds from SDP duals, and what it implies for `certify sparse-ldos` when the provable shift σ is far below the error budget.

## How to read this note

Every claim carries a tag and a confidence.

- **[P-lit]**: proven in the cited source. I read the statement in the source text.
- **[P-here]**: proven in this note. The proof is short and given inline.
- **[O-lit]**: observed numerically in the cited source.
- **[O-repo]**: observed in this repository's docs. I did not rerun it.
- **[H]**: hypothesis. It comes with a falsifier.
- **[abstract only]**: I read only the abstract or a bibliographic record. Treat the detail as unverified.

Confidence is my probability that the claim is true as stated.

The setting, restated from the repo docs. The certifier proves F(y) ≻ 0 on null(L) by counting the negative pivots of a double-double LDL^H witness of fl(K~ − σI) = X D X^H + R. The proof needs (assembly error + shift rounding + ‖R‖)(1 + 4u) < σ (certifier/README.md, "How positivity on null(L) is proven"; docs/certifier-underflow.md). The caller reports these low-loss figures: assembly error about 5e-12 relative, residual about 4e-14, provable σ about 6e-15. The assembly term is then about 800× too large, and the residual term about 7× too large. The solver buys margin by solving with F_0 + εI. That costs about ε·tr X*, and tr X* is 1.05e10 at 2λ and 2.1e10 at 3λ low loss (docs/audit-dossier.md, section 1.2) [O-repo].

## The main result

**Margin has a price floor, and the solver's ε·I is already near that floor in its own metric.** [P-here, confidence 0.95]

Take the dual problem min c^T y subject to F(y) = Σ y_i F_i − F_0 ⪰ 0. Its primal is max tr(F_0 X) subject to tr(F_i X) = c_i and X ⪰ 0. Let w be any direction with Σ w_i F_i ⪰ μW on the subspace that matters, where W ⪰ 0. In sparse-ldos that subspace is null(L), and every feasible X is supported there. For every primal-feasible X:

    c^T w = Σ w_i tr(F_i X) = tr((Σ w_i F_i) X) ≥ μ tr(W X).

So buying margin μ in the metric W costs at least μ · sup over feasible X of tr(W X). That is at least μ tr(W X*). The solver shift εW pays about ε tr(W X_ε). The correction along y_ν is the case W = F_ν. Its trace tr(F_ν X) = c_ν is exact, which is why sparse-ldos needs no R.

Three consequences follow.

1. No choice of direction makes margin cheaper than μ tr(W X*) in a fixed metric W. A strictly feasible direction such as y_ν, or a facial reduction, cannot beat it.
2. Margin gets cheaper only in two ways. One is to need less of it, by shrinking the certifier's error floor. The other is to change W, the metric in which the certifier needs margin, so that tr(W X*) falls.
3. At low loss, tr X* is 1e10, so every unit of required margin costs 1e10 units of objective. Shrinking the error floor is therefore worth more than any other lever.

Jansson, Chaykin and Keil prove the same accounting from the other side: their bound pays d⁻ times an a priori bound on λ_max(X) (section Q1).

## Q1. State of the art in verified SDP bounds

### Jansson, Chaykin, Keil (VSDP), SIAM J. Numer. Anal. 46(1):180–200, 2007

DOI [10.1137/050622870](https://doi.org/10.1137/050622870); author PDF at [tuhh.de](https://www.tuhh.de/ti3/keil/pub/Rebftovisp.pdf). Read in full.

- **Lower bound, Theorem 3.2 [P-lit, 0.97].** Set D_j = C_j − Σ ỹ_i A_ij, take d_j ≤ λ_min(D_j), and take a priori bounds λ_max(X_j) ≤ x̄_j, which may be +∞. If d_j ≥ 0 wherever x̄_j = +∞, then p* ≥ inf{b^T ỹ + Σ_j s_j d_j⁻ x̄_j}. The proof is Lemma 3.1: ⟨D, X⟩ ≥ s · d⁻ · x̄.
  - In our sign convention this reads: any primal-feasible X gives tr(F_0 X) ≤ c^T y + max(0, −λ_min F(y)) · tr X. A trace bound R therefore gives c^T y + δR [P-here, 0.97].
- **Near-singular duals, Algorithm 3.1 [P-lit, 0.97].** If some d_j < 0 and x̄_j = ∞, VSDP re-solves a perturbed problem with C_j(ε) = C_j − ε_j I. It grows ε_j by −2^{k_j} d_j per failure until the defect is PSD or the perturbed dual is infeasible. **This is our ε·I scheme.** VSDP has no cheaper mechanism.
- **Advice on primal bounds [P-lit, 0.9].** The paper recommends +∞ over "unreasonable large bounds", because the sum in (3.7) then overestimates. That is the R trade-off: a loose R costs δR.
- **Results on SDPLIB [O-lit, 0.95].**
  - All 85 problems got a finite rigorous lower bound.
  - The 32 ill-posed problems got an upper bound of +∞, meaning zero distance to primal infeasibility.
  - Median guaranteed relative accuracy was 4.9e-7.
  - Median time of the lower bound relative to the solve was 0.045.
  - The largest problem was thetaG51: m = 6910, one block of 1001, guaranteed accuracy only 0.014.
  - λ_min of the defect is bounded with interval arithmetic and verified eigen-enclosures. The method is dense, O(Σ s_j³).
- **Relevance.** VSDP's sizes are small and its margins large. It shows that the bound-plus-R framing is standard. It gives no tool for margins of 1e-15 relative.

### Neumaier and Shcherbina, Math. Program. 99:283–296, 2004

DOI [10.1007/s10107-003-0433-3](https://doi.org/10.1007/s10107-003-0433-3) [abstract only].

- Safe LP bounds come from a priori bounds on the variables. JCK's Corollary 3.1 credits this paper for the finite-bound case [P-lit via JCK, 0.85].

### Rump, "Verification of positive definiteness", BIT 46:433–452, 2006

DOI [10.1007/s10543-006-0056-1](https://doi.org/10.1007/s10543-006-0056-1); author PDF at [tuhh.de](https://www.tuhh.de/ti3/paper/rump/Ru06c.pdf). Read in full.

- **Theorem 2.3 [P-lit, 0.97].** If floating-point Cholesky of A runs to completion, then λ_min(A) > −‖Δ(A)‖₂. Here Δ_ij = α_ij d_i d_j + M·eta, with α_ij = γ_{s(i,j)+2}, s(i,j) the count of nontrivial products, d_j = ((1 − α_jj)⁻¹ a_jj)^{1/2}, and underflow included. Corollary 2.4 turns this into a test: factor A − cI with c ≥ ‖Δ(A)‖ in rounding to nearest.
- **Cheap bounds on ‖Δ‖ [P-lit, 0.95].**
  - I: γ_{n+1}(1 − γ_{n+1})⁻¹ tr(A).
  - II: an envelope version, γ_{t_j+2} per column.
  - III: Cholesky column counts.
  - The paper recommends van der Sluis power-of-two scaling and minimum degree ordering.
- **What it reaches [O-lit, 0.9].** Harwell–Boeing matrices up to n ≈ 1100, normed to ‖A‖₁ ≈ 1, with λ_min enclosed down to about 1e-10 (nos2, nos7).
- **Corollary 2.9 [P-lit].** It proves "not PD" when Cholesky of A + cI fails.
- **Relevance.** This is an *a priori* bound. It needs no growth, which only holds for PD Cholesky, and it costs about (column count)·u·diag of margin. Our saddle K − σI is indefinite, and its unpivoted LDL^H has growth near 1/σ (docs/certifier-sharpening.md) [O-repo]. So Rump's a priori route does not apply. The repo's a posteriori residual is the right family.

### Rump, "Verification methods", Acta Numerica 19:287–449, 2010

DOI [10.1017/S096249291000005X](https://doi.org/10.1017/S096249291000005X); author PDF at [tuhh.de](https://www.tuhh.de/ti3/paper/rump/Ru10.pdf). I read section 10.8.

- **Sparse verification is open [P-lit as a statement of the field, 0.9].** Section 10.8 says that "for general sparse linear systems such an algorithm is not known, one major open problem". It adds that "already for indefinite symmetric problems, the known approaches may fail". LDL^T-based methods are "only stable with some pivoting, which may … produce significant fill-in".
- **Challenge 10.15.** Verify a general symmetric sparse system with n = 10,000 and condition number 1e10, in binary64, at no more than 10× the cost of the best float solver.
- **A posteriori SPD check [P-lit, 0.9].** With interval evaluation of ΔA = G̃ᵀG̃ − A, PD can be verified "for α/‖A‖ almost of size u". This is the same a posteriori residual as ours, for SPD matrices.
- **Relevance.**
  - Our double-double LDL^H witness of a 628,481-row indefinite saddle with growth 1.5e8 is a working answer to the inertia half of Challenge 10.15. It runs at about 6× the binary64 CPU time [O-repo].
  - I found no published verified-inertia result at this size. Confidence 0.6, because absence is hard to prove.

### Yamamoto, "A simple method for error bounds of eigenvalues of symmetric matrices", Linear Algebra Appl., 2001

DOI [10.1016/S0024-3795(00)00274-3](https://doi.org/10.1016/S0024-3795(00)00274-3) [abstract only, via the [zbMATH/MaRDI review](https://portal.mardi4nfdi.de/wiki/Item:Q5940698)].

- Eigenvalue enclosures come from counting negative eigenvalues of A − (ρ̃ ± δ)I through Cholesky or LDL^T, with an error analysis of the factorization (0.8).
- This is the direct ancestor of inertia-by-shifted-factorization certification.

### Rational rounding and projection to exact certificates

- **Peyrl and Parrilo, Theor. Comput. Sci. 409:269–281, 2008.** DOI [10.1016/j.tcs.2008.09.025](https://doi.org/10.1016/j.tcs.2008.09.025); author PDF at [mit.edu](https://www.mit.edu/~parrilo/pubs/files/PeyrlParrilo-ComputingSumOfSquaresDecompositionsWithRationalCoefficients.pdf). Read.
  - Proposition 8 [P-lit, 0.97]: if Q ⪰ εI, d(Q, Π(Q)) ≤ δ and d(Q, Q̃) ≤ τ in Frobenius norm, with τ² + δ² ≤ ε², then the projection Π(Q̃) onto the affine space is PSD.
  - Assumption 1 requires a strictly feasible Gram matrix. The paper notes that Newton-polytope reduction "can be understood in terms of a facial reduction procedure".
  - In the image (dual) form, with exact base matrices, rounding y alone suffices. Our y is binary64 and therefore already exact.
  - The examples are small (degree 4, 4 variables).
- **Kaltofen, Li, Yang, Zhi, ISSAC 2008, pp. 155–164.** DOI [10.1145/1390768.1390792](https://doi.org/10.1145/1390768.1390792). The journal version is in J. Symbolic Comput., 2012 [abstract only].
  - They turn a numerical SOS, refined by Newton iteration, into an exact rational identity for a nearby rational lower bound (0.75).
- **Magron and Safey El Din.**
  - RealCertify: arXiv [1805.02201](https://arxiv.org/abs/1805.02201), ACM Commun. Comput. Algebra 52(2):34–37, 2018 [abstract only].
  - "On exact Reznick, Hilbert-Artin and Putinar's representations": arXiv [1811.10062](https://arxiv.org/abs/1811.10062), algorithm text read.
  - Algorithm intsos [P-lit, 0.9]. It perturbs f_ε = f − ε t, where t = Σ X^{2α} has Gram matrix I. It solves an SDP for f_ε, rounds, and absorbs the rounding remainder u exactly into the ε coefficients. It succeeds when every ε_α stays ≥ 0, and it requires f in the interior of the SOS cone.
  - **This is the ε·I shift plus "residual < margin", in exact arithmetic.** Its output size is singly exponential in the Newton polytope size.
- **Henrion, Naldi, Safey El Din, J. Symbolic Comput. 104:942–959, 2021.** arXiv [1802.02834](https://arxiv.org/abs/1802.02834) [abstract only].
  - Exact symbolic homotopy handles degenerate feasible sets with no assumptions. It is polynomial-time for fixed n or m, and "cannot compete with numerical routines in practice" (0.9).
- **"Cifuentes, Parrilo and Henrion's exact SOS".** **I could not find this paper.** Two searches turned up no joint paper by these three on exact SOS. The nearest matches are Henrion–Naldi–Safey El Din above and Davis–Papp below. Please check the reference.
- **Davis and Papp, arXiv [2105.11369](https://arxiv.org/abs/2105.11369).** Accepted in SIAM J. Optim. per the arXiv comment [abstract only].
  - A numerically computed dual certificate certifies a full-dimensional cone of WSOS polynomials. Rational certificates then follow "without any rounding or projection steps" (0.8).

### Certifying degenerate SDPs, with no strictly feasible point

- **Monniaux and Corbineau, ITP 2011, LNCS 6898:249–264.** DOI [10.1007/978-3-642-22863-6_19](https://doi.org/10.1007/978-3-642-22863-6_19), arXiv [1105.4421](https://arxiv.org/abs/1105.4421). Method read via ar5iv.
  1. Find a near-kernel integer vector v of B F(ỹ) Bᵀ with LLL.
  2. Add F·v = 0 exactly, which reduces the problem.
  3. Re-solve and iterate down to the dimension of the solution set.
  4. Verify by exact Cholesky.
  - The method is sound because the final check is exact. It is incomplete, and its coefficients get large [P-lit, 0.85].
- **Dostert, de Laat, Moustrou, SIAM J. Optim. 31(2):1433–1458, 2021.** DOI [10.1137/20M1351692](https://doi.org/10.1137/20M1351692), arXiv [2001.00256](https://arxiv.org/abs/2001.00256). Method read via ar5iv.
  - They compute the kernel of each block in high precision and find integer relations with LLL.
  - They add tr(X_i v) = 0 for each rational kernel vector, so the rounded matrices "have no negative eigenvalues". This requires no strict feasibility.
  - The largest rounding system took about 8 hours [O-lit, 0.85].
- **Cohn, de Laat, Leijenhorst, arXiv [2403.16874](https://arxiv.org/abs/2403.16874).** Improved rounding techniques for three-point bounds [abstract only].
- **Sturm, SIAM J. Optim. 10(4):1228–1248, 2000.** DOI [10.1137/S1052623498338606](https://doi.org/10.1137/S1052623498338606), as stated in Sremac–Woerdeman–Wolkowicz, arXiv [1908.04357](https://arxiv.org/abs/1908.04357), Fact 2.2.
  - Forward error = O(backward error^{2^{−sd}}), where sd is the singularity degree [P-lit, 0.9].
  - So a degenerate face turns a 1e-16 residual into a much larger distance. This is why the methods above remove the face exactly instead of buying margin.
- **Permenter and Parrilo, partial facial reduction, Math. Program. 171:1–54, 2018.** arXiv [1408.4685](https://arxiv.org/abs/1408.4685) [abstract only].
  - Facial reduction over DD, SDD or factor-width cones runs as a preprocessing LP or SOCP. It recovers dual solutions (0.85).

### What has been certified (sizes and margins)

| Work | Size | Margin or accuracy | Method |
|---|---|---|---|
| JCK 2007 | m ≤ 6910, block ≤ 1001 | median 4.9e-7 relative; 0.014 on thetaG51 | interval defect, eigen-enclosure, ε re-solves |
| Rump 2006 | n ≈ 1000 sparse SPD | λ_min to about 1e-10 of ‖A‖₁ | a priori Cholesky bound |
| Rump 2010 | n ≤ 15,439 sparse SPD | inclusion error 2e-11 to 1e-3 | Cholesky plus residual |
| Exact rounding (DdLM, MC, PP, intsos) | small to medium; DdLM's largest took about 8 h | exact (margin 0 after kernel removal) | rational arithmetic, LLL |
| This repo, 10λ | saddle 628,481, factor nnz 62.7M | σ 4.6e-10 to 1.9e-8 against proof error 6.9e-13 [O-repo] | double-double inertia witness |

## Q2. The trade-off between ε and bound looseness

1. **The price floor holds [P-here, 0.95].** By the main result above, any margin μ in metric W costs at least μ tr(W X*). A known strictly feasible direction, such as y_ν, the identity, or the trace dual, is one choice of W. It does not escape the floor.
2. **The repo's y_ν correction is the JCK bound with an exact trace [P-here, 0.95].** Raising y_ν by t adds tF_ν and costs c_ν t = t·tr(F_ν X) exactly. That is Theorem 3.2 with W = F_ν and R_W = c_ν, so it needs no separate R proof.
   - The correction applies exactly the margin the certifier needs.
   - The solver's ε, by contrast, must clear the certifier floor with a safety factor. At low loss the provable σ is about ε/170, since 6e-15 at ε ≈ 1e-12.
3. **A certifier-side shift with a proven trace bound adds nothing in sparse-ldos [P-here, 0.85].** The bound would be c^T y + τ R_W after proving F + τW ⪰ 0. That gains only if some W has a smaller tr(W X*) per unit of provable σ than F_ν, and by point 1 the solver could use that W directly. In file mode for G1, R comes from a trace dual (README, "Trace bound"), the same structure.
4. **Changing the metric W is the real second lever [H, 0.5].** The certifier needs margin in its equilibrated coordinates. K~ is a power-of-two congruence S K S, so σI there is σS⁻² in original coordinates.
   - The solver's εI must satisfy ε ≥ σ · max_i S_i⁻² on the rows that bind.
   - A matched shift εS⁻² costs σ tr(S⁻² X*).
   - The gain is max_i(S_i⁻²) · tr X* / tr(S⁻² X*). It could be 1 or 1e3. The saddle couples F to L, so this is only a heuristic for the provable σ.
   - **Falsifier, cheap and offline:** compute that ratio from the stored equilibration S and diag(X*) of an existing low-loss run. Drop the idea if it is below 2.
5. **Facial reduction has nothing to remove here [P-here for the structure, 0.8].**
   - The dual is strictly feasible on null(L), since the certifier checks that F_ν ≻ 0.
   - The primal face, X supported on null(L), is already reduced exactly by the saddle-point and inertia formulation. That formulation is Gould's and Haynsworth's identity (Q4), and it is a primal facial reduction done in exact arithmetic.
   - Large tr X* is not degeneracy. It reflects weak loss, Im χ⁻¹ ≈ 1e-4, in the passivity constraint, which F_ν carries.
   - **Falsifier:** a vector v in null(L) with vᴴF_iv = 0 for every i, including F_ν, would show a degenerate face. A Lanczos run on the pencil would find it.
6. **The known near-null vector buys a second-order margin [P-here for the algebra, 0.85; H for the gain, 0.4].** At a near-optimal dual, F(y) has a small eigenvalue along the primal field z* = (u, P, s). In the saddle, let q be an approximate eigenvector of K for its smallest positive eigenvalue. Let Q = I + (q − e_k)e_kᴴ, which is nonsingular when q_k ≠ 0. Then K' = QᴴKQ has K's inertia (Sylvester). Eliminate k last. Haynsworth gives In(K') = In(K_rest) + In(s), with s = qᴴKq − rᴴ K_rest⁻¹ r and r = (Kq)_rest.
   - Certify In(K_rest) at a shift σ_rest set by the spectral gap, which is large.
   - Certify a second count at −τ, which bounds ‖K_rest⁻¹‖ ≤ 1/min(σ_rest, τ).
   - Then s ≥ qᴴKq − ‖r‖²/min(σ_rest, τ).
   - The margin needed along q drops from first order (‖E‖) to ‖r‖²/gap plus the error in the scalar qᴴKq. This only works if K is assembled in double-double, because qᴴKq inherits the assembly error at first order.
   - **Falsifier:** count pivots at σ, 10σ and 100σ with `examples/shift_probe.rs` on a failing low-loss dual. If the count rises by more than one or two within 100σ, there is no gap, and a one-vector deflation gains nothing.

## Q3. Extended-precision assembly and residuals

- **Compensated dot products [P-lit, 0.95].** Ogita, Rump and Oishi, "Accurate sum and dot product", SIAM J. Sci. Comput. 26(6):1955–1988, 2005 ([author PDF](https://www.tuhh.de/ti3/paper/rump/OgRuOi05.pdf); DOI not checked).
  - Proposition 5.5, Dot2: |res − xᵀy| ≤ eps|xᵀy| + γ_n²|xᵀ||y|. It costs 25n − 7 flops, or 6n − 3 with FMA and ADD3.
  - Proposition 5.11, DotK: the second term becomes γ_{4n−2}^K |xᵀ||y|. It costs fewer than (12K + 7)n flops.
  - So assembling F(y) entries, or residual entries, with Dot2 gives an error budget of order u²‖·‖. The cost is 3× (with FMA) to 12× a plain dot product.
- **Interval or directed rounding for the defect [P-lit via JCK, 0.9].** VSDP computes D = C − Σ ỹ_i A_i with interval arithmetic or monotonic rounding. It is not extended precision, so its defect error stays O(u)·Σ|ỹ_i||A_i|, our 5e-12 problem.
- **Factorization in binary64, residual only extended.**
  - For SPD Cholesky this is classical and works. The backward error is about u|G||G|, with no growth, and PD can be verified "for α/‖A‖ almost of size u" (Rump 2010, section 10.8) [P-lit, 0.9].
  - For our unpivoted indefinite LDL^H the binary64 backward error is about u × growth. That came to 1.56e-8 at 7λ, about the size of σ [O-repo, docs/certifier-sharpening.md].
  - An extended-precision residual measures that error exactly, but it cannot shrink it. The factorization itself has to carry more precision.
  - The repo's double-double witness costs 6× binary64 CPU, and its residual 2–3× [O-repo].
  - Mixed-precision iterative refinement (Carson and Higham, SIAM J. Sci. Comput. 40(2):A817–A847, 2018, DOI [10.1137/17M1140819](https://doi.org/10.1137/17M1140819)) improves solves. It does not improve a factorization's backward error, which is what the inertia count rests on [P-here, 0.85].
- **No floor from the instance data in sparse-ldos [P-here, 0.9].** Every spec value is binary64 by definition (README, sparse-ldos Inputs). Exact or double-double assembly therefore leaves only u²-level error.
  - The derived coefficients (χ⁻¹, a_j, b_j, φ) are computed with rounding. They need double-double evaluation with an error of about u², which `Coefs` in `dense_assemble.rs` already bounds in binary64.
  - In file mode, decimal parsing adds u|v| per value. Parsing decimals straight to double-double, or to rationals, removes that.
- **Extended-precision SDP solvers.**
  - Nakata, SDPA-GMP/-QD/-DD, CACSD 2010 pp. 29–34 ([dblp](https://dblp.org/rec/html/conf/cacsd/Nakata10)) [abstract only].
  - Mohammadisiahroudi, Augustino, Sampourmahani, Terlaky, iterative refinement for SDO with quadratic convergence, arXiv [2312.11253](https://arxiv.org/abs/2312.11253) [abstract only].
  - These matter once the certifier floor is gone. The binding term then becomes how far the solver's y is from PSD in the near-null direction.

## Q4. Inertia certification of PSD on a subspace

- **The identity is published [P-lit, 0.97].** Gould, Math. Program. 32:90–99, 1985, DOI [10.1007/BF01585660](https://doi.org/10.1007/BF01585660) ([PDF](https://www.numerical.rl.ac.uk/media/people/nick-gould/Goul85_mp.pdf)).
  - Lemma 3.4: for A of full row rank t, In(K) = In(ZᵀHZ) + (t, t, 0).
  - Theorem 2.1: a strong minimizer of the equality QP exists if and only if k₋ = t and k₀ = 0.
  - Haynsworth, Linear Algebra Appl. 1:73–81, 1968, DOI [10.1016/0024-3795(68)90050-5](https://doi.org/10.1016/0024-3795(68)90050-5), gives the general Schur-complement additivity.
  - The certifier's rank-deficient form, (r, r, m_c − r), follows from the same lemmas. A reviewer has already checked it (docs/certifier-sharpening.md) [O-repo].
- **The Debreu/Finsler direction [P-here, 0.95].** If F + ρLᴴL ≻ 0 for some ρ, then F ≻ 0 on null(L). The trivial direction suffices for a proof.
  - Chabrillac and Crouzeix, "Definiteness and semidefiniteness of quadratic forms revisited", Linear Algebra Appl. 1984 ([MaRDI](https://portal.mardi4nfdi.de/entity/Q799766)), develop Schur-complement criteria for definiteness on a null space [abstract only; volume and pages not checked].
- **Inertia counts as eigenvalue proofs:** Yamamoto 2001 above, and Bunch and Kaufman's title, "Some stable methods for calculating inertia…", Math. Comp. 31(137):163–179, 1977, DOI [10.1090/S0025-5718-1977-0428694-0](https://doi.org/10.1090/S0025-5718-1977-0428694-0).
- **I found no published rigorous floating-point inertia certificate of a KKT matrix with an a posteriori double-double residual.** Confidence 0.55.
- **Pitfalls as σ → 0:**
  1. **Growth is of order ‖L‖²/σ [P-lit, 0.85].** Gill, Saunders and Shinnerl, SIAM J. Matrix Anal. Appl. 17(1):35–46, 1996, DOI [10.1137/S0895479893252623](https://doi.org/10.1137/S0895479893252623).
     - Results 4.1 and 4.2: LDLᵀ of a quasidefinite [[H, Aᵀ], [A, −G]] is stable for every permutation if ω(K) = max{‖AᵀG⁻¹A‖, ‖AH⁻¹Aᵀ‖}/‖K‖ is not too large.
     - In K − σI, G = σI, so ω is about ‖LᴴL‖/σ. That matches the repo's growth of about 1/σ [O-repo].
     - They used regularization of 1e-3 to 1e-5 because "smaller values leave little room for the LDLᵀ factorization to be stable".
  2. **The λ-block shift can be decoupled from σ [P-here, 0.9].** Take K_δ = [[F − σI, Lᴴ], [L, −δI]]. If K_δ has n positive eigenvalues, then F − σI + LᴴL/δ ≻ 0 by Haynsworth, so F ≻ σI on null(L). This holds for any δ > 0.
     - Growth then scales as 1/δ instead of 1/σ.
     - The limit is Finsler's threshold: F + LᴴL/δ must still be PD.
     - The repo's λ-row scaling experiment is exactly this. It found the threshold near 6e-8 at 7λ [O-repo].
  3. **Counts at tiny σ are unreliable.** The repo already treats counts as non-evidence and proves only with the witness. A miscount at σ_min costs completeness only (shift-selection review, finding 1) [O-repo].
  4. **Weyl is global.** One small eigenvalue forces σ below it for the whole matrix. The deflation in Q2 point 6 is the standard remedy.

## Q5. Sparse LDL^T, growth and rigorous residuals

- **Quasidefinite matrices are strongly factorizable [P-lit, 0.95].** Vanderbei, SIAM J. Optim. 5(1):100–113, 1995, DOI [10.1137/0805005](https://doi.org/10.1137/0805005) ([preprint](https://vanderbei.princeton.edu/tex/myPapers/sqd6.pdf)). If K = [[−E, Aᵀ], [A, F]] with E, F ≻ 0, every symmetric permutation has an LDLᵀ factorization. Stability is bounded by the GSS ω above.
  - Our K − σI is not quasidefinite, because the F block is PD only on null(L). The β·(EᴴL + LᴴE) congruence supplies the diagonal that the unpivoted factorization needs (README).
- **Bunch–Kaufman and bounded variants.**
  - Ashcraft, Grimes and Lewis, SIAM J. Matrix Anal. Appl. 20(2):513–561, 1998, DOI [10.1137/S0895479896296921](https://doi.org/10.1137/S0895479896296921) [abstract only].
  - Bunch–Kaufman factor entries are not bounded independently of κ(A). Their bounded variants fix that for dense matrices, and they conclude that Bunch–Kaufman "cannot be rescued effectively in the sparse case" (0.75).
  - 2×2 pivots are compatible with a Sylvester count, because the sign of a 2×2 block follows from its exact determinant.
- **Supernodal pivoting plus perturbation.**
  - Schenk and Gärtner, ETNA 23:158–179, 2006 ([abstract](https://etna.math.kent.edu/vol.23.2006/pp158-179.dir/abstr158-179.pdf)), use Bunch–Kaufman pivoting restricted to supernodes, pivot perturbation and weighted matchings [abstract only].
  - Li and Demmel, SC98 ([paper page](https://portal.nersc.gov/project/sparse/xiaoye-web/SC98/sc98.htm)), use static pivoting with tiny pivots replaced by √ε‖A‖, according to the [SuperLU FAQ](https://portal.nersc.gov/project/sparse/superlu/faq.html), followed by iterative refinement [abstract only].
- **How these interact with a rigorous residual [P-here, 0.9].**
  - A perturbed or static pivot factors K + E. The residual check sees E in full, so the bound stays sound.
  - A perturbation of √u‖K‖ ≈ 1e-8 destroys any proof at σ < 1e-8. Static pivoting with perturbation is therefore incompatible with small-σ certificates.
  - Pivoting that bounds growth (Bunch–Kaufman, rook) would let a binary64 witness work. Its cost is dynamic fill and delayed pivots in a supernodal code.
  - With the double-double witness, the growth term is u_dd² × growth. That came to about 3e-22 at 10λ [O-repo], so growth is not the binding term today.

## Q6. Ranked changes for the certifier

The ranking is by expected margin gained per unit of engineering effort, at the low-loss operating point (σ ≈ 6e-15, assembly about 5e-12, residual about 4e-14).

1. **Assemble K~ exactly, and apply the shift exactly.**
   - The change:
     - Compute every entry of F(y), the β·L terms and the diagonal with TwoProduct and TwoSum (Dot2), and store it as double-double.
     - Evaluate the derived coefficients (χ⁻¹, a_j, b_j, φ, y_ν κ) in double-double with u²-level bounds.
     - Form H = K~ − σI in double-double, so the shift rounding is 0.
     - Make the residual subtract the double-double H.
   - **Expected gain:** the assembly term falls from about 5e-12 to about u² × cancellation, below 1e-25 relative. Today that term is 800× σ, so without this change nothing else matters [H, 0.8].
   - **Effort:** low to medium. The assembly is entrywise. `coefficients_are_within_their_bounds_in_exact_arithmetic` already gives the exact-rational test pattern.
   - **Falsifier:** recompute a sample of K~ rows in exact rationals and compare with the double-double values. Drop the change if the error is not below 1e-20 relative. A second check: if, after the change, the double-double count at σ = 6e-15 shows an inertia excess, the true eigenvalue is below 6e-15 and the dual needs correction anyway.
2. **Compensate the residual evaluation.**
   - The change: sum the low parts with TwoSum, or use DotK with K = 3 per entry.
   - **Expected gain:** the evaluation term γ_{6N+16}(2N + 8)uM is quadratic in N with u² in front, and the sharpening doc says it dominates [O-repo]. It falls to about γ³-level, many orders of magnitude, if that term is most of the 4e-14 [H, 0.65]. The doc estimates TwoSum-on-low alone at about 2×, so DotK is the safer choice.
   - **Effort:** low. It is one routine plus its derivation, and `sparse_dd_residual.rs` already checks entries in exact rationals.
   - **Falsifier:** split the 4e-14 into ρ(|R̃|) and the err term with `examples/sparse_breakdown.rs`. If ρ(|R̃|) dominates, the true backward error of the double-double factorization is the floor. The next step would then be a triple-double witness, or bounded pivoting.
3. **Measure the cost-optimal shift metric before changing the solver.**
   - The change: compute max_i(S_i⁻²) · tr X* / tr(S⁻² X*) from an existing low-loss run. If it is large, solve with C += εS⁻²; Q2 point 4 gives the reasoning.
   - **Expected gain:** the ratio itself, which is unknown and possibly 1 [H, 0.5].
   - **Effort:** the measurement takes an hour. The solver change is one diagonal.
   - **Falsifier:** the ratio is below 2, or the provable σ for a weighted-shift dual does not track σ·min S⁻².
4. **Second-order deflation of the near-null eigenvector** (Q2 point 6).
   - **Expected gain:** the margin needed along that vector falls from first order to second order, ‖r‖²/gap. This matters only after change 1, and only if one eigenvalue sits alone near zero [H, 0.4].
   - **Effort:** medium to high. It needs two certified inertia counts of K_rest, double-double products Kq, a scalar sign proof and new trusted code.
   - **Falsifier:** shift_probe counts at σ, 10σ and 100σ. More than two eigenvalues within 100σ means there is no gap.
5. **Higher-precision dual polishing** (SDPA-DD, or iterative refinement for SDO).
   - **Expected gain:** once changes 1 and 2 remove the certifier floor, ε can fall until the solver's own dual infeasibility binds. Each 10× in ε is 10× less looseness, which is ε·tr X* ≈ 0.01 to 0.03 at ε ≈ 1e-12 [H, 0.5].
   - **Effort:** high.
   - **Falsifier:** after changes 1 and 2, find the smallest ε whose dual certifies without correction. If the y_ν correction already absorbs the solver error for less than ε·tr X*, polishing gains nothing.
6. **Bounded-growth pivoting, or a quasidefinite λ-block δ decoupled from σ.**
   - **Expected gain:** about zero at present. The double-double growth term is about 1e-22 [O-repo].
   - **Effort:** high.
   - **Falsifier:** the double-double ρ(|R̃|) at the low-loss σ exceeds σ/10.
7. **Facial reduction, or a certifier-side trace-bound shift.**
   - **Expected gain:** none. The dual is strictly feasible on null(L). The y_ν correction is already the exact-trace JCK bound (Q2 points 2, 3 and 5).
   - **Falsifier:** a vector in null(L) annihilated by every F_i, or a direction W with tr(W X*) per unit of provable σ below that of F_ν.

## Sources I could not read in full

These details are unverified, and the claims above that rest on them are tagged [abstract only].

- Kaltofen–Li–Yang–Zhi
- Cohn–de Laat–Leijenhorst
- Ashcraft–Grimes–Lewis
- Yamamoto
- Chabrillac–Crouzeix
- Nakata
- Mohammadisiahroudi et al.
- Neumaier–Shcherbina
- Schenk–Gärtner
- Li–Demmel
- Davis–Papp
- Permenter–Parrilo
- RealCertify (the companion JSC paper's algorithm text was read)
