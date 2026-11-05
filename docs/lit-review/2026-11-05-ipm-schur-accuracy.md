# Schur-solve accuracy near a degenerate SDP optimum: literature review

2026-11-04. Scope: the five questions in the brief. It does not repeat
`docs/inner-solve-prior-art.md` (low-rank, ALM, first-order) or the
matrix-free and HODLR results in `docs/schur-step-lab.md`.

## How to read this

- Tags on sources: **[full]** means the full text was read this session.
  **[abstract]** means only the abstract (Crossref or arXiv) was read.
  **[secondary]** means the claim comes from another paper that describes it.
  Three sub-readers fetched and quoted most papers. I re-checked the
  load-bearing quotes against the downloaded text (AHO, SMCP, Jansson et al.,
  Rump, Sturm, Carson and Higham, Higham and Mary).
- Each claim says whether a paper **proves** it or only **observes** it, and
  carries a confidence. "Derived" means my own reasoning from a cited formula.
- Downloaded texts are in
  `/tmp/scratch/papers/`.

## Short answer

The Schur matrix of HKM and NT methods is proven to become ill-conditioned at
least like 1/μ near any optimum with m > r(r+1)/2, where r = rank X*. With
primal degeneracy the same formula allows up to 1/μ². The fp64 Cholesky loses
digits in proportion to the condition number of the diagonally scaled Schur
matrix. Classical refinement then stops once that condition number times u
approaches 1, which matches our 2λ stall.

The literature offers three ways past this:

1. Run a Krylov method (preconditioned CG or GMRES) on the true Newton
   operator, with the fp64 Cholesky factor as the preconditioner. SeDuMi does
   this, and Carson and Higham show it converges well past κ·u = 1.
2. Avoid forming the Schur matrix at all: QR on the augmented system, or
   Gauss–Newton. This fixed exactly our failure in Andersen, Dahl and
   Vandenberghe's tests, but costs far too much at our sizes.
3. Use more precision throughout: SDPA-GMP/QD/DD, SDPB. This costs 10–1000×.

No published method runs an SDP IPM in fp64 and switches precision only for
the last iterations. For certification, Jansson et al. give the rigorous
bound formula. Our margin floor comes from representing y in fp64, and a
double-double y plus a polish step removes it (derived, confidence 0.7).

## Q1. Why the Schur matrix becomes ill-conditioned

### What is proven

- **Alizadeh, Haeberly, Overton 1998** [full]. "Primal-dual interior-point
  methods for semidefinite programming: convergence rates, stability and
  numerical results." SIAM J. Optim. 8(3):746–768. DOI 10.1137/S1052623496304700.
  https://cs.nyu.edu/overton/papers/pdffiles/pdsdp.pdf
  - On the central path, the XZ (HKM), NT and XZ+ZX methods share one Schur
    matrix, M = (1/μ)·A(X ⊛ X)Aᵀ. *Proves.* (§4)
  - Theorem 4.1: under dual nondegeneracy, μM converges to a matrix of rank
    r(r+1)/2. *Proves.*
  - Theorem 4.2: if m > r(r+1)/2 > 0, cond(M) ≥ c/μ. *Proves.* Confidence 0.95.
  - For LP under nondegeneracy and strict complementarity, cond(M) stays
    bounded. SDP differs because m usually exceeds r(r+1)/2. *States as known.*
  - Their equation (4.3) splits μM = C₁D₁C₁ᵀ + C₂D₂C₂ᵀ + C₃D₃C₃ᵀ. The
    diagonal entries are λᵢλⱼ: order 1 for both indices in range(X*), order μ
    for one index in each, order μ² for both in the null space of X*.
    - **Derived.** Primal nondegeneracy means [C₁ C₂] has full row rank. Then
      λ_min(μM) is of order μ, so cond(M) is Θ(1/μ). Without primal
      nondegeneracy, λ_min(μM) can fall to order μ², so cond(M) can reach
      1/μ². Confidence 0.75.
    - **Derived.** The constant in front includes the spread of the nonzero
      eigenvalues of X*, squared, because D₁ has entries λᵢλⱼ. Confidence 0.7.
  - Stability (§5): "in our original implementations we observed numerical
    instability leading to significant loss of primal feasibility near a
    solution." Mathematically equivalent formulas for ΔX and Δy behave very
    differently, and the choice decides how much primal feasibility survives.
    *Observes.* This is our primal crawl.
  - Table 4, θ-function with n = 20: the XZ (HKM) and NT Schur Cholesky
    "fails ... positive definite in exact arithmetic but may be numerically
    indefinite" in 22–25% of runs. AHO, which uses LU, never fails. XZ+ZX
    reaches feasibility 1e-13.8; XZ and NT reach 1e-12.6. *Observes.*
- **Todd, Toh, Tütüncü 1998** [abstract]. "On the Nesterov–Todd direction in
  semidefinite programming." SIAM J. Optim. 8(3):769–796. DOI 10.1137/S105262349630060X.
  - The abstract compares directions and calls NT more robust.
  - AHO's §5 credits this paper with showing that "high accuracy is
    achievable" when ΔX and Δy are computed by the right formulas [secondary].
- **Gu 2000** [abstract]. "Primal-dual interior-point methods for semidefinite
  programming in finite precision." SIAM J. Optim. 10(2):462–502. DOI 10.1137/S105262349731950X.
  - Block Gaussian elimination uses "block pivots that are close to singular
    near the optimal solution."
  - The methods "could be numerically stable if certain coefficient matrices
    associated with the iterations are well-conditioned, but are unstable
    otherwise."
  - The analysis explains why AHO is more stable, and says the least-squares
    variants give no more accuracy in general. *Proves (error analysis).*
- **Nayakkankuppam, Overton 1999** [full]. "Conditioning of semidefinite
  programs." Math. Program. 85:525–540. DOI 10.1007/s101079900060a.
  - Under strict complementarity and nondegeneracy, the SDP solution moves
    Lipschitz-continuously with the data, with an explicit bound. *Proves.*
  - Our problem is close to failing those hypotheses, so this bound gives no
    useful constant here (derived, 0.6).
- **Sturm 2000** [abstract]. "Error bounds for linear matrix inequalities."
  SIAM J. Optim. 10(4):1228–1248. DOI 10.1137/S1052623498338606.
  - Iterates violating the constraints by ε lie within O(ε^(2^-d)) of the
    solution set, where d is the degree of singularity. *Proves.*
  - For bounded ε-optimal sequences the same holds with k, the singularity
    degree of the optimal set. *Proves.*
  - Without strict complementarity, an fp64 residual of 1e-16 can therefore
    leave a forward error of order 1e-8 (d = 1) or 1e-4 (d = 2).
- **Sremac, Woerdeman, Wolkowicz 2021** [full]. "Error bounds and singularity
  degree in semidefinite programming." SIAM J. Optim. 31(1):812–836, arXiv
  1908.04357. (The brief's arXiv 1712.08765 is a different paper.)
  - Restates Sturm's bound. *Proves* lower bounds on the forward error along
    central-path-type sequences.
  - Observes: an n = 5 SDP where SDPT3 reaches backward error 5.5e-12 with
    forward error 9.2e-2.
- **Halická, de Klerk, Roos 2002** [abstract]. "On the convergence of the
  central path in semidefinite optimization." SIAM J. Optim. 12(4):1090–1099.
  DOI 10.1137/S1052623401390793.
  - Without strict complementarity, the central path can converge to an
    optimum other than the analytic center of the optimal set. *Proves* by
    counterexample.
  - So the limit point that the IPM approaches is itself less well defined.
- **Kruk, Muramatsu, Rendl, Vanderbei, Wolkowicz 2001** [full, preprint].
  "The Gauss–Newton direction in semidefinite programming." Optim. Methods
  Softw. 15(1):1–28. DOI 10.1080/10556780108805808.
  https://www.math.uwaterloo.ca/~hwolkowi/henry/reports/gnsdp.pdf
  - Theorem 2.3: the Gauss–Newton Jacobian has full rank at the optimum.
    This needs unique primal and dual optima (nondegeneracy) plus strict
    complementarity. *Proves.*
  - The symmetrization and block elimination behind HKM and NT are what make
    their Newton systems singular in the limit (also Doan, Kruk, Wolkowicz
    2012, below).

The brief names "Kruk and Wolkowicz" as a separate source. The Kruk and
Wolkowicz work found is the Gauss–Newton line above and the 2012 follow-up
below. No separate Kruk–Wolkowicz paper on HKM/NT stability turned up.

### What is observed

- **Toh 2004** [full preprint; tables read from page images by a sub-reader].
  "Solving large scale semidefinite programs via an iterative solver on the
  augmented systems." SIAM J. Optim. 14(3):670–698. DOI 10.1137/S1052623402419819.
  https://optimization-online.org/wp-content/uploads/2003/01/596.pdf
  - theta2, a nondegenerate and strictly complementary problem: κ(M) "grows
    like 3 × 10⁴/μ." It goes from 1.4e12 to 4.5e14 while μ falls from 2.8e-8
    to 1.7e-13. *Observes.*
  - qap6, which is nearly primal degenerate: κ(M) is 1.7e20 to 2.0e21. Toh's
    reduced augmented matrix also reaches 1e18. *Observes.*
  - Theorem 2.4 *proves* that the reduced augmented system has bounded
    condition, but only under nondegeneracy plus strict complementarity, and
    only for NT. Remark (a) says it does not carry over to HKM.
- **Our data.** The rate rule above needs gap and condition number per
  iteration, which are not logged together yet.
  - cond(M) at 1λ is 7.4e11 at iteration 59 and 6.4e13 at iteration 61
    (`docs/schur-step-lab.md`). That is an 86-fold rise in two iterations.
  - It reads as 1/μ² if μ fell by about 9× over those two iterations, or as
    1/μ if μ fell 86×. Confidence 0.5 that it is 1/μ².

### What this means for our instance

- **Derived, confidence 0.6.** The band of S(y*) eigenvalues at 1e-10..1e-9
  relative behaves like extra null directions while μ is above it. As μ falls
  through the band, the matching X eigenvalues shrink like μ/sᵢ, the
  effective rank of X falls, and M gains small eigenvalues.
  - At 1λ there are 138 S eigenvalues below 1e-6. While the effective rank r
    is about 80 or more, r(r+1)/2 exceeds m = 3,201, and AHO's lower bound
    does not apply.
  - So cond(M) would rise sharply once μ drops below the band, the regime
    where we see the digits go.
  - Falsifier: log cond(M), μ and the count of X eigenvalues above μ per
    iteration at 1λ. A smooth 1/μ curve with no knee near the band refutes
    this.
- **Derived, confidence 0.8.** tr X* = 1e10 means the dual is close to losing
  its Slater point.
  - Drusvyatskiy and Wolkowicz (Theorem 3.3.1) identify the distance to
    infeasibility with Renegar's condition measure.
  - A large X* also inflates the C₁D₁C₁ᵀ term of M by the spread of X*'s
    eigenvalues.
  - Both effects scale with problem size, which matches "the repro needs
    size, not only low loss" in `docs/l1-ldos-route.md`.

## Q2. Remedies

### Avoid forming M, or use better formulas

- **Andersen, Dahl, Vandenberghe 2010** [full]. "Implementation of
  nonsymmetric interior-point methods for linear optimization over sparse
  matrix cones." Math. Program. Comput. 2:167–201. DOI 10.1007/s12532-010-0016-2.
  - SDPLIB control6 has a dual degenerate solution. On it, csdp, sdpa, sdpt3,
    sedumi and their own explicit-Schur variant m1 "all stop prematurely
    because the Cholesky factorization of the Schur complement matrix fails
    near the solution."
  - Their m2 variant uses QR on the augmented system and "solves the problem
    to a high accuracy": DIMACS err1 1e-13 against 1.6e-7 for m1. *Observes.*
  - They also write: "In semidefinite programming, the loss of stability in
    forming H is more severe than in linear programming."
  - Cost: they call the augmented approach "rarely practical in general
    semidefinite programming because of its high cost."
  - This is our failure mode and the textbook fix. Forming M = ÃÃᵀ squares
    the condition of Ã (derived, 0.85).
- **Doan, Kruk, Wolkowicz 2012** [full, preprint]. "A robust algorithm for
  semidefinite programming." Optim. Methods Softw. 27(4-5):667–693. DOI 10.1080/10556788.2011.610456.
  - Gauss–Newton with preconditioned CG, without forming a Schur matrix.
  - With strict complementarity failing (n = 50, m = 1,000), their solver
    reaches RelZXnorm 1.3e-12 against SDPT3's 3e-8, at 4.7× the time. *Observes.*
  - Cost: least-squares systems with n² rows, tested only at n ≤ 100.
- **Wolkowicz 2004** [abstract]. "Solving semidefinite programs using
  preconditioned conjugate gradients." Optim. Methods Softw. 19(6):653–672.
  - Uses "one single, well-conditioned, overdetermined bilinear equation."
  - Crossover to affine scaling gives quadratic convergence and exact primal
    and dual feasibility.
  - Tested only on Max-Cut.
- **Kruk et al. 2001** (Q1). The reduced Gauss–Newton condition number "stays
  bounded" under nondegeneracy plus strict complementarity. *Proves.*
  - Equipartition problems with no Slater point: reduced Gauss–Newton reaches
    primal feasibility 2e-14 against AHO's 7e-4. *Observes.*
  - Their own words on cost: "The efficient calculation of our GN direction is
    still an open problem."
- **Verdict for us.** These are diagnostics at 0.5λ–1λ at most.
  - At 1λ, Ã has about 5e6 real rows by 3,201 columns. That is 128 GB and
    about 1e14 flops of QR: one pod-hour, out of reach on the desktop.
  - Confidence 0.85 that none of these scale past 2λ.

### Krylov refinement with the Cholesky factor as preconditioner

- **Sturm 2002** [full]. "Implementation of interior point methods for mixed
  semidefinite and second order cone optimization problems." Optim. Methods
  Softw. 17(6):1105–1154. DOI 10.1080/1055678021000045123.
  https://optimization-online.org/wp-content/uploads/2002/08/518.pdf
  - SeDuMi factors the Schur matrix with a modified Cholesky that skips
    pivots or adds to the diagonal. "We have replaced the residual correction
    procedure by the P-CG method," preconditioned by that factor, with at
    most about 25 iterations.
  - The paper names "ill-conditioning in AΠAᵀ when the optimum is approached"
    as the cause of large factor entries.
  - It also stores iterates in product form, because "it is impossible to
    compute ... accurately, if the computations are based on the floating
    point representation of a near optimal z." *Design statements, no
    accuracy proof.*
- **Carson, Higham 2017** [full]. "A new analysis of iterative refinement and
  its application to accurate solution of ill-conditioned sparse linear
  systems." SIAM J. Sci. Comput. 39(6):A2834–A2856. DOI 10.1137/17M1122918.
  https://eprints.maths.manchester.ac.uk/2604/3/17m1122918.pdf
  - GMRES-IR preconditioned by the computed LU factors converges for κ up to
    about 1/u, with κ(Û⁻¹L̂⁻¹A) ≈ 1 + κ(A)u. *Proves*, assuming the
    preconditioned matrix-vector product and the residual use precision u².
  - Experiments with double factors and quad residuals: "GMRES-IR can converge
    to a relative error of order n^(1/2) u even when κ∞(A) is orders of
    magnitude larger than u⁻¹ (in this test, κ∞(A) = 1.6·10^18)." Standard
    refinement diverges there. *Observes*, at n = 100.
- **Carson, Higham 2018** [full]. "Accelerating the solution of linear systems
  by iterative refinement in three precisions." SIAM J. Sci. Comput.
  40(2):A817–A847. DOI 10.1137/17M1140819.
  - Classical refinement (LU-IR) contracts only if about 3n·u_f·cond(A) is
    below 1. *Proves.*
  - GMRES-IR can hold for κ above 1/u_f. *Proves.*
  - Our 2λ stall is the LU-IR limit (derived, 0.75).
- **Higham, Pranesh 2021** [full, preprint]. "Exploiting lower precision
  arithmetic in solving symmetric positive definite linear systems and least
  squares problems." SIAM J. Sci. Comput. 43(1):A258–A277. DOI 10.1137/19M1298263.
  - Cholesky-preconditioned GMRES-IR. To stop Cholesky breaking down, shift by
    a multiple of diag(A) rather than of I. *Proves.*
  - CG in place of GMRES "with little change" in iterations, without the
    guarantee. *Observes.*
- **Higham, Mary 2022** [full]. "Mixed precision algorithms in numerical
  linear algebra." Acta Numerica 31:347–414. DOI 10.1017/S0962492922000022.
  - "With such a stable LU factorization, the convergence condition ...
    reduces to κ(A)u ≪ 1." *Proves.*
  - GMRES-IR with a little u² work "is possible to solve Ax = b to full
    accuracy even if A is numerically singular!" *Proves*, under the five-
    precision theorem.
- **Demmel 1989** [full]. "On floating point errors in Cholesky." LAPACK
  Working Note 14. https://www.netlib.org/lapack/lawnspdf/lawn14.pdf
  - Cholesky's accuracy and its success depend on κ of the unit-diagonal
    scaled matrix, which can be far below κ(M). "Nothing is gained by
    scaling" explicitly, because Cholesky already behaves this way. *Proves.*
  - So the cond(M) of 1e13–1e15 we log may overstate the factor's trouble. We
    need the scaled number.
- **Demmel, Hida, Kahan, Li, Mukherjee, Riedy 2006** [full, LAWN 165].
  "Error bounds from extra-precise iterative refinement." ACM TOMS
  32(2):325–351. DOI 10.1145/1141885.1141894.
  - Reliable for κ < 1/(max(10, √n)·ε). *Proves.*
  - Beyond that bound it still succeeded in 96.4% of tests, and reported
    failure in 3.4%. *Observes.*
- **Cost for us.** One PCG iteration costs one operator application: the two
  GEMMs and two K products that a refinement step costs now. That is about
  7.7 s at 2λ on the pod.
  - Payoff: the defect stays near the fp64 operator floor (4e-12 at 1λ) past
    gap 2e-4.
  - Confidence 0.55. It fails if the hard subspace holds hundreds of
    directions; Schur-lab oracle deflation needed about 200 at 1λ for the
    unpreconditioned M.

### Primal-dual regularization

- **Friedlander, Orban 2012** [full]. "A primal-dual regularized
  interior-point method for convex quadratic programs." Math. Program.
  Comput. 4(1):71–107. DOI 10.1007/s12532-012-0035-2.
  - ‖K⁻¹‖ ≤ 1/min(ρ, δ) for the regularized KKT matrix. *Proves.*
  - The regularization is exact for LP (Q = 0) with small ρ; for QP it holds
    only under extra conditions. *Proves.*
  - Scope is LP and QP only, with parameters floored at 1e-8.
- **Altman, Gondzio 1999** [abstract]. "Regularized symmetric indefinite
  systems in interior point methods for linear and quadratic optimization."
  Optim. Methods Softw. 11(1-4):275–302. DOI 10.1080/10556789908805754.
  - Dynamic primal and dual regularization turns the KKT system quasidefinite.
    LP and QP only.
- **Pougkakiotis, Gondzio 2022** [full]. "An interior point-proximal method of
  multipliers for linear positive semi-definite programming." J. Optim.
  Theory Appl. 192:97–129, arXiv 2010.14285.
  - Convergence and polynomial complexity for the regularized SDP IPM,
    assuming Slater for both problems. *Proves.*
  - No experiments. "Better conditioned" is asserted without proof or
    measurement.
- **Verdict.** Regularizing the Schur system itself changes dy. The cheap,
  proven use is the Higham–Pranesh shift inside the preconditioner, which
  leaves the solution unchanged. Confidence 0.7 that a full IP-PMM rewrite is
  not worth it now.

### Extended and multiple precision

- **Yamashita, Fujisawa, Nakata, Nakata, Fukuda, Kobayashi, Goto 2010** [full].
  "A high-performance software package for semidefinite programs: SDPA 7."
  Tokyo Tech report B-460. https://optimization-online.org/wp-content/uploads/2010/01/2531.pdf
  - "SDPA-GMP calculations take approximately 100 times to 1000 times longer
    than SDPA's"; SDPA-DD is about 10× faster than SDPA-GMP. *Observes.*
  - Motivation: "numerical instability near an optimal solution, mainly due
    to the factorization of an ill-conditioned SCM."
  - Nakata's 2010 CACSD paper itself (DOI 10.1109/CACSD.2010.5612693) could
    not be fetched.
- **Waki, Nakata, Muramatsu 2012** [full, preprint]. "Strange behaviors of
  interior-point methods for solving semidefinite programming problems in
  polynomial optimization." Comput. Optim. Appl. 53(3):823–844. DOI 10.1007/s10589-011-9437-8.
  - On SDPs without a strict interior, fp64 solvers return wrong values and
    SDPA-GMP at 1,000–3,000 bits returns the right ones. *Observes.*
- **Simmons-Duffin 2015; Landry, Simmons-Duffin 2019** [full]. arXiv
  1502.02033 (JHEP 06 (2015) 174) and arXiv 1909.09745.
  - Bootstrap SDPs need about 1,000 bits. Schur blocks reach condition 1e400.
    *Observes.*
  - They list raising precision only near the end as untried future work.
- **de Laat, Leijenhorst 2024** [full]. "Solving clustered low-rank
  semidefinite programs arising from polynomial optimization." Math. Program.
  Comput. 16(3):503–534, arXiv 2202.12077. (The brief has the author order
  reversed.)
  - "seemingly unavoidable bad numerical conditioning," so they run the whole
    IPM in high precision. *Observes.*
- **Nakata, MPLAPACK 2.0.1** [full]. arXiv 2109.13406.
  - Double-double Rgemm runs at 0.4–0.6 TFLOPS on V100/A100. Double-double
    Rpotrf exists on CPU only, at about 1 GFLOPS on 32 cores. *Observes.*
  - **Derived.** That makes a GPU double-double GEMM about 20–50× slower than
    fp64.
- **Kouya 2026** [abstract and benchmark lines]. "Accelerating
  multiple-precision LU decomposition with Ozaki scheme II." arXiv 2609.29554.
  - Emulated multiple-precision LU on CPU and GPU. At double-double precision
    the gain over a native implementation is about 1–2× (CPU GEMM, n = 512–1024).
    *Observes.*
  - It is no shortcut to cheap double-double Cholesky yet.
- **Last iterations only in extended precision.** No paper found does this
  for an SDP or LP IPM. Confidence 0.7 that none exists.
  - The nearest work is LP iterative refinement in rational arithmetic on a
    simplex solver: Gleixner, Steffy, Wolter 2016, INFORMS J. Comput.
    28(3):449–464 [full, preprint]. It reaches 1e-50 at a 3–7% average
    slowdown, by solving a sequence of rescaled LPs.
- **Cost for us.** Our IPM's input does not fit SDPA's format: each rank-2
  constraint is dense n × n, about 3e10 nonzeros at 1λ. A precision oracle
  would have to be our own Newton step in double-double. At 1λ,
  m³/3 = 1.1e10 double-double flops is seconds to a minute on CPU.

### Inexact and preconditioned Krylov IPMs for SDP

- **Toh, Kojima 2002** [abstract]. "Solving some large scale semidefinite
  programs via the conjugate residual method." SIAM J. Optim. 12(3):669–691.
  DOI 10.1137/S1052623400376378.
  - Plain conjugate residual "takes a huge number of steps to generate a high
    accuracy solution." Lovász θ and MAXCUT only.
- **Toh 2004** (Q1). Hybrid: conjugate residual on the Schur system early,
  preconditioned symmetric QMR on the reduced augmented system late. NT only.
  The bound fails near degeneracy.
- **Bellavia, Gondzio, Porcelli 2019** [full]. "An inexact dual logarithmic
  barrier method for solving sparse semidefinite programs." Math. Program.
  178:109–143. DOI 10.1007/s10107-018-1281-5.
  - CG on the Schur matrix with a partial Cholesky preconditioner, at
    tolerance 1e-3. Targets low accuracy. *Observes.*
- **Habibi, Kočvara, Stingl 2024** [full via Habibi's thesis]. "Loraine – an
  interior-point solver for low-rank semidefinite programming." Optim.
  Methods Softw. 39(6):1185–1215. DOI 10.1080/10556788.2023.2250522.
  - PCG works when X* has fewer than about 10 outlying eigenvalues, to
    DIMACS 1e-5..1e-6. *Observes.*
- **Verdict.** These reach 1e-3 to 1e-6 and lean on low-rank X* or sparse S.
  The Schur lab already found matrix-free CG on our M too slow (dead,
  confidence 0.85). The useful idea is Krylov with a full fp64 factor as the
  preconditioner (above).

### Facial reduction

- **Permenter, Parrilo 2018** [full]. "Partial facial reduction: simplified,
  equivalent SDPs via approximations of the PSD cone." Math. Program.
  171:1–54, arXiv 1408.4685.
  - Finds exact faces with LPs. Aimed at SDPs with "no strictly feasible
    solution."
- **Drusvyatskiy, Wolkowicz 2017** [full]. "The many faces of degeneracy in
  conic optimization." Found. Trends Optim. 3(2):77–170, arXiv 1706.03705.
  - Failure of Slater hurts IPMs. Distance to infeasibility equals the
    condition measure (Theorem 3.3.1). *Proves.*
  - No quantitative guidance on digits for near-failure.
- **Permenter, Friberg, Andersen 2017** [full intro, preprint]. "Solving conic
  optimization problems via self-dual embedding and facial reduction: a
  unified approach." SIAM J. Optim. 27(3):1257–1282. DOI 10.1137/15M1049415.
  - "regularization with approximate certificates can change the optimal
    value an arbitrary amount."
- **Verdict.** Our problem keeps a Slater point for Im χ > 0. Its
  near-degeneracy is quantitative, a band at 1e-10, with no exact face.
  Facial reduction finds nothing to remove, and an approximate face would put
  the bound's validity at risk. Confidence 0.75.

### Homogeneous self-dual embedding

- **de Klerk, Roos, Terlaky 1997** [abstract]. "Initialization in semidefinite
  programming via a self-dual skew-symmetric embedding." Oper. Res. Lett.
  20(5):213–221. About initialization.
- **Permenter, Friberg, Andersen 2017**. On ill-posed problems the embedding
  returns facial-reduction certificates in the limit. In practice "only
  approximate" ones.
- **Verdict.** It changes the start and infeasibility detection. It leaves the
  Schur conditioning unchanged. Our starting-scale fix (X₀ = 1e5·I) already
  covers its main benefit. Confidence 0.7.

### Scaling and equilibration

- **Demmel 1989** (above): Cholesky is already invariant to symmetric
  diagonal scaling, to within a factor n. *Proves.*
- **Derived, confidence 0.85.** HKM and NT directions are invariant under
  congruence scaling of the SDP. X → PXPᵀ, S → P⁻ᵀSP⁻¹, Aᵢ → P⁻ᵀAᵢP⁻¹ leave
  every entry tr(AᵢXAⱼS⁻¹) of M unchanged. Row scaling of the constraints
  changes M by a diagonal congruence, which Cholesky ignores.
- **Verdict.** Equilibration buys no digits in the factor. Diagonally scaling
  M is still worth doing for two reasons:
  - as a diagnostic, the scaled condition number;
  - for the Higham–Pranesh shift c·u·diag(M) when a factorization fails.

## Q3. Chordal and completion IPMs, and GPU Schur solves

- **Fukuda, Kojima, Murota, Nakata 2001** [abstract]. "Exploiting sparsity in
  semidefinite programming via matrix completion I: general framework."
  SIAM J. Optim. 11(3):647–674. DOI 10.1137/S1052623400366218. Framework only.
- **Nakata, Fujisawa, Fukuda, Kojima, Murota 2003** [abstract]. Part II,
  Math. Program. 95:303–327. DOI 10.1007/s10107-002-0351-9.
  - Accuracy figures not verified. Do not cite numbers from it.
- **Yamashita, Nakata 2015** [full, arXiv 1310.6919]. "Fast implementation for
  semidefinite programs with positive matrix completion." Optim. Methods
  Softw. 30(5):1030–1049.
  - SDPA-C 7 uses LAPACK dense Cholesky for the Schur matrix and CHOLMOD for
    the X and S factors, which is our design.
  - It reports times only, with no accuracy figures or numerical difficulties.
- **Burer 2003** [full, preprint]. "Semidefinite programming in the space of
  partial positive semidefinite matrices." SIAM J. Optim. 14(1):139–172.
  DOI 10.1137/S105262340240851X.
  - Stops at relative gap 1e-4 and feasibility 1e-5 "in keeping with ... how
    the ill-conditioning of M near optimality affects the calculation of Δy."
  - Lists Schur conditioning as open work. *Observes.*
- **Andersen, Dahl, Vandenberghe 2010** (above). Their m1 is explicit Schur
  plus Cholesky, our design; it fails on control6. Their m2 avoids forming
  the Schur matrix and succeeds.
- **Vandenberghe, Andersen 2015** [full]. "Chordal graphs and semidefinite
  optimization." Found. Trends Optim. 1(4):241–433. DOI 10.1561/2400000006.
  - The Schur system dominates the cost. Burer used BiCGSTAB,
    Srijuntongsiri–Vavasis used CG, and ADV used QR "without explicitly
    forming it."
  - States no accuracy limits.
- **Fujisawa, Endo et al., SDPARA** [secondary: TSUBAME e-Science Journal
  summary]. SC12 and IPDPS 2014.
  - A dense fp64 Schur Cholesky at m = 1,484,406 on 4,080 GPUs, 533 TFLOPS.
  - The only published GPU fp64 dense-Schur SDP IPM at our scale and beyond.
    Accuracy not verified.
- **CuClarabel** [full, arXiv 2412.19027]. PSD cones limited to dimension 32.
  It does not qualify.
- **NVIDIA cuOpt** [docs]. Its barrier method covers LP and QP only, with no
  SDP.
- cuLoRADS and cuHALLaR are first-order low-rank methods and do not qualify.

**Summary.** No chordal IPM paper reports reaching higher accuracy than dense
IPMs. Two report the opposite: Burer stops early because of the Schur matrix,
and ADV's explicit-Schur variant fails on a degenerate problem. Confidence
0.7 that the completion IPM inherits the dense method's Schur limit unchanged.
Our 4λ completion run shows the same defect signature.

## Q4. Certifying a dual when the margin is below u·‖F(y)‖

### Sources

- **Jansson, Chaykin, Keil 2007** [full, preprint]. "Rigorous error bounds for
  the optimal value in semidefinite programming." SIAM J. Numer. Anal.
  46(1):180–200. DOI 10.1137/050622870. https://www.tuhh.de/ti3/keil/pub/Rebftovisp.pdf
  - Theorem 3.2: p* ≥ bᵀỹ + Σⱼ sⱼ·min(0, dⱼ)·x̄ⱼ, with dⱼ ≤ λ_min(Cⱼ − Σᵢ ỹᵢAᵢⱼ)
    and x̄ⱼ ≥ λ_max(Xⱼ) for every primal feasible X. *Proves.*
  - ỹ need not be feasible when x̄ is finite. With x̄ = ∞, dⱼ ≥ 0 must be
    proven.
  - Algorithm 3.1 re-solves with Cⱼ − εⱼI, raising εⱼ by 2^k·|dⱼ| until the
    margin is provable. This is our ε scheme.
  - They advise infinite x̄ over "unreasonable large bounds."
  - Observes: 32 of 85 SDPLIB problems are ill-posed. All get rigorous dual
    bounds, at 4.5% of solve time (median).
- **Rump 2006** [full]. "Verification of positive definiteness." BIT Numer.
  Math. 46:433–452. DOI 10.1007/s10543-006-0056-1. https://www.tuhh.de/ti3/paper/rump/Ru06c.pdf
  - If floating-point Cholesky of A completes, λ_min(A) > −‖Δ(A)‖₂. The
    dense bound is about γ_{n+1}·tr(A); sparse bounds use the factor's
    column counts. *Proves.*
  - Observed exact ‖Δ‖ with ‖A‖₁ ≈ 1: 5e-15 at n = 494 and 1.5e-9 at
    n = 90,449.
  - So an fp64 Cholesky proof needs a margin of order n·u·tr(F), well above
    u·‖F‖ at our sizes.
- **Peyrl, Parrilo 2008** [full]. "Computing sum of squares decompositions with
  rational coefficients." Theor. Comput. Sci. 409(2):269–281. DOI 10.1016/j.tcs.2008.09.025.
  - In image form, Q(ỹ) ⪰ 0 if Q(y) ⪰ εI and |yᵢ − ỹᵢ| ≤ ε/Σσ̄(Gᵢ).
    *Proves.*
  - The precision needed for y scales with the margin. The method fails
    without a strictly feasible point.
- **Kaltofen, Li, Yang, Zhi 2008** [full]. "Exact certification of global
  optimality of approximate factorizations via rationalizing sums-of-squares
  with floating point scalars." ISSAC 2008, pp. 155–164. DOI 10.1145/1390768.1390792.
  - fp64 SDP output is "too coarse"; they refine by Gauss–Newton in higher
    precision, lower the target bound slightly, then round and verify
    exactly. *Observes* (small SOS programs).
  - This is the published form of a "dual polish."
- **Dostert, de Laat, Moustrou 2021** [full, arXiv 2001.00256]. "Exact
  semidefinite programming bounds for packing problems." SIAM J. Optim. 31(2).
  - For solutions that are not strictly feasible they detect kernels in high
    precision and force them to zero exactly. Adding a margin "is likely to
    turn some of these into negative numbers" after rounding.
  - Exact rational methods; impractical at n = 80,000.
- **Neumaier, Shcherbina 2004** [secondary, via a review]. "Safe bounds in
  linear and mixed-integer linear programming." Math. Program. 99:283–296.
  - The LP ancestor of Jansson's theorem. Its caveat applies here: the
    variable bound must hold for every feasible x, not just the optimum.
- **Löfberg 2009** [abstract]. Nothing verifiable on margins.
- No paper found on choosing which IPM iterate to certify, or on polishing a
  dual below machine precision. Confidence 0.7 that none exists.

### What this means for us

- **Derived, confidence 0.9.** Every margin costs bound. For our primal
  optimum X* and any dual-feasible y, the bound's excess over the SDP value is
  ⟨X*, S(y)⟩ ≥ λ_min(S(y))·tr X*. A certified margin δ therefore costs at
  least δ·1e10 at tr X* = 1e10. This is unavoidable; Jansson's theorem pays
  the same price with x̄ in place of tr X*.
- **Derived, confidence 0.7.** The floor near u·‖F(y)‖ comes from storing y
  in fp64. Each yᵢ is known only to u·|yᵢ|, so the solver cannot place F(y)
  closer than about u·Σ|yᵢ|·‖Fᵢ‖. When those terms cancel, that is larger
  than u·‖F(y)‖.
  - A double-double certifier has a proof floor about 2⁻⁵³ times lower
    (Rump's analysis carried to u_dd). So the certifier is not the limit if
    it runs in double-double.
  - If it runs the fp64 Cholesky mode, its own floor is about n·u·tr(F)
    (Rump), which would be the binding limit instead.
  - Check which mode produced the saturation.
- **Remedy (derived, confidence 0.6).** Store y as double-double (y_hi + y_lo)
  and add a polish step:
  - compute F(y) in double-double;
  - estimate its smallest eigenpairs;
  - take one or two dual-barrier Newton steps on the ε-shifted dual, with
    the gradient in double-double and the fp64 factor as preconditioner
    (Kaltofen et al.'s pattern).
  - The certifier then has to accept a double-double y.
  - Payoff: ε can drop from about u·Σ|y||F| to the target, and the certified
    bound tightens by about (ε_old − ε_new)·tr X*.
- **Iterate choice (logic, confidence 0.95).** Every certified y gives a valid
  upper bound, so certifying several iterates and taking the minimum is
  valid. The candidates are y_best, y_last and the ε sweep. The cost is one
  certifier run each.

## Q5. Ranked plan for the 1λ desktop instance (n = 1,601, m = 3,201)

The 1λ crawl was fixed by two refinement steps; refinement stalled only at
2λ. Each test below either pushes 1λ to tighter gaps (tolerance 1e-10, Im χ
1e-6 or 1e-7) until fp64 refinement stalls, or uses a saved 2λ iterate.

### 1. Diagnose before fixing (cost: minutes)

- Per iteration, log:
  - μ and the gap;
  - cond(M), and cond(D^-1/2 M D^-1/2) with D = diag(M);
  - λ_min of the scaled matrix against n²·u, Demmel's breakdown threshold;
  - the number of X̂ eigenvalues above μ/λ_max(S).
- At three late iterates, form M a second time in numpy longdouble (64-bit
  mantissa, about 3 extra digits; slow loops are fine at this size) and
  measure ‖M_fp64 − M_ld‖ in the scaled norm.
- Expected payoff: it decides which of three things limits us.
  - (a) The factor: scaled cond·u is near 1.
  - (b) Formation of M: the formation error exceeds what the factor
    contributes.
  - (c) The rate: it settles 1/μ against 1/μ² for Q1.
- Falsifier for "the factor is the limit": the scaled condition number times u
  stays below 1e-3 while refinement stalls. Then the loss comes from forming
  M, and step 3 moves up.
- Confidence 0.6 that (a) is the answer.

### 2. Replace two-step refinement with preconditioned CG on the true operator

- Precondition with the fp64 Cholesky of M. Shift it by c·u·diag(M) when it
  fails, instead of stopping on `schur_not_pd`.
- Compute residuals through the operator in fp64, as refinement does now.
- Sources: Sturm 2002, Carson and Higham 2017, Higham and Pranesh 2021.
- Cost: one refinement step per CG iteration, only in late iterations.
- Expected payoff:
  - the defect stays near 1e-11 past the point where refinement stalls;
  - pinf no longer climbs;
  - the run ends on the gap instead of "dual stalled";
  - a primal lower bound becomes available.
- Falsifier: at a stalled iterate, CG takes more than 25 iterations, or does
  not bring the defect below 1e-9.
- Confidence 0.55.

### 3. Certify a double-double y after a polish step

- Store y as double-double; take one or two Newton polish steps with
  double-double gradients; certify y_best, y_last and the ε sweep and take
  the minimum.
- Cost: two to three certifier runs plus one double-double gradient. Minutes
  at 1λ.
- Expected payoff: ε below the current fp64 floor, and a tighter certified
  bound by Δε·tr X*. It needs no Schur work.
- Falsifier: on the 1λ Im χ 1e-4 reference (4.5733051357, ε 2e-11), the
  polished y still cannot be certified with margin below u·‖F‖. Or it
  certifies, but the bound moves by less than 10% of Δε·tr X*.
- Confidence 0.6.

### 4. Extended-precision residuals inside the CG

- Use longdouble now; double-double or Ozaki-style GEMMs later.
- Do this only if step 2 reaches a residual floor above the target, and only
  for the residual products.
- Cost: about 20–50× per residual GEMM in double-double on GPU (MPLAPACK
  numbers), so only for the last few iterations.
- Falsifier: CG with fp64 residuals already reaches 1e-11, which makes this
  step unnecessary.
- Confidence 0.3 that it is needed.

### 5. One-step double-double Newton oracle (a sizing experiment)

- At one stalled iterate, form and factor M in double-double: about 1e10
  double-double flops, seconds to a minute.
- Compare dy with the fp64 and CG results.
- Expected payoff: it measures how many digits the late Newton steps need,
  whether a few iterations in higher precision would suffice, and whether
  SDPB's experience (hundreds of bits) applies to us.
- Falsifier for "double-double suffices": the double-double dy differs from a
  quad-double dy by more than 1e-6 relative.
- Confidence 0.5 that double-double suffices.

### Not recommended now

- **Augmented QR or Gauss–Newton.** Proven to cure the failure only under
  nondegeneracy plus strict complementarity, which we lack. Cost is n² rows.
  Use it only as a 0.5λ or 1λ diagnostic on a pod.
- **Toh's reduced augmented system.** NT only, and it fails near degeneracy.
- **IP-PMM.** No SDP numerics exist.
- **Facial reduction.** There is no exact face.
- **Homogeneous self-dual embedding.** It leaves conditioning unchanged.
- **Equilibration.** Cholesky is already scale-invariant.
- **A full multiprecision IPM.** 10–1000× the cost, and our instance does not
  fit SDPA's input format.

## Citation corrections found while reading

- Sremac, Woerdeman, Wolkowicz is arXiv 1908.04357; 1712.08765 is unrelated.
- The clustered low-rank solver paper is de Laat and Leijenhorst, Math.
  Program. Comput. 16(3) 2024.
- Loraine is Optim. Methods Softw. 39(6):1185–1215 (2024), with no arXiv
  version.
- Wolkowicz 2004 (PCG) has a single author.
- Nakata 2010 appeared in the 2010 IEEE International Symposium on
  Computer-Aided Control System Design, pp. 29–34.
- Rump's 2009 paper on inverting ill-conditioned matrices is by Rump alone.
  The refinement paper is Oishi, Ogita, Rump, Japan J. Indust. Appl. Math.
  26:465–476 (2009).
