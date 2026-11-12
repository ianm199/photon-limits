# Track D: finding, and certifying, the best pixel design

Written 2026-11-11 before running Track D experiments. Scope: 80 × 80 pixels,
χ = 5 + 10⁻⁴i, offset source, f = 1. Only exact 0/1 masks establish a binary floor.
This review distinguishes published results from proposed transfers. Confidence and
falsifiers below are prospective, not conclusions inferred after the experiments.

## First principles: what must an algorithm actually accomplish?

Let A(ρ) = M − ω²χ diag_D(ρ), x = A⁻¹e_s, and η = Im(x_s)/Im(x₀,s).
The full-grid operator is sparse, but its inverse couples all 6,400 pixels. The
cost of the gradient is one factorization plus forward and transpose solves;
6,400 design variables do not require 6,400 simulations. Import Grid and reuse
its LU for the adjoint. Do not assume the PML discretization is symmetric.

Near an isolated pole the response resembles a background plus
H/[1 + ((ω − ω_r)/κ)²]. Increasing H, reducing κ, improving source overlap,
and setting ω_r = 2π are different tasks. The curvature normal to the resonant
ridge grows like κ⁻². An optimizer can spend thousands of iterations correcting
small detunings while scarcely moving along that ridge. A binary pixel step is
finite; a correct infinitesimal gradient can still predict its effect badly.
At a resonance maximum the first derivative with respect to detuning vanishes,
although the second derivative is large and negative. Consequently, a
first-order rounding certificate would be especially misleading there.

Three distinct relaxations must not be conflated:

1. Continuous physical density ρ ∈ [0,1], still evaluated by a Maxwell solve.
2. A field/QCQP relaxation giving a certified binary ceiling.
3. A probability distribution over binary masks, whose expected Maxwell
   response is generally not the response of its mean density.

For independent rounding, δρ = b − ρ has variance ρ_j(1−ρ_j). Locally,
Var(δω_r) ≈ Σ_j (∂ω_r/∂ρ_j)²ρ_j(1−ρ_j). To retain a narrow resonance this
must be small compared with κ². Neither a small average greyness nor a low
Euclidean rounding error ensures that. Correlated rounding adds covariance
terms and may either cancel or amplify detuning. This is a hypothesis to test,
not a reason to assume that spatial correlation helps.

The stored seed metadata already provides an instructive separation: its dual
field objective is 205.096, while the clipped physical density gives η = 0.908
and its threshold gives 1.022. The normalized local-constraint residual is
0.07424. This field is not a feasible near-optimal material design. Its clipped
density is useful information, but is not a vector of certified probabilities.
Similarly, large dual multipliers measure sensitivity of relaxed constraints;
they are not reduced costs proving that a material pixel is fixed.

To know how near the best binary design is, maintain L = independently rescored
incumbent and U = certified ceiling. L/U is a guaranteed attained fraction of
the unknown optimum (assuming the supplied certificate); (U−L)/U is an upper
bound on the relative missed fraction measured against U. Multistart agreement,
a vanishing projected gradient, or failure of a finite local search is not a
global certificate. A grey objective should not automatically be compared as a
feasible point of the binary field relaxation: intermediate χρ need not obey
the same pointwise binary polarization constraints.

## Structural and compliant-mechanism topology optimization

The typical problem distributes material to minimize compliance under a volume
constraint, or maximize output displacement/work in a compliant mechanism.
SIMP replaces each element's binary choice by density with penalized stiffness
E(ρ) = E_min + ρᵖ(E_solid−E_min). Adjoint sensitivities and optimality criteria
or MMA update densities; filters, continuation and projection manage length
scales and grey material. Level sets move material interfaces using shape
sensitivities; topological derivatives or hole insertion can change topology.
Mechanisms also require input/output stiffness constraints to avoid useless
hinges. These are local nonlinear searches, ordinarily assessed by feasible
performance, mesh refinement, multiple starts and known benchmark designs.

[MMA (Svanberg)](https://doi.org/10.1002/nme.1620240207) solves successive
separable convex approximations with moving asymptotes. GCMMA makes the
approximations conservative through inner corrections; “globally convergent”
means convergence to stationarity under assumptions, not the global optimum of
the original nonconvex problem. Here MMA or tightly toleranced L-BFGS-B should
first be allowed a genuinely long unfiltered run. Penalizing χ as ρᵖ changes
the interpolation; it does not import SIMP's stiffness physics or ensure that
rounding preserves a pole.

[Wang, Lazarov and Sigmund](https://doi.org/10.1007/s00158-010-0602-y) use eroded,
intermediate and dilated projections for robust designs. Transfer: maximize the
minimum fixed-frequency η over three thresholds, or impose a floor on each.
This uses roughly three forward/adjoint evaluations per iteration and may
sacrifice high peak height to retain performance after geometric perturbations.
Our exact nominal binary objective does not require manufacturing robustness,
so that sacrifice should be measured, not assumed desirable.

[TOBS (Sivapuram and Picelli)](https://doi.org/10.1016/j.finel.2017.10.006)
linearizes objectives and constraints and solves an integer linear subproblem.
The integer subproblem can be solved globally while the nonlinear design
remains locally optimized. Transfer: bound the number of flips, propose a joint
flip set, then accept by a fresh Maxwell solve and shrink the move limit on
model failure. A linear model alone cannot capture compensating detuning.
Sequential fixing with continuous repair is a cheaper related experiment: fix
pixels closest to endpoints, reoptimize the remaining variables, repeat.

[Discrete truss cut-and-branch](https://www.sciencedirect.com/science/article/pii/S0045794907001873)
can obtain global optima after suitable equilibrium/stress reformulations.
Transfer the proof architecture, not the tractability claim. Each photonic
branch must restrict the field relaxation to a pixel's material choice; the
same unchanged root ceiling at every node would prune nothing. At N = 6,400,
full enumeration is impossible. Restricting to a small free set could certify a
conditional optimum but not the full design problem.

## Antennas and microwave design

Pixel antennas choose metal occupancy, interconnections, loads and feeding
ports to control impedance, bandwidth, gain and Q. Direct binary search (DBS)
uses exact rescoring after discrete changes. Genetic algorithms evolve switch
patterns, often with symmetry or a small parameterization, and require many
full-wave evaluations. Their best populations and repeated runs establish
empirical quality, while current-based electromagnetic bounds provide an
independent ceiling or Q lower bound. A GA's population convergence is not a
bound.

[Port-mode optimization (Čapek et al.)](https://arxiv.org/abs/2002.12747)
compresses a multiport problem into small matrices. [Characteristic-mode
initialization and switch optimization](https://research.aalto.fi/en/publications/pixel-antenna-frequency-tuning-using-characteristic-mode-analysis/)
separate modal resonance from excitation. Transfer: a cavity must both confine
energy and couple to the fixed external source. A high-Q mode with negligible
source overlap can be a bad LDOS design. Reduced port/patch coordinates could
supply correlated proposals, but must be validated by the full-grid objective.
Conducting bridge removal is not identical to changing a dielectric diagonal.
Exact low-rank updates are directly relevant, but their development and binary
resonance tuning belong to Track A and are not duplicated here.

## Acoustics, phononic crystals and band gaps

Periodic elastic/acoustic or dielectric cells are optimized to separate adjacent
Bloch eigenvalue bands, reduce transmission, or localize defect modes. Density,
level-set, evolutionary and subspace eigenvalue methods all occur. A full gap
requires checking the entire relevant Brillouin zone and all polarizations, not
only a convenient symmetry path. Mesh and wave-vector refinement assess the
computed gap; a local eigensolver's optimum is not a global material optimum.

[Men et al.](https://arxiv.org/abs/0907.2267) reduce photonic band-gap optimization
to sequential small SDPs on eigenspaces. Transfer the treatment of clustered
modes and subspaces: optimizing one eigenvector through a crossing can follow
the wrong mode. A band gap supplies confinement but does not set the defect
frequency or source coupling. Finite mirror leakage differs from an infinite
periodic gap. Track B owns structured photonic-crystal/mirror seeds, so we do
not repeat those sweeps. A useful future robust constraint would retain a
separation between the target mode and competing modes while tuning the target.

## Combinatorial optimization: what survives the physics?

Mixed-integer SDP/SOCP branch and bound is powerful when a conic relaxation is
cheap and tight at each node. For this problem one can lift field products into
an SDP or use valid SOCP outer approximations, introduce binary material choices,
and add branch-specific constraints linking polarization and electric field.
Such conic relaxations must retain valid bounds; a quadratic Taylor model of η
is not a certified upper bound. A global field moment matrix scales quadratically
in field variables and is unattractive under 6 GB. Sparse/chordal methods help
only if the relaxation's actual coupling permits them.

[Goemans–Williamson](https://math.mit.edu/~goemans/PAPERS/maxcut-jacm.pdf) rounds
SDP vectors by a random hyperplane, with an expected 0.87856 approximation ratio
for nonnegative weighted Max-Cut. The proof relates cut probabilities to a
specific linear lifted objective. Our rational Maxwell response is not that
objective; a clipped dual field is not a primal SDP covariance. No such ratio
transfers. A Bernoulli or Gaussian-copula density rounding experiment is a
heuristic diagnostic, not “GW for photonics.” If primal moments were available,
field samples would still need physically admissible material reconstruction.

For a set S of changed pixels, write A' = A − U D Uᵀ. Woodbury evaluates
A'⁻¹ = A⁻¹ + A⁻¹U(I−D UᵀA⁻¹U)⁻¹D UᵀA⁻¹.
This captures interactions that the gradient misses. Obtaining the necessary
inverse columns and avoiding numerical cancellation near a pole are the costs;
a fresh solve must validate winners. Track A owns this implementation.

Tabu search prevents immediate cycling; simulated annealing accepts a decrease
with probability exp(Δη/T), or uses log η to normalize scale; parallel tempering
swaps between temperatures. Large-neighbourhood search frees a selected patch
or ambiguous pixels, optimizes that restricted problem, and keeps the best
feasible solution. These escape single-flip traps without guaranteeing global
optimality in a finite run. Here every proposal needs physical evaluation;
restricting moves to material-interface or uncertain pixels reduces wasted
solves but risks excluding important bulk changes. Always compare an equally
sized random free set before claiming the restriction is useful.

Quantum-inspired simulated bifurcation and Ising dynamics solve a supplied
quadratic binary energy. [Comparative QAIA benchmarks](https://www.nature.com/articles/s42005-024-01705-7)
concern that energy, not our nonlinear inverse operator. Fitting a local QUBO
would require interaction data and a trust region, then full-wave validation.
The dominant uncertainty is model validity, not which Ising solver is fastest.
No evidence here justifies new hardware or spending.

## Relaxation-to-design transfers

**Compressed sensing:** ℓ₁ recovery produces sparse coefficients; support
selection and debiasing refit the selected coefficients. [Candès, Romberg and
Tao](https://arxiv.org/abs/math/0503066) give stability under assumptions on the
measurement operator and sparsity. These assumptions are absent for a resonant
binary Helmholtz design. Transfer the support/refit loop: fix confident pixels,
repair the rest. Density near an endpoint is only a heuristic confidence.

**MIMO detection:** sphere decoding uses a QR/triangularized least-squares
residual to enumerate symbol vectors while pruning by a valid partial-distance
bound. SDR plus randomization gives candidate constellations, then exact
residual scoring/local improvement. [A primary SDR detector](https://weizmann.esploro.exlibrisgroup.com/esploro/outputs/journalArticle/Semidefinite-relaxation-for-detection-of-16-QAM/993265141703596)
illustrates the relaxation approach. Transfer multiple correlated candidates
and local repair; reject any claim that QR of a Maxwell matrix produces an
additive prefix bound when the unknown pixels change that matrix itself.

**Sensor placement:** [Joshi and Boyd](https://web.stanford.edu/~boyd/papers/sensor_selection.html)
relax Boolean selection, round and improve a subset, and compare its estimation
quality with the convex bound. This is the closest operational template:
keep a validated incumbent and bound together. Information-matrix objectives
have special monotonicity and sometimes submodularity; resonant LDOS need not.

**Trusses and filters:** truss force/area relaxations can reveal promising
members for discrete sizing. In [FIR filter design](https://stanford.edu/~boyd/papers/magdes.html),
autocorrelation variables and spectral factorization can give exact convex
reformulations of magnitude constraints. The lesson is to seek a representation
with exact reconstruction. We do not have a spectral-factorization theorem
that converts a relaxed photonic field into a binary dielectric mask. Clipping
P/(χE) is precisely the place where exact reconstruction fails.

## Protein/molecule design, placement and aerodynamic shape

Protein/molecule search uses motifs, libraries, mutation/recombination,
energy minimization, population diversity and experimental screening.
[RFdiffusion](https://www.nature.com/articles/s41586-023-06415-8) is a learned
proposal generator conditioned on structural requirements. Transfer only the
proposal/repair/independent-validation architecture: retain a good photonic
motif and modify a surrounding region, then solve Maxwell exactly. A predicted
protein score or learned photonic score is not an optimality certificate.
Training a generator for one small instance is unlikely to amortize its cost.

Chip placement combines continuous placement with legalization and detailed
local moves; [RL placement](https://www.nature.com/articles/s41586-021-03544-w)
learns a proposal policy across layouts. Continuous optimization followed by
legalization is analogous to grey optimization followed by rounding, and the
analogy also exposes its failure: legalizing one pixel can destroy resonance.
Transfer incremental legalization with repair, and compare equal simulation
budgets; do not claim that learned placement results predict a photonic speedup.

[Aerodynamic adjoint shape optimization](https://ntrs.nasa.gov/api/citations/19960029105/downloads/19960029105.pdf)
uses PDE adjoints to vary many shape parameters at a cost nearly independent of
parameter count. Transfer trust regions, smooth boundary bases, continuation
and independent discretization checks. Our Grid already has the principal
adjoint advantage. Smooth airfoil boundary changes are not evidence that hard
pixel thresholding is harmless. Quality in all three fields is generally
validated against measurements/high-fidelity models and empirical baselines,
not universal global bounds.

## Nanophotonics beyond density methods and verified literature leads

[Fabrication-constrained level sets](https://arxiv.org/abs/1612.03222) encode a
boundary φ = 0, move it by shape derivatives, and restrict curvature/feature
size. A generator can enforce such rules by construction, but reduces the
search space and cannot exceed the unrestricted optimum. Subpixel interface
motion offers continuous resonance tuning; rasterizing back to our exact
binary grid removes that freedom. Report both objectives if using it.

The [Princeton paper](https://arxiv.org/html/2504.10469v1), Section III and Fig. 2,
confirms χ = 5 + 10⁻⁴i, λ/40 resolution, the clipped dual-derived seed, MMA via
NLopt up to 15,000 iterations, and no feature filter or binarization. Verlan
refinement is at real frequency. Its factor-of-two statement concerns the
reported family, especially larger and scraped-dual cases; it is not a verified
numerical claim of η ≈ 100 at L = 2. Our local-dual seed need not reproduce a
scraped-dual initialization. Treat 100 as an experimental target.

[Shaker et al.](https://arxiv.org/html/2511.16643v1), Sections 4 and 6.1, confirm
shift-invert tracking, 0.1λ conic filtering, β = 8,16,40,∞ with subpixel-smoothed
interfaces, and a 3λ, ε = 6 + 10⁻⁴i comparison giving Q ≈ 39,000 and LDOS about
2.9 below the bound after 20,000 shifted iterations. The one-pixel interface
layer is not strictly binary. The 500,000-iteration example is a different 1.5λ
problem; do not merge these benchmarks. Tracking removes a severe detuning
curvature but does not certify a global optimum or our fixed-f = 1 score.

RL/generative designs can propose shapes or coordinated pixel moves. With few
expensive training examples, a direct cross-entropy sampler fitted to elites
is a more modest first step than a neural model. All must be compared by total
forward solves including training, and judged by fresh fixed-frequency scores.

## Ranked experiments (prospective)

Costs count sparse factorizations; a forward/adjoint evaluation shares one LU.
Expected gains are hypotheses, not statistical forecasts. Run the first three
in Track D; all stay at 2λ. Track A/B methods are listed only as handoffs.

| Rank | Experiment and expected gain | Cost | Confidence and falsifier |
|---|---|---|---|
| 1 | Long unfiltered L-BFGS-B from the bound seed, with homogeneous control; test whether grey η rises from 38 toward 60–100 or more. Save 100/500/1000/3000-iteration checkpoints and projected gradients. | 2 × 3,000 iterations, roughly 8,000–15,000 factorizations including line searches; extend a still-improving winner if feasible. | Medium that short optimization was limiting, low that this seed reaches 100. Falsifier: checked gradients and long runs plateau below 40; this would not falsify MMA or scraped seeds. |
| 2 | Randomized rounding of raw/filtered dual seed and best optimized grey density: independent Bernoulli, spatially correlated uniforms, and threshold controls; polish family winners with existing baseline code. Aim to find rare good binary candidates, possibly beat 24.366. | 32 samples per distribution, about 300–500 scoring solves plus ≤1,200 baseline polish evaluations. | Low for beating the floor, high diagnostic value. Falsifier: distributions stay near vacuum and polished winners remain below the floor. No approximation guarantee is claimed. |
| 3 | Incremental fixing/repair: rank pixels by distance to endpoint, fix a batch exactly, optimize remaining grey variables, repeat; compare two batch schedules if affordable. Aim to retain ≥25% of the grey η as exact binary performance. | About 2,000–4,000 evaluations per schedule plus ≤300 baseline polish evaluations. | Medium-low. Falsifier: repeated repair fails or final score collapses despite high intermediate grey values. Free pixels are heuristic, not proven by dual multipliers. |
| 4 | Bound-guided large-neighbourhood search: compare dual-multiplier/ambiguity-selected free pixels with equal-size random sets; require exact physical evaluation. | 1,000–10,000 proposals; restricted B&B additionally needs node bounds. | Low until multiplier usefulness is measured. Falsifier: no gain per solve versus random subsets. |
| 5 | Worst-case threshold/erosion robustness before exact rounding. Expected lower grey peak but better retention. | 3 evaluations per optimization step, roughly 9,000 total. | Medium-low; falsified by no binary improvement at equal compute. |
| 6 | Decoupled bandwidth/loss continuation, binarize while broad then narrow on binary masks. | 3–5 widths × 1,000–3,000 solves. | Medium-low; broadening may select the wrong confinement/overlap tradeoff. Falsifier: terminal f = 1 binary score no better. Binary loss annealing belongs to Track A. |
| 7 | Eigenmode-following plus exact tuning, or structured cavity parameter search. | Thousands of factorizations, then tuning budget. | Medium based on papers, unproven for exact pixels; falsifier: only off-frequency/grey gains. Tracks A/B own this work. |
| 8 | Small free-set certified branch and bound with branch-specific relaxation bounds. | Potentially 2^k nodes; begin k ≤ 16, not all 6,400 pixels. | High confidence in proof logic, low in economical pruning. Falsifier: node upper bounds remain far above incumbent. A conditional certificate is not a global one. |
