//! Burer–Monteiro augmented Lagrangian with eigenvector rank steps.
//!
//! Outer iteration k:
//! 1. minimize L(V; λ, ρ) by L-BFGS with an exact quartic line search;
//! 2. compute λ_min of S(λ − ρr), which is S at the next multiplier; when
//!    it is negative, append its eigenvector as a new column, line-search
//!    along it and minimize again (at most `rank_steps_per_outer` times);
//! 3. λ ← λ − ρr; grow ρ when ‖r‖ fell by less than half.

use std::time::Instant;

use serde::Serialize;
use tracing::info_span;

use crate::eig::EigPair;
use crate::error::SolverError;
use crate::factors::Factors;
use crate::layout::BlockKind;
use crate::lbfgs::Lbfgs;
use crate::linesearch;
use crate::operator::SdpOperator;
use crate::profile::{Kernel, Profile};
use crate::rng::Rng;
use crate::scalar::Real;
use crate::trace::{BlockDual, Bytes, IterRecord, IterTiming, RankStep, StepStats};
use crate::types::{BlockIdx, DualObjective, PrimalObjective, Rho};

/// physical_bound = scale · cᵀy + offset.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Sense {
    pub scale: f64,
    pub offset: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// Relative primal infeasibility, dual infeasibility and gap targets.
    pub tol: f64,
    pub max_outer: usize,
    pub max_inner: usize,
    /// Double the inner iteration cap, up to 8 × max_inner, after each inner
    /// solve that hits it without converging.
    pub adaptive_inner: bool,
    /// Loosen the inner tolerance to at least c / ρ (LoRADS's rule), so early
    /// small-ρ subproblems are not solved to accuracy they cannot use.
    pub inner_tol_rho: Option<f64>,
    pub lbfgs_mem: usize,
    /// Initial ρ; default 1/Σn.
    pub rho0: Option<f64>,
    pub rho_factor: f64,
    pub rho_max: f64,
    /// Initial rank factor in ⌈factor · ln n⌉.
    pub rank_factor: f64,
    pub rank_steps: bool,
    pub rank_steps_per_outer: usize,
    /// Exact recomputation of A(VVᴴ) every this many inner iterations.
    pub refresh_every: usize,
    pub seed: u64,
    pub deterministic: bool,
    /// Wall-clock limit in seconds; refused in deterministic mode.
    pub time_limit: Option<f64>,
    pub sense: Sense,
    /// SDPA y (file units) to warm-start from: λ₀ = −y, and V₀ spans the
    /// eigenvectors of F(y) with the smallest eigenvalues.
    pub warm_y: Option<Vec<f64>>,
    /// The certifier's identity direction, for the predicted certified bound.
    pub identity: Option<Identity>,
    /// Stop once the predicted certified bound reaches this value.
    pub target_bound: Option<f64>,
    /// Stop after this many outer iterations without a better predicted bound.
    pub patience: Option<usize>,
    /// Update λ only after a converged inner solve; otherwise grow ρ instead.
    pub safe_multipliers: bool,
    /// Report every this many inner iterations to the observer.
    pub trace_inner: Option<usize>,
    /// Stop when relative primal infeasibility exceeds 1000× its best value.
    pub diverge_stop: bool,
    /// Scale the random cold start per block to fit A(VVᴴ) ≈ b.
    pub fit_init_scale: bool,
    /// PrecGD: precondition the inner gradient by (VᵀV + ηI)⁻¹ per block, with
    /// η = precgd_eta · ‖A(VVᵀ) − b‖ (solver units).
    pub precgd: bool,
    pub precgd_eta: f64,
}

/// Identity direction ν (0-based) and its cost c_ν.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Identity {
    pub index: usize,
    pub c_nu: f64,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            tol: 1e-6,
            max_outer: 300,
            max_inner: 500,
            adaptive_inner: true,
            inner_tol_rho: None,
            lbfgs_mem: 10,
            rho0: None,
            rho_factor: 2.0,
            rho_max: 1e10,
            rank_factor: 2.0,
            rank_steps: true,
            rank_steps_per_outer: 4,
            refresh_every: 50,
            seed: 20261101,
            deterministic: true,
            time_limit: None,
            sense: Sense { scale: 1.0, offset: 0.0 },
            warm_y: None,
            identity: None,
            target_bound: None,
            patience: None,
            safe_multipliers: false,
            trace_inner: None,
            diverge_stop: false,
            fit_init_scale: false,
            precgd: false,
            precgd_eta: 1.0,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    Converged,
    MaxOuter,
    TimeLimit,
    Stalled,
    TargetReached,
    NoImprovement,
    Diverged,
}

#[derive(Clone, Debug)]
pub struct Solution {
    pub status: Status,
    /// SDPA y in file units.
    pub y: Vec<f64>,
    pub last: IterRecord,
    /// The iterate with the best predicted certified bound.
    pub best: Option<Best>,
    /// The primal factor at exit, in f64.
    pub v: Factors<f64>,
}

#[derive(Clone, Debug)]
pub struct Best {
    pub iter: usize,
    pub y: Vec<f64>,
    pub predicted: f64,
}

/// What the penalty update did after an outer iteration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RhoChange {
    Grow,
    Shrink,
    Keep,
}

/// Receives every outer iteration. `y` is the SDPA y in file units.
pub trait Observer {
    fn iteration(&mut self, rec: &IterRecord, timing: &IterTiming, y: &[f64]) -> Result<(), SolverError>;
    /// Every `trace_inner` inner iterations, when that option is set.
    fn inner(&mut self, _rec: &InnerRecord) -> Result<(), SolverError> {
        Ok(())
    }
    /// `factor` receives the primal factor after every outer iteration that
    /// is a multiple of this.
    fn factor_every(&self) -> Option<usize> {
        None
    }
    /// The primal factor V (X = VVᴴ, the same X in file and solver units)
    /// after outer iteration `iter`.
    fn factor(&mut self, _iter: usize, _v: &Factors<f64>) -> Result<(), SolverError> {
        Ok(())
    }
}

/// One sampled inner (L-BFGS) iteration.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct InnerRecord {
    pub outer: usize,
    pub inner: usize,
    pub grad_rel: f64,
    pub tau: f64,
    /// Change in the augmented Lagrangian from this step.
    pub lagrangian_change: f64,
    /// ‖A(VVᴴ) − b‖₂ in solver units after the step.
    pub residual: f64,
    /// ‖V‖_F² = tr X in solver units.
    pub v_norm2: f64,
}

struct InnerResult {
    iters: usize,
    converged: bool,
    stalled: bool,
    cap_hit: bool,
    grad_rel: f64,
    steps: StepStats,
    lbfgs_pairs: usize,
    lbfgs_bytes: usize,
}

struct Work<T> {
    wt: Vec<T>,
    qt: Vec<T>,
    q1: Vec<f64>,
    q2: Vec<f64>,
}

fn validate(o: &Options) -> Result<(), SolverError> {
    let bad = |m: &str| Err(SolverError::Options(m.into()));
    if !(o.tol > 0.0 && o.tol < 1.0) {
        return bad("tol must lie in (0, 1)");
    }
    if o.max_outer == 0 || o.max_inner == 0 || o.lbfgs_mem == 0 || o.refresh_every == 0 {
        return bad("iteration counts and L-BFGS memory must be positive");
    }
    if !(o.rho_factor > 1.0) || !(o.rho_max > 0.0) || !(o.rank_factor > 0.0) {
        return bad("rho_factor must exceed 1; rho_max and rank_factor must be positive");
    }
    if o.deterministic && o.time_limit.is_some() {
        return bad("a time limit makes the trajectory depend on wall time; drop --deterministic or --time-limit");
    }
    if !(o.sense.scale.is_finite() && o.sense.scale != 0.0 && o.sense.offset.is_finite()) {
        return bad("sense.scale must be finite and nonzero, sense.offset finite");
    }
    Ok(())
}

fn eval_ax<T: Real, O: SdpOperator<T>>(op: &O, v: &Factors<T>, ax: &mut [f64], qt: &mut [T], prof: &mut Profile) {
    op.apply_a(v, None, qt, prof);
    for (a, q) in ax.iter_mut().zip(qt.iter()) {
        *a = q.to_f64();
    }
}

/// g = ∇_V L = 2·S(w)·V with w₀ = 1, wᵢ = −(λᵢ − ρ rᵢ).
fn gradient<T: Real, O: SdpOperator<T>>(
    op: &O,
    v: &Factors<T>,
    ax: &[f64],
    b: &[f64],
    lambda: &[f64],
    rho: f64,
    wt: &mut [T],
    g: &mut Factors<T>,
    prof: &mut Profile,
) {
    wt[0] = T::from_f64(2.0);
    for i in 0..b.len() {
        wt[i + 1] = T::from_f64(-2.0 * (lambda[i] - rho * (ax[i + 1] - b[i])));
    }
    op.apply_s(wt, v, g, prof);
}

#[allow(clippy::too_many_arguments)]
fn inner_solve<T: Real, O: SdpOperator<T>>(
    op: &O,
    v: &mut Factors<T>,
    lambda: &[f64],
    rho: f64,
    b: &[f64],
    ax: &mut [f64],
    tol: f64,
    c_norm: f64,
    opts: &Options,
    max_inner: usize,
    work: &mut Work<T>,
    prof: &mut Profile,
    outer: usize,
    obs: &mut dyn Observer,
) -> Result<InnerResult, SolverError> {
    let _span = info_span!("inner").entered();
    let n = v.len() as u64;
    let mut g = v.zeros_like();
    let mut g_new = v.zeros_like();
    let mut d = v.zeros_like();
    let mut hist = Lbfgs::new(opts.lbfgs_mem);
    let mut steps = StepStats::default();
    let mut lbfgs_bytes = 0;
    gradient(op, v, ax, b, lambda, rho, &mut work.wt, &mut g, prof);
    let mut res = InnerResult {
        iters: 0,
        converged: false,
        stalled: false,
        cap_hit: false,
        grad_rel: 0.0,
        steps: StepStats::default(),
        lbfgs_pairs: 0,
        lbfgs_bytes: 0,
    };
    for it in 0..max_inner {
        let gn = prof.run(Kernel::Vector, 2 * n, || g.norm());
        res.grad_rel = gn / (1.0 + c_norm);
        if !res.grad_rel.is_finite() {
            return Err(SolverError::Numerical(format!("gradient norm is {gn} at inner iteration {it}")));
        }
        if res.grad_rel <= tol {
            res.converged = true;
            break;
        }
        let pc = if opts.precgd {
            let res = (0..b.len()).map(|i| (ax[i + 1] - b[i]).powi(2)).sum::<f64>().sqrt();
            Some(prof.run(Kernel::Lbfgs, 0, || Precond::new(v, opts.precgd_eta * res)))
        } else {
            None
        };
        match &pc {
            Some(p) => hist.direction_h0(&g, &mut d, prof, Some(&|q: &mut Factors<T>| p.apply(q))),
            None => hist.direction(&g, &mut d, prof),
        }
        let slope = prof.run(Kernel::Vector, 2 * n, || g.dot(&d).to_f64());
        if !(slope < 0.0) {
            prof.run(Kernel::Vector, 2 * n, || {
                d.copy_from(&g);
                if let Some(p) = &pc {
                    p.apply(&mut d);
                }
                d.scale(-T::from_f64(1.0));
            });
            hist.clear();
        }
        op.apply_a(v, Some(&d), &mut work.qt, prof);
        for (q, t) in work.q1.iter_mut().zip(&work.qt) {
            *q = 2.0 * t.to_f64();
        }
        op.apply_a(&d, None, &mut work.qt, prof);
        for (q, t) in work.q2.iter_mut().zip(&work.qt) {
            *q = t.to_f64();
        }
        let m = b.len() as u64;
        let (tau, dl) = prof.run(Kernel::LineSearch, 14 * m + 64, || {
            let c = linesearch::quartic(ax, b, lambda, rho, &work.q1, &work.q2);
            linesearch::argmin(&c, TAU_CAP)
        });
        res.iters = it + 1;
        // A step at the cap means the quartic has (numerically) no positive
        // curvature along d: either the X-problem is unbounded or q₂ lost all
        // its digits. Either way no step is trustworthy; stop as stalled.
        if tau >= TAU_CAP {
            res.stalled = true;
            res.cap_hit = true;
            break;
        }
        if tau == 0.0 {
            if hist.is_empty() {
                res.stalled = true;
                break;
            }
            hist.clear();
            continue;
        }
        steps.add(tau);
        prof.run(Kernel::Vector, 2 * n, || v.axpy(T::from_f64(tau), &d));
        for i in 0..ax.len() {
            ax[i] += tau * work.q1[i] + tau * tau * work.q2[i];
        }
        if (it + 1) % opts.refresh_every == 0 {
            eval_ax(op, v, ax, &mut work.qt, prof);
        }
        if let Some(every) = opts.trace_inner {
            if every > 0 && (it + 1) % every == 0 {
                let residual = (0..b.len()).map(|i| (ax[i + 1] - b[i]).powi(2)).sum::<f64>().sqrt();
                let v_norm2 = v.dot(v).to_f64();
                obs.inner(&InnerRecord { outer, inner: it + 1, grad_rel: res.grad_rel, tau, lagrangian_change: dl, residual, v_norm2 })?;
            }
        }
        gradient(op, v, ax, b, lambda, rho, &mut work.wt, &mut g_new, prof);
        let (s, y) = prof.run(Kernel::Vector, 4 * n, || {
            let mut s = d.clone();
            s.scale(T::from_f64(tau));
            let mut y = g_new.clone();
            y.axpy(-T::from_f64(1.0), &g);
            (s, y)
        });
        hist.push(s, y, prof);
        lbfgs_bytes = lbfgs_bytes.max(hist.bytes());
        std::mem::swap(&mut g, &mut g_new);
    }
    res.steps = steps;
    res.lbfgs_pairs = hist.len();
    res.lbfgs_bytes = lbfgs_bytes;
    Ok(res)
}

const TAU_CAP: f64 = 1e12;

pub fn solve<T: Real, O: SdpOperator<T>>(
    op: &O,
    opts: &Options,
    obs: &mut dyn Observer,
) -> Result<Solution, SolverError> {
    validate(opts)?;
    let _span = info_span!("solve", precision = T::NAME).entered();
    let layout = op.layout().clone();
    let m = layout.m;
    let b = op.rhs().to_vec();
    let sc = op.scaling().clone();
    let c_norm_solver = sc.c_norm / sc.obj;
    let b_file: Vec<f64> = b.iter().zip(&sc.row).map(|(x, s)| x * s).collect();

    let nb = layout.blocks.len();
    let touching: Vec<usize> = (0..nb).map(|i| op.touching(BlockIdx::new(i))).collect();
    let ranks0: Vec<usize> = layout
        .blocks
        .iter()
        .zip(&touching)
        .map(|(s, &t)| s.initial_rank(t, opts.rank_factor))
        .collect();
    let rank_max: Vec<usize> = layout.blocks.iter().zip(&touching).map(|(s, &t)| s.max_rank(t)).collect();
    let mut rng = Rng::new(opts.seed);
    let mut prof = Profile::default();

    // λ_min of F_ν per block (file units), for the predicted certified bound.
    let identity = match opts.identity {
        None => None,
        Some(id) => {
            if id.index >= m {
                return Err(SolverError::Options(format!("identity direction {} outside 1..={m}", id.index + 1)));
            }
            let mut w = vec![0.0; m + 1];
            w[id.index + 1] = sc.row[id.index];
            let mut d = Vec::with_capacity(nb);
            for bi in 0..nb {
                let e = op.min_eig(&w, BlockIdx::new(bi), &mut prof)?;
                let v = e.value / layout.blocks[bi].mult;
                if !(v > 0.0) {
                    return Err(SolverError::Options(format!(
                        "identity direction {} is not positive definite on block {} (lambda_min {v})",
                        id.index + 1,
                        bi + 1
                    )));
                }
                d.push(v);
            }
            Some((id, d))
        }
    };

    let (mut v, mut lambda) = match &opts.warm_y {
        None => {
            let mut v = Factors::<T>::random(&layout, &ranks0, &mut rng);
            if opts.fit_init_scale {
                fit_block_scales(op, &mut v, &mut prof);
            }
            (v, vec![0.0; m])
        }
        Some(y0) => warm_start(op, y0, &rank_max, &mut rng, &mut prof)?,
    };
    let n_total: usize = layout.blocks.iter().map(|s| s.n * s.width()).sum();
    let rho0 = opts.rho0.unwrap_or(1.0 / n_total.max(1) as f64);
    let mut rho = Rho::new(rho0).ok_or_else(|| SolverError::Options(format!("rho0 = {rho0} must be positive")))?;
    let mut work = Work {
        wt: vec![T::ZERO; m + 1],
        qt: vec![T::ZERO; m + 1],
        q1: vec![0.0; m + 1],
        q2: vec![0.0; m + 1],
    };
    let mut ax = vec![0.0; m + 1];
    eval_ax(op, &v, &mut ax, &mut work.qt, &mut prof);

    let start = Instant::now();
    let mut elapsed_ns: u64 = 0;
    let mut pinf_prev = f64::INFINITY;
    let mut inner_cap = opts.max_inner;
    let mut pinf_best = f64::INFINITY;
    let mut last: Option<IterRecord> = None;
    let mut y = vec![0.0; m];
    let mut status = Status::MaxOuter;
    let upper = opts.sense.scale > 0.0;
    // The warm-start dual is iteration 0, so a polish never returns a worse
    // predicted bound than it was given.
    let mut best: Option<Best> = match (&opts.warm_y, &identity) {
        (Some(y0), Some((id, d))) => {
            let mut w = vec![1.0; m + 1];
            for i in 0..m {
                w[i + 1] = -lambda[i];
            }
            let mut t: f64 = 0.0;
            for (bi, &db) in d.iter().enumerate() {
                let e = op.min_eig(&w, BlockIdx::new(bi), &mut prof)?;
                let lm = sc.obj * e.value / layout.blocks[bi].mult;
                t = t.max((-lm).max(0.0) / db);
            }
            let cty: f64 = y0.iter().zip(&b_file).map(|(a, c)| a * c).sum();
            let predicted = opts.sense.scale * (cty + id.c_nu * t) + opts.sense.offset;
            Some(Best { iter: 0, y: y0.clone(), predicted })
        }
        _ => None,
    };

    for k in 1..=opts.max_outer {
        let it_start = Instant::now();
        let p0 = prof.clone();
        let _outer = info_span!("outer", k).entered();
        eval_ax(op, &v, &mut ax, &mut work.qt, &mut prof);

        let mut inner_tol = (0.1 * pinf_prev).clamp(0.1 * opts.tol, 1e-1);
        if let Some(c) = opts.inner_tol_rho {
            inner_tol = inner_tol.max(c / rho.get());
        }
        let mut inner_iters = 0;
        let mut steps = StepStats::default();
        let mut rank_steps = Vec::new();
        let mut lbfgs_bytes = 0;
        let mut lbfgs_pairs;
        let mut converged;
        let mut stalled;
        let mut cap_hit = false;
        let mut grad_rel;
        let mut eigs: Vec<EigPair>;
        let mut w64 = vec![0.0; m + 1];
        let mut rounds = 0;
        loop {
            let inner = inner_solve(
                op, &mut v, &lambda, rho.get(), &b, &mut ax, inner_tol, c_norm_solver, opts, inner_cap, &mut work, &mut prof, k, obs,
            )?;
            inner_iters += inner.iters;
            if opts.adaptive_inner && !inner.converged && !inner.stalled && inner.iters >= inner_cap {
                inner_cap = (2 * inner_cap).min(8 * opts.max_inner);
            }
            steps.merge(&inner.steps);
            lbfgs_bytes = lbfgs_bytes.max(inner.lbfgs_bytes);
            lbfgs_pairs = inner.lbfgs_pairs;
            converged = inner.converged;
            stalled = inner.stalled;
            cap_hit |= inner.cap_hit;
            grad_rel = inner.grad_rel;

            // S(λ − ρr) is S at the next multiplier.
            w64[0] = 1.0;
            for i in 0..m {
                w64[i + 1] = -(lambda[i] - rho.get() * (ax[i + 1] - b[i]));
            }
            let _dual = info_span!("dual_check").entered();
            eigs = (0..nb)
                .map(|bi| op.min_eig(&w64, BlockIdx::new(bi), &mut prof))
                .collect::<Result<Vec<_>, _>>()?;
            drop(_dual);

            if cap_hit {
                break;
            }
            if !(opts.rank_steps && converged) || rounds >= opts.rank_steps_per_outer {
                break;
            }
            let _rs = info_span!("rank_step").entered();
            let mut took = false;
            for (bi, e) in eigs.iter().enumerate() {
                let spec = &layout.blocks[bi];
                let phys = sc.obj * e.value / spec.mult;
                if phys >= -opts.tol * (1.0 + sc.c_norm) {
                    continue;
                }
                let bidx = BlockIdx::new(bi);
                let grow = spec.kind != BlockKind::Lp && v.rank(bidx) < rank_max[bi];
                if spec.kind != BlockKind::Lp && !grow {
                    continue;
                }
                let mut v2 = if grow { v.with_new_column(bidx) } else { v.clone() };
                let mut d = v2.zeros_like();
                d.set_last_column(bidx, &e.vector);
                op.apply_a(&v2, Some(&d), &mut work.qt, &mut prof);
                for (q, t) in work.q1.iter_mut().zip(&work.qt) {
                    *q = 2.0 * t.to_f64();
                }
                op.apply_a(&d, None, &mut work.qt, &mut prof);
                for (q, t) in work.q2.iter_mut().zip(&work.qt) {
                    *q = t.to_f64();
                }
                let (tau, df) = prof.run(Kernel::LineSearch, 14 * m as u64 + 64, || {
                    let c = linesearch::quartic(&ax, &b, &lambda, rho.get(), &work.q1, &work.q2);
                    linesearch::argmin(&c, TAU_CAP)
                });
                rank_steps.push(RankStep {
                    block: bi + 1,
                    lambda_min: phys,
                    tau,
                    lagrangian_change: df,
                    grew: grow && tau > 0.0,
                });
                if tau > 0.0 && tau < TAU_CAP {
                    v2.axpy(T::from_f64(tau), &d);
                    v = v2;
                    eval_ax(op, &v, &mut ax, &mut work.qt, &mut prof);
                    took = true;
                }
            }
            drop(_rs);
            rounds += 1;
            if !took {
                break;
            }
        }

        // Multiplier and penalty updates, then file-unit metrics.
        let update = !(opts.safe_multipliers && !converged);
        let mut r2 = 0.0;
        let mut worst = (0usize, 0.0f64);
        for i in 0..m {
            let r = ax[i + 1] - b[i];
            if update {
                lambda[i] -= rho.get() * r;
            }
            let rf = r * sc.row[i];
            r2 += rf * rf;
            if rf.abs() > worst.1.abs() {
                worst = (i + 1, rf);
            }
        }
        let pinf = r2.sqrt() / (1.0 + sc.b_norm);
        for i in 0..m {
            y[i] = -sc.obj * lambda[i] / sc.row[i];
        }
        let primal = PrimalObjective(-sc.obj * ax[0]);
        let dual = DualObjective(y.iter().zip(&b_file).map(|(a, c)| a * c).sum());
        let gap = (primal.0 - dual.0).abs() / (1.0 + primal.0.abs() + dual.0.abs());
        let blocks: Vec<BlockDual> = eigs
            .iter()
            .enumerate()
            .map(|(bi, e)| BlockDual {
                block: bi + 1,
                lambda_min: sc.obj * e.value / layout.blocks[bi].mult,
                eig_residual: sc.obj * e.residual / layout.blocks[bi].mult,
                method: e.method,
                eig_iters: e.iters,
            })
            .collect();
        let lam_min = blocks.iter().map(|b| b.lambda_min).fold(f64::INFINITY, f64::min);
        let dinf = (-lam_min).max(0.0) / (1.0 + sc.c_norm);
        let rho_used = rho.get();
        // Residual balancing: grow ρ while the primal lags; once the primal
        // is feasible and the dual side lags with an unconverged inner solve,
        // the subproblem is too stiff, so shrink ρ back toward ρ₀.
        let rho_change = if !update {
            rho = rho.grow(opts.rho_factor, opts.rho_max);
            RhoChange::Grow
        } else if pinf > opts.tol && pinf > 0.5 * pinf_prev {
            rho = rho.grow(opts.rho_factor, opts.rho_max);
            RhoChange::Grow
        } else if pinf <= opts.tol && (dinf > opts.tol || gap > opts.tol) && !converged && rho.get() > rho0 {
            rho = rho.shrink(opts.rho_factor, rho0);
            RhoChange::Shrink
        } else {
            RhoChange::Keep
        };
        pinf_prev = pinf;
        pinf_best = pinf_best.min(pinf);
        let diverged = opts.diverge_stop && pinf > 1e-2 && pinf > 1e3 * pinf_best;
        let done = pinf <= opts.tol && dinf <= opts.tol && gap <= opts.tol;

        // The certifier shifts y along F_ν by t = max_b max(0, −λ_min,b)/d_b.
        let predicted = identity.as_ref().map(|(id, d)| {
            let t = blocks.iter().zip(d).map(|(bd, &db)| (-bd.lambda_min).max(0.0) / db).fold(0.0, f64::max);
            opts.sense.scale * (dual.0 + id.c_nu * t) + opts.sense.offset
        });
        if let Some(p) = predicted {
            let better = match &best {
                None => true,
                Some(b) => {
                    let margin = 1e-12 * b.predicted.abs();
                    if upper { p < b.predicted - margin } else { p > b.predicted + margin }
                }
            };
            if better {
                best = Some(Best { iter: k, y: y.clone(), predicted: p });
            }
        }

        let delta = prof.since(&p0);
        let rec = IterRecord {
            iter: k,
            precision: T::NAME,
            deterministic: opts.deterministic,
            inner_iters,
            inner_cap,
            inner_converged: converged,
            inner_stalled: stalled,
            line_search_cap_hit: cap_hit,
            grad_rel,
            rho: rho_used,
            rho_change,
            rank: v.ranks(),
            rank_steps,
            steps,
            lbfgs_pairs,
            primal_obj: primal,
            dual_obj: dual,
            raw_physical_bound: opts.sense.scale * dual.0 + opts.sense.offset,
            predicted_certified: predicted,
            multipliers_updated: update,
            v_norm2: v.dot(&v).to_f64(),
            y_norm: y.iter().map(|x| x * x).sum::<f64>().sqrt(),
            worst_row: worst.0,
            worst_residual: worst.1,
            pinf,
            dinf,
            gap,
            blocks,
            kernels: delta.counts(),
            bytes: Bytes {
                factors: v.bytes(),
                lbfgs: lbfgs_bytes,
                operator: op.bytes(),
                vectors: (6 * (m + 1)) * 8 + 2 * (m + 1) * std::mem::size_of::<T>(),
            },
            timing: None,
        };
        let iter_ns = it_start.elapsed().as_nanos() as u64;
        elapsed_ns += iter_ns;
        let kernel_ns = delta.total_nanos();
        let timing = IterTiming {
            iter: k,
            iter_ns,
            elapsed_ns,
            kernels: delta.times(),
            untimed_ns: iter_ns.saturating_sub(kernel_ns),
            rss_bytes: crate::trace::rss_bytes(),
        };
        drop(_outer);
        obs.iteration(&rec, &timing, &y)?;
        if obs.factor_every().is_some_and(|e| e > 0 && k % e == 0) {
            obs.factor(k, &v.to_f64())?;
        }
        last = Some(rec);
        if done {
            status = Status::Converged;
            break;
        }
        if diverged {
            status = Status::Diverged;
            break;
        }
        if let (Some(target), Some(b)) = (opts.target_bound, &best) {
            if (upper && b.predicted <= target) || (!upper && b.predicted >= target) {
                status = Status::TargetReached;
                break;
            }
        }
        if let (Some(p), Some(b)) = (opts.patience, &best) {
            if k - b.iter >= p {
                status = Status::NoImprovement;
                break;
            }
        }
        if cap_hit || (stalled && inner_iters == 0) {
            status = Status::Stalled;
            break;
        }
        if let Some(limit) = opts.time_limit {
            if start.elapsed().as_secs_f64() >= limit {
                status = Status::TimeLimit;
                break;
            }
        }
    }
    let last = last.ok_or_else(|| SolverError::Numerical("no outer iteration ran".into()))?;
    Ok(Solution { status, y, last, best, v: v.to_f64() })
}

/// λ₀ = −y in solver units. By complementary slackness X* lives where F(y)
/// is near singular, so V₀ takes the eigenvectors of each SDP block's
/// smallest eigenvalues (up to the Pataki rank) and LP entries where F(y) is
/// small; one scale s fits A(s²V₀V₀ᴴ) to b in least squares.
fn warm_start<T: Real, O: SdpOperator<T>>(
    op: &O,
    y0: &[f64],
    rank_max: &[usize],
    rng: &mut Rng,
    prof: &mut Profile,
) -> Result<(Factors<T>, Vec<f64>), SolverError> {
    let layout = op.layout();
    let m = layout.m;
    if y0.len() != m {
        return Err(SolverError::Options(format!("warm y has {} entries, the instance has m = {m}", y0.len())));
    }
    if let Some(i) = y0.iter().position(|x| !x.is_finite()) {
        return Err(SolverError::Options(format!("warm y entry {} is not finite", i + 1)));
    }
    let sc = op.scaling();
    let lambda: Vec<f64> = (0..m).map(|i| -y0[i] * sc.row[i] / sc.obj).collect();
    let mut w = vec![1.0; m + 1];
    for i in 0..m {
        w[i + 1] = -lambda[i];
    }
    let ranks: Vec<usize> = layout.blocks.iter().zip(rank_max).map(|(s, &r)| if s.kind == BlockKind::Lp { 1 } else { r }).collect();
    let mut v = Factors::<T>::random(layout, &ranks, rng);
    for (bi, spec) in layout.blocks.iter().enumerate() {
        let b = BlockIdx::new(bi);
        match spec.kind {
            BlockKind::Lp => {
                let Some(diag) = op.lp_diagonal(&w, b) else { continue };
                let scale = diag.iter().cloned().fold(0.0, |a: f64, x| a.max(x.abs())).max(1e-300);
                let blk = v.block_mut(b);
                for (x, d) in blk.iter_mut().zip(&diag) {
                    *x = T::from_f64(if *d <= 1e-3 * scale { 1.0 } else { 1e-3 });
                }
            }
            BlockKind::Sym | BlockKind::Herm => {
                let Some(vecs) = op.smallest_eigvecs(&w, b, ranks[bi], prof)? else { continue };
                let wd = spec.width();
                let r = ranks[bi];
                let blk = v.block_mut(b);
                for (k, u) in vecs.iter().enumerate().take(r) {
                    for row in 0..spec.n {
                        for c in 0..wd {
                            blk[(row * r + k) * wd + c] = T::from_f64(u[row * wd + c]);
                        }
                    }
                }
            }
        }
    }
    fit_block_scales(op, &mut v, prof);
    Ok((v, lambda))
}

/// One scale per block: A(X) = Σ_b s_b a_b, fitted to b with rows weighted
/// by 1/(1+|b_i|) so a large right-hand side (a trace row) cannot set the
/// scale of every block.
fn fit_block_scales<T: Real, O: SdpOperator<T>>(op: &O, v: &mut Factors<T>, prof: &mut Profile) {
    let layout = op.layout();
    let m = layout.m;
    let nb = layout.blocks.len();
    let b = op.rhs();
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(nb);
    let mut a = vec![T::ZERO; m + 1];
    for bi in 0..nb {
        let mut only = v.zeros_like();
        only.block_mut(BlockIdx::new(bi)).copy_from_slice(v.block(BlockIdx::new(bi)));
        op.apply_a(&only, None, &mut a, prof);
        cols.push((0..m).map(|i| a[i + 1].to_f64() / (1.0 + b[i].abs())).collect());
    }
    let rhs: Vec<f64> = (0..m).map(|i| b[i] / (1.0 + b[i].abs())).collect();
    let s = nonneg_lsq(&cols, &rhs);
    for (bi, &sb) in s.iter().enumerate() {
        let f = T::from_f64(sb.sqrt());
        v.block_mut(BlockIdx::new(bi)).iter_mut().for_each(|x| *x *= f);
    }
}

/// Least squares min ‖Σ_j s_j c_j − r‖ over s ≥ 0 for a handful of columns,
/// by active-set elimination on the normal equations. A column that is all
/// zero, or whose coefficient would be negative, gets a small positive scale
/// so its block still has a starting point.
fn nonneg_lsq(cols: &[Vec<f64>], r: &[f64]) -> Vec<f64> {
    let k = cols.len();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    let mut active: Vec<bool> = cols.iter().map(|c| dot(c, c) > 0.0).collect();
    let mut s = vec![0.0; k];
    for _ in 0..k {
        let idx: Vec<usize> = (0..k).filter(|&j| active[j]).collect();
        let n = idx.len();
        if n == 0 {
            break;
        }
        // Normal equations G x = h on the active columns, Gaussian elimination
        // with partial pivoting.
        let mut g: Vec<Vec<f64>> = idx.iter().map(|&p| idx.iter().map(|&q| dot(&cols[p], &cols[q])).collect()).collect();
        let mut h: Vec<f64> = idx.iter().map(|&p| dot(&cols[p], r)).collect();
        for c in 0..n {
            let piv = (c..n).max_by(|&x, &y| g[x][c].abs().total_cmp(&g[y][c].abs())).unwrap_or(c);
            g.swap(c, piv);
            h.swap(c, piv);
            if g[c][c].abs() < 1e-300 {
                continue;
            }
            for rr in c + 1..n {
                let f = g[rr][c] / g[c][c];
                for cc in c..n {
                    g[rr][cc] -= f * g[c][cc];
                }
                h[rr] -= f * h[c];
            }
        }
        let mut x = vec![0.0; n];
        for c in (0..n).rev() {
            let t: f64 = (c + 1..n).map(|cc| g[c][cc] * x[cc]).sum();
            x[c] = if g[c][c].abs() < 1e-300 { 0.0 } else { (h[c] - t) / g[c][c] };
        }
        match x.iter().position(|&xi| !(xi > 0.0)) {
            Some(bad) => active[idx[bad]] = false,
            None => {
                for (j, &p) in idx.iter().enumerate() {
                    s[p] = x[j];
                }
                break;
            }
        }
    }
    let floor = s.iter().cloned().fold(0.0, f64::max).max(1.0) * 1e-6;
    s.iter().map(|&x| if x > 0.0 { x } else { floor }).collect()
}

/// Keeps the serialized trace lines in memory.
#[derive(Default)]
pub struct IterRecordSink {
    pub lines: Vec<String>,
}

impl Observer for IterRecordSink {
    fn iteration(&mut self, rec: &IterRecord, _timing: &IterTiming, _y: &[f64]) -> Result<(), SolverError> {
        let s = serde_json::to_string(rec).map_err(|e| SolverError::Numerical(format!("cannot serialize record: {e}")))?;
        self.lines.push(s);
        Ok(())
    }
}

/// The PrecGD right preconditioner (VᵀV + ηI)⁻¹ for each symmetric block and
/// 1/(v² + η) for each LP block; Hermitian blocks are left unpreconditioned.
struct Precond {
    blocks: Vec<PBlock>,
}

enum PBlock {
    Gram { r: usize, inv: Vec<f64> },
    Diag(Vec<f64>),
    Identity,
}

impl Precond {
    fn new<T: Real>(v: &Factors<T>, eta: f64) -> Self {
        let mut blocks = Vec::with_capacity(v.n_blocks());
        for bi in 0..v.n_blocks() {
            let b = BlockIdx::new(bi);
            let data = v.block(b);
            let (n, r) = (v.n(b), v.rank(b));
            match v.kind(b) {
                BlockKind::Sym => {
                    let mut g = faer::Mat::<f64>::zeros(r, r);
                    for i in 0..n {
                        let row = &data[i * r..(i + 1) * r];
                        for k in 0..r {
                            let vk = row[k].to_f64();
                            for l in 0..=k {
                                g[(k, l)] += vk * row[l].to_f64();
                            }
                        }
                    }
                    let tr: f64 = (0..r).map(|k| g[(k, k)]).sum();
                    let shift = eta + 1e-12 * tr / r as f64 + 1e-300;
                    for k in 0..r {
                        g[(k, k)] += shift;
                        for l in 0..k {
                            g[(l, k)] = g[(k, l)];
                        }
                    }
                    match g.llt(faer::Side::Lower) {
                        Ok(llt) => {
                            use faer::linalg::solvers::Solve;
                            let inv = llt.solve(faer::Mat::<f64>::identity(r, r));
                            blocks.push(PBlock::Gram { r, inv: (0..r * r).map(|t| inv[(t / r, t % r)]).collect() });
                        }
                        Err(_) => blocks.push(PBlock::Identity),
                    }
                }
                BlockKind::Lp => blocks.push(PBlock::Diag(data.iter().map(|x| 1.0 / (x.to_f64().powi(2) + eta + 1e-300)).collect())),
                BlockKind::Herm => blocks.push(PBlock::Identity),
            }
        }
        Precond { blocks }
    }

    fn apply<T: Real>(&self, q: &mut Factors<T>) {
        for (bi, pb) in self.blocks.iter().enumerate() {
            let b = BlockIdx::new(bi);
            let n = q.n(b);
            let qb = q.block_mut(b);
            match pb {
                PBlock::Gram { r, inv } => {
                    let r = *r;
                    let mut tmp = vec![0.0f64; r];
                    for i in 0..n {
                        let row = &mut qb[i * r..(i + 1) * r];
                        for (l, t) in tmp.iter_mut().enumerate() {
                            *t = (0..r).map(|k| row[k].to_f64() * inv[k * r + l]).sum();
                        }
                        for (x, t) in row.iter_mut().zip(&tmp) {
                            *x = T::from_f64(*t);
                        }
                    }
                }
                PBlock::Diag(d) => {
                    for (x, dj) in qb.iter_mut().zip(d) {
                        *x = T::from_f64(x.to_f64() * dj);
                    }
                }
                PBlock::Identity => {}
            }
        }
    }
}
