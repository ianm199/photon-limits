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
}

impl Default for Options {
    fn default() -> Self {
        Options {
            tol: 1e-6,
            max_outer: 300,
            max_inner: 500,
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
}

#[derive(Clone, Debug)]
pub struct Solution {
    pub status: Status,
    /// SDPA y in file units.
    pub y: Vec<f64>,
    pub last: IterRecord,
}

/// Receives every outer iteration. `y` is the SDPA y in file units.
/// What the penalty update did after an outer iteration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum RhoChange {
    Grow,
    Shrink,
    Keep,
}

pub trait Observer {
    fn iteration(&mut self, rec: &IterRecord, timing: &IterTiming, y: &[f64]) -> Result<(), SolverError>;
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
    work: &mut Work<T>,
    prof: &mut Profile,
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
    for it in 0..opts.max_inner {
        let gn = prof.run(Kernel::Vector, 2 * n, || g.norm());
        res.grad_rel = gn / (1.0 + c_norm);
        if !res.grad_rel.is_finite() {
            return Err(SolverError::Numerical(format!("gradient norm is {gn} at inner iteration {it}")));
        }
        if res.grad_rel <= tol {
            res.converged = true;
            break;
        }
        hist.direction(&g, &mut d, prof);
        let slope = prof.run(Kernel::Vector, 2 * n, || g.dot(&d).to_f64());
        if !(slope < 0.0) {
            prof.run(Kernel::Vector, 2 * n, || {
                d.copy_from(&g);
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
        let (tau, _) = prof.run(Kernel::LineSearch, 14 * m + 64, || {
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
    let mut v = Factors::<T>::random(&layout, &ranks0, &mut rng);
    let mut prof = Profile::default();
    let mut lambda = vec![0.0; m];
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
    let mut last: Option<IterRecord> = None;
    let mut y = vec![0.0; m];
    let mut status = Status::MaxOuter;

    for k in 1..=opts.max_outer {
        let it_start = Instant::now();
        let p0 = prof.clone();
        let _outer = info_span!("outer", k).entered();
        eval_ax(op, &v, &mut ax, &mut work.qt, &mut prof);

        let inner_tol = (0.1 * pinf_prev).clamp(0.1 * opts.tol, 1e-1);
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
                op, &mut v, &lambda, rho.get(), &b, &mut ax, inner_tol, c_norm_solver, opts, &mut work, &mut prof,
            )?;
            inner_iters += inner.iters;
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
        let mut r2 = 0.0;
        for i in 0..m {
            let r = ax[i + 1] - b[i];
            lambda[i] -= rho.get() * r;
            r2 += (r * sc.row[i]).powi(2);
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
            })
            .collect();
        let lam_min = blocks.iter().map(|b| b.lambda_min).fold(f64::INFINITY, f64::min);
        let dinf = (-lam_min).max(0.0) / (1.0 + sc.c_norm);
        let rho_used = rho.get();
        // Residual balancing: grow ρ while the primal lags; once the primal
        // is feasible and the dual side lags with an unconverged inner solve,
        // the subproblem is too stiff, so shrink ρ back toward ρ₀.
        let rho_change = if pinf > opts.tol && pinf > 0.5 * pinf_prev {
            rho = rho.grow(opts.rho_factor, opts.rho_max);
            RhoChange::Grow
        } else if pinf <= opts.tol && (dinf > opts.tol || gap > opts.tol) && !converged && rho.get() > rho0 {
            rho = rho.shrink(opts.rho_factor, rho0);
            RhoChange::Shrink
        } else {
            RhoChange::Keep
        };
        pinf_prev = pinf;
        let done = pinf <= opts.tol && dinf <= opts.tol && gap <= opts.tol;

        let delta = prof.since(&p0);
        let rec = IterRecord {
            iter: k,
            precision: T::NAME,
            deterministic: opts.deterministic,
            inner_iters,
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
        last = Some(rec);
        if done {
            status = Status::Converged;
            break;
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
    Ok(Solution { status, y, last })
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
