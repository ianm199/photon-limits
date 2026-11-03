//! Dual recovery from a primal factor. At an optimal X = VVᴴ complementary
//! slackness gives S(λ)·V = 0 with S(λ) = C − Σ λᵢAᵢ, which is linear in λ.
//! `recover_dual` solves min_λ ‖S(λ)·V‖_F² by CGLS, matrix-free: B·λ =
//! Σ λᵢAᵢV is one `apply_s` and Bᵀ·Z = (⟨AᵢV, Z⟩)ᵢ is one `apply_a(V, Z)`.
//! The least-squares λ leaves S(λ) singular on range(V) but says nothing
//! about the complement, so λ_min of S is checked separately.

use serde::Serialize;

use crate::factors::Factors;
use crate::operator::SdpOperator;
use crate::profile::Profile;

#[derive(Clone, Debug)]
pub struct RecoverOptions {
    pub max_iter: usize,
    /// Stop when ‖Bᵀr‖ ≤ tol·‖Bᵀr₀‖.
    pub tol: f64,
    /// Target (C − shift·I)V instead of CV (solver units), so the recovered
    /// S(λ) equals shift·I on range(V).
    pub shift: f64,
    /// Multipliers held at zero (0-based); CGLS runs on the other columns.
    pub fixed: Vec<usize>,
}

#[derive(Clone, Debug, Serialize)]
pub struct RecoverStats {
    pub iters: usize,
    /// ‖S(λ)·V‖_F / ‖C·V‖_F before and after, solver units.
    pub residual0: f64,
    pub residual: f64,
    /// ‖Bᵀr‖ / ‖Bᵀr₀‖ at exit.
    pub normal_rel: f64,
}

fn s_times_v<O: SdpOperator<f64>>(op: &O, w0: f64, lambda: &[f64], v: &Factors<f64>, out: &mut Factors<f64>, prof: &mut Profile) {
    let mut w = Vec::with_capacity(lambda.len() + 1);
    w.push(w0);
    w.extend(lambda.iter().map(|x| -x));
    op.apply_s(&w, v, out, prof);
}

/// Bᵀ·Z in λ coordinates: ∂/∂λᵢ of ⟨S(λ)V, Z⟩ is −⟨AᵢV, Z⟩.
fn bt<O: SdpOperator<f64>>(op: &O, v: &Factors<f64>, z: &Factors<f64>, q: &mut [f64], out: &mut [f64], prof: &mut Profile) {
    op.apply_a(v, Some(z), q, prof);
    out.copy_from_slice(&q[1..]);
}

fn pin(s: &mut [f64], fixed: &[usize]) {
    for &i in fixed {
        s[i] = 0.0;
    }
}

/// λ (solver units) minimizing ‖S(λ)·V‖_F, by CGLS from λ₀.
pub fn recover_dual<O: SdpOperator<f64>>(
    op: &O,
    v: &Factors<f64>,
    lambda0: &[f64],
    opts: &RecoverOptions,
    prof: &mut Profile,
) -> (Vec<f64>, RecoverStats) {
    let m = lambda0.len();
    let mut lambda = lambda0.to_vec();
    for &i in &opts.fixed {
        lambda[i] = 0.0;
    }
    let mut q = vec![0.0; m + 1];
    let mut cv = v.zeros_like();
    s_times_v(op, 1.0, &vec![0.0; m], v, &mut cv, prof);
    cv.axpy(-opts.shift, v);
    let cv_norm = cv.norm().max(f64::MIN_POSITIVE);
    // r = S(λ)V − shift·V; the least-squares target is Bλ ≈ (C − shift·I)V.
    let mut r = v.zeros_like();
    s_times_v(op, 1.0, &lambda, v, &mut r, prof);
    r.axpy(-opts.shift, v);
    let residual0 = r.norm() / cv_norm;
    let mut s = vec![0.0; m];
    bt(op, v, &r, &mut q, &mut s, prof);
    pin(&mut s, &opts.fixed);
    let mut p = s.clone();
    let mut gamma: f64 = s.iter().map(|x| x * x).sum();
    let gamma0 = gamma.max(f64::MIN_POSITIVE);
    let mut bp = v.zeros_like();
    let mut iters = 0;
    while iters < opts.max_iter && gamma.sqrt() > opts.tol * gamma0.sqrt() {
        // B·p = Σ pᵢAᵢV = −S(p)V with the C term off.
        s_times_v(op, 0.0, &p, v, &mut bp, prof);
        bp.scale(-1.0);
        let bp2 = bp.dot(&bp);
        if !(bp2 > 0.0) {
            break;
        }
        let alpha = gamma / bp2;
        for (l, pi) in lambda.iter_mut().zip(&p) {
            *l += alpha * pi;
        }
        r.axpy(-alpha, &bp);
        bt(op, v, &r, &mut q, &mut s, prof);
        pin(&mut s, &opts.fixed);
        let g2: f64 = s.iter().map(|x| x * x).sum();
        let beta = g2 / gamma;
        gamma = g2;
        for (pi, si) in p.iter_mut().zip(&s) {
            *pi = si + beta * *pi;
        }
        iters += 1;
    }
    s_times_v(op, 1.0, &lambda, v, &mut r, prof);
    r.axpy(-opts.shift, v);
    let stats = RecoverStats { iters, residual0, residual: r.norm() / cv_norm, normal_rel: (gamma / gamma0).sqrt() };
    (lambda, stats)
}

/// Recovers y (file units) from V starting at y₀ and reports what the
/// certifier will see: λ_min of F(y) per block, the identity shift t, and
/// the predicted certified bound sense·(cᵀy + c_ν t). `c` is the SDPA
/// objective, `nu` the identity direction (0-based).
pub fn recover_report<O: SdpOperator<f64>>(
    op: &O,
    v: &Factors<f64>,
    y0: &[f64],
    c: &[f64],
    nu: usize,
    sense: crate::alm::Sense,
    opts: &RecoverOptions,
) -> Result<(Vec<f64>, serde_json::Value), crate::error::SolverError> {
    let layout = op.layout().clone();
    let sc = op.scaling().clone();
    let m = layout.m;
    let lambda0: Vec<f64> = (0..m).map(|i| -y0[i] * sc.row[i] / sc.obj).collect();
    let mut prof = Profile::default();
    let t = std::time::Instant::now();
    let (lambda, stats) = recover_dual(op, v, &lambda0, opts, &mut prof);
    let recover_s = t.elapsed().as_secs_f64();
    let y: Vec<f64> = (0..m).map(|i| -sc.obj * lambda[i] / sc.row[i]).collect();
    let mut w = vec![1.0; m + 1];
    for i in 0..m {
        w[i + 1] = -lambda[i];
    }
    let mut w_nu = vec![0.0; m + 1];
    w_nu[nu + 1] = sc.row[nu];
    let mut blocks = Vec::new();
    let mut shift: f64 = 0.0;
    let t = std::time::Instant::now();
    for bi in 0..layout.blocks.len() {
        let mult = layout.blocks[bi].mult;
        let e = op.min_eig(&w, crate::types::BlockIdx::new(bi), &mut prof)?;
        let d = op.min_eig(&w_nu, crate::types::BlockIdx::new(bi), &mut prof)?;
        let lm = sc.obj * e.value / mult;
        let db = d.value / mult;
        shift = shift.max((-lm).max(0.0) / db);
        blocks.push(serde_json::json!({"block": bi + 1, "lambda_min": lm, "eig_residual": sc.obj * e.residual / mult,
            "method": e.method, "identity_lambda_min": db}));
    }
    let eig_s = t.elapsed().as_secs_f64();
    let cty: f64 = y.iter().zip(c).map(|(a, b)| a * b).sum();
    let mut ax = vec![0.0; m + 1];
    op.apply_a(v, None, &mut ax, &mut prof);
    let primal = -sc.obj * ax[0];
    let pinf = (0..m).map(|i| ((ax[i + 1] - op.rhs()[i]) * sc.row[i]).powi(2)).sum::<f64>().sqrt() / (1.0 + sc.b_norm);
    let report = serde_json::json!({
        "ranks": v.ranks(), "max_iter": opts.max_iter, "tol": opts.tol, "cgls": stats, "recover_s": recover_s, "eig_s": eig_s,
        "primal_obj": primal, "pinf": pinf, "dual_obj": cty, "gap": (primal - cty).abs() / (1.0 + primal.abs() + cty.abs()),
        "blocks": blocks, "identity_shift": shift,
        "predicted_certified": sense.scale * (cty + c[nu] * shift) + sense.offset,
        "raw_physical_bound": sense.scale * cty + sense.offset,
    });
    Ok((y, report))
}
