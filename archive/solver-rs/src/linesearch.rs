//! Exact line search on the augmented Lagrangian.
//!
//! Along V + τD, A((V+τD)(V+τD)ᴴ) = a + τq₁ + τ²q₂, so with residual
//! R = a − b the change in L is the quartic c₁τ + c₂τ² + c₃τ³ + c₄τ⁴.
//! Row 0 of a, q₁, q₂ is the objective.

/// Quartic coefficients [c₁, c₂, c₃, c₄] of L(τ) − L(0).
pub fn quartic(ax: &[f64], b: &[f64], lambda: &[f64], rho: f64, q1: &[f64], q2: &[f64]) -> [f64; 4] {
    let (mut c1, mut c2, mut c3, mut c4) = (q1[0], q2[0], 0.0, 0.0);
    for i in 0..b.len() {
        let r = ax[i + 1] - b[i];
        let g = -lambda[i] + rho * r;
        let (a1, a2) = (q1[i + 1], q2[i + 1]);
        c1 += g * a1;
        c2 += g * a2 + 0.5 * rho * a1 * a1;
        c3 += rho * a1 * a2;
        c4 += 0.5 * rho * a2 * a2;
    }
    [c1, c2, c3, c4]
}

pub fn eval(c: &[f64; 4], t: f64) -> f64 {
    t * (c[0] + t * (c[1] + t * (c[2] + t * c[3])))
}

/// Minimizer of the quartic over [0, tau_max]. Ties go to the smallest τ.
/// Returns (τ, L(τ) − L(0)).
pub fn argmin(c: &[f64; 4], tau_max: f64) -> (f64, f64) {
    let mut cands = vec![0.0];
    if tau_max.is_finite() {
        cands.push(tau_max);
    }
    // L'(τ) = c₁ + 2c₂τ + 3c₃τ² + 4c₄τ³.
    for r in cubic_roots(4.0 * c[3], 3.0 * c[2], 2.0 * c[1], c[0]) {
        if r > 0.0 && r <= tau_max {
            cands.push(r);
        }
    }
    let mut best = (0.0, 0.0);
    for &t in &cands {
        let f = eval(c, t);
        if f < best.1 || (f == best.1 && t < best.0) {
            best = (t, f);
        }
    }
    best
}

/// Real roots of a x³ + b x² + c x + d, polished by Newton steps.
pub fn cubic_roots(a: f64, b: f64, c: f64, d: f64) -> Vec<f64> {
    let scale = a.abs().max(b.abs()).max(c.abs()).max(d.abs());
    if scale == 0.0 || !scale.is_finite() {
        return Vec::new();
    }
    let (a, b, c, d) = (a / scale, b / scale, c / scale, d / scale);
    let mut roots = if a.abs() < 1e-14 {
        quadratic_roots(b, c, d)
    } else {
        let (p, q, s) = (b / a, c / a, d / a);
        // Depressed cubic t³ + P t + Q with x = t − p/3.
        let pp = q - p * p / 3.0;
        let qq = 2.0 * p * p * p / 27.0 - p * q / 3.0 + s;
        let shift = -p / 3.0;
        let disc = qq * qq / 4.0 + pp * pp * pp / 27.0;
        if disc > 0.0 {
            let sq = disc.sqrt();
            let u = (-qq / 2.0 + sq).cbrt();
            let v = (-qq / 2.0 - sq).cbrt();
            vec![u + v + shift]
        } else if pp == 0.0 {
            vec![shift]
        } else {
            let m = 2.0 * (-pp / 3.0).sqrt();
            let arg = (3.0 * qq / (pp * m)).clamp(-1.0, 1.0);
            let theta = arg.acos() / 3.0;
            (0..3).map(|k| m * (theta - std::f64::consts::TAU * k as f64 / 3.0).cos() + shift).collect()
        }
    };
    for r in &mut roots {
        for _ in 0..3 {
            let f = ((a * *r + b) * *r + c) * *r + d;
            let df = (3.0 * a * *r + 2.0 * b) * *r + c;
            if df != 0.0 {
                let step = f / df;
                if step.is_finite() {
                    *r -= step;
                }
            }
        }
    }
    roots.retain(|r| r.is_finite());
    roots
}

fn quadratic_roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a.abs() < 1e-14 {
        return if b != 0.0 { vec![-c / b] } else { Vec::new() };
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return Vec::new();
    }
    let sq = disc.sqrt();
    let q = -0.5 * (b + b.signum() * sq);
    let mut r = Vec::new();
    if q != 0.0 {
        r.push(q / a);
        r.push(c / q);
    } else {
        r.push(0.0);
    }
    r
}
