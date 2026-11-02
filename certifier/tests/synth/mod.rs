//! Synthetic dense-ldos instances with a known optimum (test-only).
//!
//! Construction, for N pixels (README.md, "dense-ldos", for the notation):
//! choose a Hermitian positive definite T = c I + R, an anti-Hermitian A,
//! per-pixel gamma_r = (1 + i) eps_r with eps_r in {1/2, 1, 2}, and a
//! polarization P. Put M = diag(gamma)^-1 (T + A), G = chi^-1 I - M with
//! chi = (1 + i)/2 (so chi^-1 = 1 - i), E = M P, q = -T P + gamma o E / 2,
//! rho_vac = 1/4 and g = conj(q). With w_re = -1, w_im = 1 the multipliers
//!
//!   y_nu = sigma / kappa,  y_re,r = eps_r - y_nu,  y_im,r = -(eps_r - y_nu),
//!   sigma = P^H T P,
//!
//! give F(y) = [I; -P^H] T [I, -P], which is PSD and annihilates x = (P, 1).
//! x x^H is primal feasible (every pixel residual (M P - E)_r vanishes) with
//! objective sigma, so sigma is the exact optimum. F_nu's pixel block is
//! Herm(diag(1/eps) (T + A)), positive definite when R and A are small; kappa
//! makes the whole of F_nu positive definite.
//!
//! In exact mode every value is a short dyadic rational, so every binary64
//! operation below is exact; `check_exact` recomputes the identities in
//! rationals to confirm it.
#![allow(dead_code)]

use std::fmt::Write as _;

use num_bigint::BigInt;
use num_rational::BigRational;

pub struct Synth {
    pub n_px: usize,
    pub g: Vec<f64>,
    pub e_re: Vec<f64>,
    pub e_im: Vec<f64>,
    pub s_re: Vec<f64>,
    pub s_im: Vec<f64>,
    pub kappa: f64,
    pub sigma: f64,
    pub y: Vec<f64>,
    pub eps: Vec<f64>,
    pub p_re: Vec<f64>,
    pub p_im: Vec<f64>,
    pub c: f64,
}

fn mix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E3779B97F4A7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

/// Uniform in [-1, 1], from a hash of (seed, a, b, k). In exact mode it is
/// k/8 with an integer k in [-8, 8].
fn u(seed: u64, a: usize, b: usize, k: u64, exact: bool) -> f64 {
    let h = mix(seed ^ mix((a as u64) << 32 ^ b as u64 ^ k.wrapping_mul(0x632BE59BD9B4E019)));
    if exact {
        ((h % 17) as f64 - 8.0) / 8.0
    } else {
        (h >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

/// Small perturbation entries: (R + A)_rc for r != c, and R_rr, A_rr.
fn ra(seed: u64, r: usize, c: usize, off: f64, exact: bool) -> (f64, f64) {
    let (a, b) = (r.max(c), r.min(c));
    let rr = off * u(seed, a, b, 1, exact);
    let ri = off * u(seed, a, b, 2, exact);
    let ar = off * u(seed, a, b, 3, exact);
    let ai = off * u(seed, a, b, 4, exact);
    if r == c {
        (rr, ai)
    } else if r > c {
        // R_rc = rr + i ri, A_rc = ar + i ai
        (rr + ar, ri + ai)
    } else {
        // R_cr = conj(R_rc), A_cr = -conj(A_rc)
        (rr - ar, -ri + ai)
    }
}

pub fn eps_of(r: usize) -> f64 {
    [0.5, 1.0, 2.0][r % 3]
}

/// Builds the instance. `exact` picks dyadic inputs small enough that all
/// binary64 arithmetic is exact (N <= 64).
pub fn build(n_px: usize, seed: u64, exact: bool) -> Synth {
    let n = n_px;
    let c = 4.0f64;
    // Gershgorin: row sums of |R + A| stay below c / 8, so T and F_nu's pixel
    // block are positive definite.
    let off = if exact {
        let mut p = 1.0f64;
        while p < 64.0 * n as f64 {
            p *= 2.0;
        }
        1.0 / p
    } else {
        c / (64.0 * n as f64).sqrt() / 8.0
    };
    let eps: Vec<f64> = (0..n).map(eps_of).collect();
    let p_re: Vec<f64> = (0..n).map(|r| u(seed, r, 0, 7, exact) / 4.0).collect();
    let p_im: Vec<f64> = (0..n).map(|r| u(seed, r, 0, 8, exact) / 4.0).collect();
    let rows = certify::par::par_map(n, 16, |r| {
        // diag(gamma)^-1 = (1 - i) / (2 eps_r)
        let dinv = 1.0 / (2.0 * eps[r]);
        let mut row = vec![0.0f64; 2 * n];
        let mut sre = 0.0;
        let mut sim = 0.0;
        let mut tre = 0.0;
        let mut tim = 0.0;
        for col in 0..n {
            let (xr, xi) = ra(seed, r, col, off, exact);
            // (T + A)_rc
            let (vr, vi) = if r == col { (c + xr, xi) } else { (xr, xi) };
            // M_rc = dinv (1 - i)(vr + i vi) = dinv ((vr + vi) + i (vi - vr))
            let mr = dinv * (vr + vi);
            let mi = dinv * (vi - vr);
            row[2 * col] = if r == col { 1.0 - mr } else { -mr };
            row[2 * col + 1] = if r == col { -1.0 - mi } else { -mi };
            sre += mr * p_re[col] - mi * p_im[col];
            sim += mr * p_im[col] + mi * p_re[col];
            // T_rc = c delta + R_rc; R_rc is the Hermitian part of (R + A).
            let (rr, ri) = if r == col {
                (xr, 0.0)
            } else {
                let (yr, yi) = ra(seed, col, r, off, exact);
                ((xr + yr) / 2.0, (xi - yi) / 2.0)
            };
            let (tr, ti) = if r == col { (c + rr, 0.0) } else { (rr, ri) };
            tre += tr * p_re[col] - ti * p_im[col];
            tim += tr * p_im[col] + ti * p_re[col];
        }
        (row, sre, sim, tre, tim)
    });
    let mut g = Vec::with_capacity(2 * n * n);
    let mut e_re = vec![0.0f64; n];
    let mut e_im = vec![0.0f64; n];
    let mut tp_re = vec![0.0f64; n];
    let mut tp_im = vec![0.0f64; n];
    for (r, (row, sre, sim, tre, tim)) in rows.into_iter().enumerate() {
        g.extend_from_slice(&row);
        e_re[r] = sre;
        e_im[r] = sim;
        tp_re[r] = tre;
        tp_im[r] = tim;
    }
    // q = -T P + gamma o E / 2, gamma = (1 + i) eps
    let mut s_re = vec![0.0f64; n];
    let mut s_im = vec![0.0f64; n];
    let mut sigma = 0.0f64;
    let mut e2 = 0.0f64;
    for r in 0..n {
        let (gr, gi) = (eps[r], eps[r]);
        let qr = -tp_re[r] + (gr * e_re[r] - gi * e_im[r]) / 2.0;
        let qi = -tp_im[r] + (gr * e_im[r] + gi * e_re[r]) / 2.0;
        // g = 4 rho conj(q) with rho = 1/4
        s_re[r] = qr;
        s_im[r] = -qi;
        sigma += p_re[r] * tp_re[r] + p_im[r] * tp_im[r];
        e2 += e_re[r] * e_re[r] + e_im[r] * e_im[r];
    }
    let mut kappa = 1.0f64;
    while kappa < 64.0 * e2 / c + 1.0 {
        kappa *= 2.0;
    }
    let y_nu = sigma / kappa;
    let mut y = Vec::with_capacity(2 * n + 1);
    for &e in &eps {
        y.push(e - y_nu);
        y.push(-(e - y_nu));
    }
    y.push(y_nu);
    Synth {
        n_px: n,
        g,
        e_re,
        e_im,
        s_re,
        s_im,
        kappa,
        sigma,
        y,
        eps,
        p_re,
        p_im,
        c,
    }
}

pub fn q64(x: f64) -> BigRational {
    BigRational::from_float(x).expect("finite")
}

/// Exact optimum sigma = P^H T P recomputed in rationals from the instance's
/// own data, and the checks that make it the optimum: G, E, g and y are the
/// exact values of the construction.
pub fn check_exact(s: &Synth, seed: u64) -> BigRational {
    let n = s.n_px;
    let half = BigRational::new(BigInt::from(1), BigInt::from(2));
    let off = {
        let mut p = 1.0f64;
        while p < 64.0 * n as f64 {
            p *= 2.0;
        }
        1.0 / p
    };
    let mut sigma = BigRational::from_integer(0.into());
    for r in 0..n {
        let dinv = q64(1.0) / (q64(2.0) * q64(s.eps[r]));
        let (mut er, mut ei, mut tr_, mut ti_) = (q64(0.0), q64(0.0), q64(0.0), q64(0.0));
        for col in 0..n {
            let (xr, xi) = ra(seed, r, col, off, true);
            let (vr, vi) = if r == col {
                (q64(s.c) + q64(xr), q64(xi))
            } else {
                (q64(xr), q64(xi))
            };
            let mr = &dinv * (&vr + &vi);
            let mi = &dinv * (&vi - &vr);
            let k = 2 * (r * n + col);
            let (gr, gi) = if r == col {
                (q64(1.0) - &mr, q64(-1.0) - &mi)
            } else {
                (-&mr, -&mi)
            };
            assert_eq!(q64(s.g[k]), gr, "G[{r},{col}] re not exact");
            assert_eq!(q64(s.g[k + 1]), gi, "G[{r},{col}] im not exact");
            er += &mr * q64(s.p_re[col]) - &mi * q64(s.p_im[col]);
            ei += &mr * q64(s.p_im[col]) + &mi * q64(s.p_re[col]);
            let (rr, ri) = if r == col {
                (q64(xr), q64(0.0))
            } else {
                let (yr, yi) = ra(seed, col, r, off, true);
                ((q64(xr) + q64(yr)) * &half, (q64(xi) - q64(yi)) * &half)
            };
            let (t_r, t_i) = if r == col {
                (q64(s.c) + rr, q64(0.0))
            } else {
                (rr, ri)
            };
            tr_ += &t_r * q64(s.p_re[col]) - &t_i * q64(s.p_im[col]);
            ti_ += &t_r * q64(s.p_im[col]) + &t_i * q64(s.p_re[col]);
        }
        assert_eq!(q64(s.e_re[r]), er);
        assert_eq!(q64(s.e_im[r]), ei);
        let e = q64(s.eps[r]);
        let qr = -&tr_ + (&e * &er - &e * &ei) * &half;
        let qi = -&ti_ + (&e * &ei + &e * &er) * &half;
        assert_eq!(q64(s.s_re[r]), qr);
        assert_eq!(q64(s.s_im[r]), -qi);
        sigma += q64(s.p_re[r]) * &tr_ + q64(s.p_im[r]) * &ti_;
    }
    assert_eq!(q64(s.sigma), sigma, "sigma not exact");
    let y_nu = &sigma / q64(s.kappa);
    assert_eq!(q64(s.y[2 * n]), y_nu, "y_nu not exact");
    sigma
}

fn arr(xs: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, x) in xs.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "{x:?}");
    }
    s.push(']');
    s
}

pub fn g_bytes(s: &Synth) -> Vec<u8> {
    let mut b = Vec::with_capacity(8 * s.g.len());
    for x in &s.g {
        b.extend_from_slice(&x.to_le_bytes());
    }
    b
}

/// The dense-ldos-v1 spec. `w` overrides (w_re, w_im) for refusal tests.
pub fn spec_json(s: &Synth, g_sha: &str, w: Option<(f64, f64)>) -> String {
    let (wr, wi) = w.unwrap_or((-1.0, 1.0));
    format!(
        "{{\"format\": \"dense-ldos-v1\", \"n_px\": {}, \"g_sha256\": \"{g_sha}\",\n\
         \"chi\": {{\"re\": 0.5, \"im\": 0.5}},\n\
         \"incident_field\": {{\"re\": {}, \"im\": {}}},\n\
         \"source_coupling\": {{\"re\": {}, \"im\": {}}},\n\
         \"rho_vac\": 0.25,\n\
         \"normalization\": {{\"w_re\": {wr:?}, \"w_im\": {wi:?}, \"kappa\": {:?}}},\n\
         \"sense\": {{\"scale\": 1, \"offset\": 0}}}}\n",
        s.n_px,
        arr(&s.e_re),
        arr(&s.e_im),
        arr(&s.s_re),
        arr(&s.s_im),
        s.kappa
    )
}
