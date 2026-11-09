//! Assembly of the complex Hermitian matrix sum_i coef_i F_i for the dense
//! LDOS family, entry by entry from G, with a rigorous bound on each entry's
//! rounding error.
//!
//! Notation (README.md, "dense-ldos"): N pixels, complex dimension n = N + 1,
//! the last index s = N is the normalization coordinate. K = [[chi^-1 I - G,
//! -E], [0, 0]]. For a coefficient vector coef (coef[0] multiplies F_0,
//! coef[1..=m] are the multipliers y in SDPA order) put, for pixel r,
//!
//!   a_r = coef[2r+1] - coef[m] w_re,   b_r = coef[2r+2] - coef[m] w_im,
//!   gamma_r = a_r - i b_r,             phi = coef[0] / (4 rho_vac),
//!
//! with (w_re, w_im) the weights of pixel r (`DenseSpec::w`).
//!
//! Then sum_i coef_i F_i = Herm(diag(gamma) K) + coef[m] kappa e_s e_s^T
//! - phi (e_s g^T + conj(g) e_s^T), whose lower-triangle entries are
//!
//!   (r, r), r < N:   a_r Re(chi^-1 - G_rr) + b_r Im(chi^-1 - G_rr)
//!   (r, c), r > c:   -(gamma_r G_rc + conj(gamma_c G_cr)) / 2
//!   (s, c), c < N:   -conj(gamma_c E_c) / 2 - phi g_c
//!   (s, s):          coef[m] kappa
//!
//! Error model: every input is a binary64 number; a computed quantity x~
//! carries a bound e with |x~ - x| <= e. A sum of k products fl(x~_i z~_i)
//! added left to right has error at most
//!   gamma_k sum |x~_i z~_i| + sum (|x~_i| ez_i + |z~_i| ex_i + ex_i ez_i) + k 2^-1074,
//! and `gamma_bound(k)` = 2 k u covers gamma_k with a factor of 2 to spare
//! for the rounding of the bound itself. Scaling by 1/2 is exact except on
//! underflow, charged as one more 2^-1074.

use faer::c64;

use crate::dense_input::{DenseSpec, Green};
use crate::error::CertError;
use crate::exact::{MIN_NORMAL, TINY, U, gamma_bound};
use crate::par::par_map;

/// Per-assembly coefficients derived from coef, each with its error bound.
pub struct Coefs {
    pub(crate) a: Vec<f64>,
    pub(crate) b: Vec<f64>,
    pub(crate) ea: Vec<f64>,
    pub(crate) eb: Vec<f64>,
    pub(crate) phi: f64,
    pub(crate) ephi: f64,
    pub(crate) ss: f64,
    pub(crate) ess: f64,
    pub(crate) ci_re: f64,
    pub(crate) ci_im: f64,
    pub(crate) eci_re: f64,
    pub(crate) eci_im: f64,
    g1: f64,
    pub(crate) g2: f64,
    g3: f64,
    g4: f64,
}

/// One computed lower-triangle entry and its error bound on the complex
/// modulus |computed - exact|.
#[derive(Clone, Copy, Debug)]
pub struct Entry {
    pub re: f64,
    pub im: f64,
    pub err: f64,
}

impl Coefs {
    /// `coef` has length m + 1 = 2 n_px + 2.
    pub fn new(spec: &DenseSpec, coef: &[f64]) -> Result<Self, CertError> {
        let n = spec.n_px;
        let m = spec.m();
        if coef.len() != m + 1 {
            return Err(CertError::Numerical("coefficient vector length".into()));
        }
        let g1 = gamma_bound(1)?;
        let g2 = gamma_bound(2)?;
        let g3 = gamma_bound(3)?;
        let g4 = gamma_bound(4)?;
        let cnu = coef[m];
        let mut a = Vec::with_capacity(n);
        let mut b = Vec::with_capacity(n);
        let mut ea = Vec::with_capacity(n);
        let mut eb = Vec::with_capacity(n);
        for r in 0..n {
            let (yr, yi) = (coef[2 * r + 1], coef[2 * r + 2]);
            let (wr, wi) = spec.w(r);
            let tr = cnu * wr;
            let ti = cnu * wi;
            let ar = yr - tr;
            let bi = yi - ti;
            // fl(y - fl(cnu w)): one rounding in the product, one in the
            // difference, plus product underflow.
            a.push(ar);
            b.push(bi);
            ea.push(g2 * (yr.abs() + tr.abs()) + TINY);
            eb.push(g2 * (yi.abs() + ti.abs()) + TINY);
        }
        // chi^-1 = (chi_re - i chi_im) / |chi|^2: the norm carries two
        // roundings, each quotient one more, plus underflow.
        // |chi|^2 is kept in [2^-500, 2^500], so the squares' underflow costs
        // at most 2^-1074 / |chi|^2 relative.
        let nrm = spec.chi_re * spec.chi_re + spec.chi_im * spec.chi_im;
        if !(nrm >= (2.0f64).powi(-500) && nrm <= (2.0f64).powi(500)) {
            return Err(CertError::Meta("|chi|^2 outside [2^-500, 2^500]".into()));
        }
        let ci_re = spec.chi_re / nrm;
        let ci_im = -spec.chi_im / nrm;
        let rel = g4 + 4.0 * TINY / nrm;
        let eci_re = rel * ci_re.abs() + TINY;
        let eci_im = rel * ci_im.abs() + TINY;
        // phi = coef[0] / (4 rho): 4 rho is exact, the quotient one rounding.
        let phi = coef[0] / (4.0 * spec.rho_vac);
        let ephi = g1 * phi.abs() + TINY;
        let ss = cnu * spec.kappa;
        let ess = g1 * ss.abs() + TINY;
        let all = [phi, ephi, ss, ess, ci_re, ci_im, eci_re, eci_im];
        if !all.iter().all(|x| x.is_finite())
            || !a
                .iter()
                .chain(&b)
                .chain(&ea)
                .chain(&eb)
                .all(|x| x.is_finite())
        {
            return Err(CertError::Numerical(
                "overflow while assembling F(y); the dual vector is out of range".into(),
            ));
        }
        Ok(Self {
            a,
            b,
            ea,
            eb,
            phi,
            ephi,
            ss,
            ess,
            ci_re,
            ci_im,
            eci_re,
            eci_im,
            g1,
            g2,
            g3,
            g4,
        })
    }

    /// Lower-triangle entry (r, c), r >= c, of the unshifted matrix.
    #[inline]
    pub fn entry(&self, spec: &DenseSpec, g: &Green, r: usize, c: usize) -> Entry {
        let n = spec.n_px;
        if r < n {
            if r == c {
                let (gr, gi) = g.at(r, r);
                let kr = self.ci_re - gr;
                let ki = self.ci_im - gi;
                let ekr = self.g1 * kr.abs() + self.eci_re;
                let eki = self.g1 * ki.abs() + self.eci_im;
                let (a, b, ea, eb) = (self.a[r], self.b[r], self.ea[r], self.eb[r]);
                let p1 = a * kr;
                let p2 = b * ki;
                let v = p1 + p2;
                let err = self.g2 * (p1.abs() + p2.abs())
                    + a.abs() * ekr
                    + kr.abs() * ea
                    + ea * ekr
                    + b.abs() * eki
                    + ki.abs() * eb
                    + eb * eki
                    + 2.0 * TINY;
                return Entry {
                    re: v,
                    im: 0.0,
                    err,
                };
            }
            let (grc, irc) = g.at(r, c);
            let (gcr, icr) = g.at(c, r);
            let (ar, br, ear, ebr) = (self.a[r], self.b[r], self.ea[r], self.eb[r]);
            let (ac, bc, eac, ebc) = (self.a[c], self.b[c], self.ea[c], self.eb[c]);
            // Re: -(a_r Gr_rc + b_r Gi_rc + a_c Gr_cr + b_c Gi_cr) / 2
            let p1 = ar * grc;
            let p2 = br * irc;
            let p3 = ac * gcr;
            let p4 = bc * icr;
            let sre = ((p1 + p2) + p3) + p4;
            // Im: -(a_r Gi_rc - b_r Gr_rc - a_c Gi_cr + b_c Gr_cr) / 2
            let q1 = ar * irc;
            let q2 = br * grc;
            let q3 = ac * icr;
            let q4 = bc * gcr;
            let sim = ((q1 - q2) - q3) + q4;
            let input = ear * (grc.abs() + irc.abs())
                + ebr * (grc.abs() + irc.abs())
                + eac * (gcr.abs() + icr.abs())
                + ebc * (gcr.abs() + icr.abs());
            let e_re = self.g4 * (p1.abs() + p2.abs() + p3.abs() + p4.abs());
            let e_im = self.g4 * (q1.abs() + q2.abs() + q3.abs() + q4.abs());
            let err = 0.5 * (e_re + e_im + input + 8.0 * TINY) + 2.0 * TINY;
            return Entry {
                re: -0.5 * sre,
                im: -0.5 * sim,
                err,
            };
        }
        if c < n {
            let (er, ei) = (spec.incident.re[c], spec.incident.im[c]);
            let (gr, gi) = (spec.source.re[c], spec.source.im[c]);
            let (a, b, ea, eb) = (self.a[c], self.b[c], self.ea[c], self.eb[c]);
            let ha = 0.5 * a;
            let hb = 0.5 * b;
            let eha = 0.5 * ea + TINY;
            let ehb = 0.5 * eb + TINY;
            // Re: -(a Er)/2 - (b Ei)/2 - phi gr
            let p1 = -ha * er;
            let p2 = -hb * ei;
            let p3 = self.phi * gr;
            let vre = (p1 + p2) - p3;
            // Im: (a Ei)/2 - (b Er)/2 - phi gi
            let q1 = ha * ei;
            let q2 = hb * er;
            let q3 = self.phi * gi;
            let vim = (q1 - q2) - q3;
            let e_re = self.g3 * (p1.abs() + p2.abs() + p3.abs())
                + eha * er.abs()
                + ehb * ei.abs()
                + self.ephi * gr.abs();
            let e_im = self.g3 * (q1.abs() + q2.abs() + q3.abs())
                + eha * ei.abs()
                + ehb * er.abs()
                + self.ephi * gi.abs();
            return Entry {
                re: vre,
                im: vim,
                err: e_re + e_im + 6.0 * TINY,
            };
        }
        Entry {
            re: self.ss,
            im: 0.0,
            err: self.ess,
        }
    }
}

/// Facts about one assembled (and shifted) matrix.
#[derive(Clone, Copy, Debug)]
pub struct AsmInfo {
    /// Rigorous bound on ||A~ - A||_2, A~ the computed unshifted matrix.
    pub err_norm: f64,
    /// max over entries of max(|Re a~|, |Im a~|): the largest absolute entry
    /// of the real embedding, as in the file mode.
    pub scale: f64,
}

/// Columns per assembly task.
const PANEL: usize = 64;

/// Upper bound on sqrt(sum of squares) from a computed sum of squares of
/// `terms` values: each square is padded by 2^-1022 against underflow and the
/// result doubled for rounding in the sums, as `SymNormAcc` does.
pub fn frob_bound(sumsq: f64, terms: f64) -> Result<f64, CertError> {
    let b = 2.0 * (sumsq + terms * MIN_NORMAL).sqrt();
    if b.is_finite() {
        Ok(b)
    } else {
        Err(CertError::Numerical("non-finite norm bound".into()))
    }
}

/// Writes the lower triangle of fl(A~ - shift I) into `buf` (column-major,
/// leading dimension n = n_px + 1) and returns the assembly error bound and
/// scale of the unshifted A~. Entries above the diagonal are not touched.
#[allow(clippy::needless_range_loop)]
pub fn fill(
    spec: &DenseSpec,
    g: &Green,
    co: &Coefs,
    shift: f64,
    buf: &mut [c64],
    threads: usize,
) -> Result<AsmInfo, CertError> {
    let n = spec.n_px + 1;
    if buf.len() != n * n {
        return Err(CertError::Numerical("assembly buffer size".into()));
    }
    let panels: Vec<std::sync::Mutex<&mut [c64]>> = buf
        .chunks_mut(n * PANEL)
        .map(std::sync::Mutex::new)
        .collect();
    let parts = par_map(panels.len(), threads, |p| {
        let mut guard = panels[p]
            .lock()
            .map_err(|_| CertError::Numerical("lock".into()))?;
        let cols: &mut [c64] = &mut guard;
        let c0 = p * PANEL;
        let mut sumsq = 0.0f64;
        let mut terms = 0.0f64;
        let mut scale = 0.0f64;
        for (jj, col) in cols.chunks_mut(n).enumerate() {
            let c = c0 + jj;
            for r in c..n {
                let e = co.entry(spec, g, r, c);
                if !(e.re.is_finite() && e.im.is_finite() && e.err.is_finite()) {
                    return Err(CertError::Numerical(
                        "overflow while assembling F(y); the dual vector is out of range".into(),
                    ));
                }
                scale = scale.max(e.re.abs()).max(e.im.abs());
                let w = if r == c { 1.0 } else { 2.0 };
                sumsq += w * e.err * e.err;
                terms += w;
                let re = if r == c { e.re - shift } else { e.re };
                if !re.is_finite() {
                    return Err(CertError::Numerical("overflow in diagonal shift".into()));
                }
                col[r] = c64::new(re, e.im);
            }
        }
        Ok((sumsq, terms, scale))
    });
    let mut sumsq = 0.0f64;
    let mut terms = 0.0f64;
    let mut scale = 0.0f64;
    for part in parts {
        let (s, t, sc) = part?;
        sumsq += s;
        terms += t;
        scale = scale.max(sc);
    }
    Ok(AsmInfo {
        err_norm: frob_bound(sumsq, terms)?,
        scale,
    })
}

/// Shift-rounding bound for a diagonal entry h~ = fl(a~ - s):
/// |h~ - (a~ - s)| <= u |a~ - s| <= 2 u |h~|, plus nothing for underflow.
pub fn shift_err(max_abs_shifted_diag: f64) -> f64 {
    2.0 * U * max_abs_shifted_diag + TINY
}

#[cfg(test)]
mod tests {
    use num_rational::BigRational;
    use num_traits::{Signed, Zero};

    use super::Coefs;
    use crate::dense_input::{CVec, DenseSpec};
    use crate::exact::rat;

    fn spec(n: usize, chi: (f64, f64), w: (f64, f64), kappa: f64, rho: f64) -> DenseSpec {
        DenseSpec {
            n_px: n,
            g_sha256: String::new(),
            chi_re: chi.0,
            chi_im: chi.1,
            incident: CVec { re: vec![0.0; n], im: vec![0.0; n] },
            source: CVec { re: vec![0.0; n], im: vec![0.0; n] },
            rho_vac: rho,
            w_re: w.0,
            w_im: w.1,
            w_rows: None,
            kappa,
            scale: BigRational::zero(),
            offset: BigRational::zero(),
            scale_text: String::new(),
            offset_text: String::new(),
        }
    }

    #[test]
    fn per_row_weights() {
        let coef = [0.5, 1.25, -0.75, 2.5, 0.125, -3.0, 4.0, 0.375];
        let mut s = spec(3, (9.0, 0.0), (0.3, 0.9), 2.0, 1.0);
        let uniform = Coefs::new(&s, &coef).unwrap();
        s.w_rows = Some(CVec { re: vec![0.3; 3], im: vec![0.9; 3] });
        let same = Coefs::new(&s, &coef).unwrap();
        assert_eq!((&uniform.a, &uniform.b, &uniform.ea, &uniform.eb), (&same.a, &same.b, &same.ea, &same.eb));
        s.w_rows = Some(CVec { re: vec![0.3, 0.0, 1.0], im: vec![0.9, 0.0, -2.0] });
        let rows = Coefs::new(&s, &coef).unwrap();
        assert_eq!((rows.a[1], rows.b[1]), (coef[3], coef[4]));
        assert_eq!((rows.a[2], rows.b[2]), (coef[5] - coef[7], coef[6] + 2.0 * coef[7]));
    }

    fn within(computed: f64, exact: &BigRational, err: f64) -> bool {
        (rat(computed).unwrap() - exact).abs() <= rat(err).unwrap()
    }

    /// Every coefficient against its exact rational value, on binary64 data that
    /// are not short dyadic fractions and multipliers from subnormal to 1e250.
    #[test]
    fn coefficients_are_within_their_bounds_in_exact_arithmetic() {
        let mut s = 0x9e3779b97f4a7c15u64;
        let mut next = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let chis = [(5.0, 0.01), (5.0, 1e-4), (0.1, 0.3), (3.7e40, 1.1e-30)];
        let scales = [1e-310, 3e-300, 0.1, 7.3, 1e100, 1e250];
        let mut checked = 0;
        for &chi in &chis {
            for &(w, kappa, rho) in &[((0.0, 1.0), 1100.3, 0.6602482898024359), ((0.3, 0.7), 16964.00804358206, 0.1)] {
                let n = 6;
                let sp = spec(n, chi, w, kappa, rho);
                for &sy in &scales {
                    for &sn in &scales {
                        let mut coef = vec![-sy * (0.9 + 0.1 * next())];
                        for _ in 0..2 * n {
                            coef.push(sy * (next() - 0.5) * 3.0);
                        }
                        coef.push(sn * (0.1 + next()));
                        let Ok(co) = Coefs::new(&sp, &coef) else { continue };
                        let cnu = rat(coef[2 * n + 1]).unwrap();
                        for r in 0..n {
                            let a = rat(coef[2 * r + 1]).unwrap() - &cnu * rat(w.0).unwrap();
                            let b = rat(coef[2 * r + 2]).unwrap() - &cnu * rat(w.1).unwrap();
                            assert!(within(co.a[r], &a, co.ea[r]), "a[{r}] chi {chi:?} sy {sy:e} sn {sn:e}");
                            assert!(within(co.b[r], &b, co.eb[r]), "b[{r}] chi {chi:?} sy {sy:e} sn {sn:e}");
                        }
                        let (cr, ci) = (rat(chi.0).unwrap(), rat(chi.1).unwrap());
                        let nrm = &cr * &cr + &ci * &ci;
                        assert!(within(co.ci_re, &(&cr / &nrm), co.eci_re), "Re chi^-1 {chi:?}");
                        assert!(within(co.ci_im, &(-&ci / &nrm), co.eci_im), "Im chi^-1 {chi:?}");
                        let phi = rat(coef[0]).unwrap() / (rat(4.0).unwrap() * rat(rho).unwrap());
                        assert!(within(co.phi, &phi, co.ephi), "phi");
                        assert!(within(co.ss, &(cnu * rat(kappa).unwrap()), co.ess), "y_nu kappa");
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked >= 200, "only {checked} cases assembled");
    }
}
