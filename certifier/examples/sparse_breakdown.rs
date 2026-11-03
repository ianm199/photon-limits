//! Breaks one binary64 sparse-ldos proof attempt into its error terms:
//! assembly, shift rounding, the computed residual R~ = X D X^H - P H P^T of
//! faer's binary64 LDL^H and the rounding bound of its computation. Also estimates (not rigorously) the
//! extreme eigenvalues of R~ by Lanczos, which is what a sign-aware residual
//! bound could reach. Not part of the certificate.
//!
//! cargo run --release --example sparse_breakdown -- SPEC.json Y threads beta [sigma_mult ...]
//! PIVOTS=1 prints the rows of largest growth and smallest pivots;
//! LANCZOS=1 adds Lanczos estimates of the extreme eigenvalues of R~.

#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

use std::time::Instant;

use certify::dense_assemble::Coefs;
use certify::dense_bound::peak_rss_gb;
use certify::inputs::parse_dual;
use certify::sparse_bound::{
    Factorizer, HermCsc, Layout, ResEntry, Saddle, WitnessDd, assemble, attempt, equilibrate,
    residual_entries_dd, shifted, spectral_bound,
};
use certify::sparse_input::{helmholtz, parse_sparse_spec};
use faer::c64;

fn find_sigma(sad: &Saddle, fz: &Factorizer) -> f64 {
    let ok = |s: f64| {
        attempt(sad, fz, s, false)
            .ok()
            .flatten()
            .is_some_and(|a| a.negatives <= sad.m_c)
    };
    let mut fail = None;
    let mut pass = None;
    for j in 0..17 {
        let s = sad.scale * (2.0f64).powi(-20 - 2 * j);
        if ok(s) {
            pass = Some(s);
            break;
        }
        fail = Some(s);
    }
    let mut lo = pass.expect("no shift passed");
    if let Some(mut hi) = fail {
        for _ in 0..5 {
            let mid: f64 = (lo * hi).sqrt();
            if ok(mid) { lo = mid } else { hi = mid }
        }
    }
    lo
}

/// Hermitian matvec from lower triplets.
fn matvec(n: usize, e: &[ResEntry], x: &[c64]) -> Vec<c64> {
    let mut y = vec![c64::new(0.0, 0.0); n];
    for t in e {
        let a = c64::new(t.re, t.im);
        if t.i == t.j {
            y[t.i] += c64::new(t.re, 0.0) * x[t.i];
        } else {
            y[t.i] += a * x[t.j];
            y[t.j] += a.conj() * x[t.i];
        }
    }
    y
}

fn dot(a: &[c64], b: &[c64]) -> c64 {
    a.iter().zip(b).map(|(x, y)| x.conj() * y).sum()
}

/// Lanczos with full reorthogonalization; returns (min, max) Ritz values.
fn lanczos(n: usize, e: &[ResEntry], steps: usize) -> (f64, f64) {
    let mut v: Vec<Vec<c64>> = Vec::new();
    let mut x: Vec<c64> = (0..n)
        .map(|i| {
            let s = ((i as f64) * 0.618_033_988_7).fract() - 0.5;
            let t = ((i as f64) * 0.414_213_562_3).fract() - 0.5;
            c64::new(s, t)
        })
        .collect();
    let nrm = dot(&x, &x).re.sqrt();
    x.iter_mut().for_each(|z| *z /= nrm);
    let mut alpha = Vec::new();
    let mut beta: Vec<f64> = Vec::new();
    v.push(x);
    for k in 0..steps {
        let mut w = matvec(n, e, &v[k]);
        let a = dot(&v[k], &w).re;
        alpha.push(a);
        for _ in 0..2 {
            for q in &v {
                let c = dot(q, &w);
                w.iter_mut().zip(q).for_each(|(wi, qi)| *wi -= c * qi);
            }
        }
        let b = dot(&w, &w).re.sqrt();
        if b < 1e-300 || k + 1 == steps {
            break;
        }
        beta.push(b);
        w.iter_mut().for_each(|z| *z /= b);
        v.push(w);
    }
    // Eigenvalues of the tridiagonal (alpha, beta) by bisection.
    let m = alpha.len();
    let count_below = |x: f64| -> usize {
        let mut c = 0;
        let mut d = 1.0f64;
        for i in 0..m {
            let b2 = if i == 0 {
                0.0
            } else {
                beta[i - 1] * beta[i - 1]
            };
            d = alpha[i] - x - if i == 0 { 0.0 } else { b2 / d };
            if d == 0.0 {
                d = 1e-300;
            }
            if d < 0.0 {
                c += 1;
            }
        }
        c
    };
    let r: f64 = alpha.iter().map(|a| a.abs()).fold(0.0, f64::max)
        + 2.0 * beta.iter().fold(0.0f64, |m, &b| m.max(b));
    let kth = |k: usize| -> f64 {
        let (mut lo, mut hi) = (-r - 1.0, r + 1.0);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if count_below(mid) > k {
                hi = mid
            } else {
                lo = mid
            }
        }
        0.5 * (lo + hi)
    };
    (kth(0), kth(m - 1))
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = a[2].parse().unwrap();
    let beta: f64 = a[3].parse().unwrap();
    let mults: Vec<f64> = if a.len() > 4 {
        a[4..].iter().map(|s| s.parse().unwrap()).collect()
    } else {
        vec![1.0]
    };
    let t0 = Instant::now();
    let spec = parse_sparse_spec(&std::fs::read(&a[0]).unwrap()).unwrap();
    let yb = std::fs::read(&a[1]).unwrap();
    let y = parse_dual(std::path::Path::new(&a[1]), &yb).unwrap();
    let m = helmholtz(&spec).unwrap();
    let mut coef = vec![-1.0];
    coef.extend_from_slice(&y);
    let co = Coefs::new(&spec.dense, &coef).unwrap();
    let mut sad = assemble(&spec, &m, &co, beta).unwrap();
    let pre_eq = sad.err_norm;
    equilibrate(&mut sad).unwrap();
    let fz = Factorizer::new(
        &sad.k,
        &Layout {
            ng: sad.ng,
            nd: sad.nd,
        },
        &sad.pix_of,
        threads,
    )
    .unwrap();
    {
        let sstar = find_sigma(&sad, &fz);
        eprintln!(
            "[{:.1} s] sigma* {sstar:.4e} assembly {:.3e} (pre-eq {pre_eq:.3e})",
            t0.elapsed().as_secs_f64(),
            sad.err_norm
        );
        let n = sad.k.n;
        let (ng, nd) = (sad.ng, sad.nd);
        for &mu in &mults {
            let sigma = sstar * mu;
            let (val, e_shift) = shifted(&sad.k, sigma).unwrap();
            let Some(lv) = fz.factor(&val) else {
                println!("{{\"sigma\": {sigma:e}, \"factor\": \"failed\"}}");
                continue;
            };
            let w = fz.extract(&lv).unwrap();
            let neg = w.d.iter().filter(|&&d| !(d >= 0.0)).count();
            let h = HermCsc {
                n,
                col_ptr: sad.k.col_ptr.clone(),
                row: sad.k.row.clone(),
                val,
            };
            // The binary64 witness as a double-double one with zero low parts.
            let wz = WitnessDd {
                x: w.x.clone(),
                x_lo: vec![c64::new(0.0, 0.0); w.x.val.len()],
                d: w.d.clone(),
                d_lo: vec![0.0; n],
                inv_perm: w.inv_perm.clone(),
            };
            let ent = residual_entries_dd(&h, &wz, threads).unwrap();
            let abs_r: Vec<(usize, usize, f64)> = ent
                .iter()
                .map(|e| (e.i, e.j, e.re.abs() + e.im.abs()))
                .collect();
            let errs: Vec<(usize, usize, f64)> = ent.iter().map(|e| (e.i, e.j, e.err)).collect();
            let both: Vec<(usize, usize, f64)> = ent
                .iter()
                .map(|e| (e.i, e.j, e.re.abs() + e.im.abs() + e.err))
                .collect();
            let rho_r = spectral_bound(n, &abs_r).unwrap();
            let rho_e = spectral_bound(n, &errs).unwrap();
            let rho_b = spectral_bound(n, &both).unwrap();
            // Row sums of |R~| by variable type (original ordering).
            let mut fwd = vec![0usize; n];
            for (old, &new) in w.inv_perm.iter().enumerate() {
                fwd[new] = old;
            }
            let kind = |p: usize| -> usize {
                let o = fwd[p];
                if o < ng {
                    0
                } else if o < ng + nd {
                    1
                } else if o == ng + nd {
                    2
                } else {
                    3
                }
            };
            let mut rs = vec![0.0f64; n];
            for &(i, j, r) in &abs_r {
                rs[i] += r;
                if i != j {
                    rs[j] += r;
                }
            }
            let mut by = [0.0f64; 4];
            let mut by_cnt = [0usize; 4];
            for (p, &v) in rs.iter().enumerate() {
                let k = kind(p);
                by[k] = by[k].max(v);
                if v > 0.25 * rho_r {
                    by_cnt[k] += 1;
                }
            }
            // Growth: diag of |X||D||X^H| against max |H_ii|.
            let mut gdiag = w.d.iter().map(|d| d.abs()).collect::<Vec<_>>();
            for c in 0..n {
                for q in w.x.col_ptr[c]..w.x.col_ptr[c + 1] {
                    let r = w.x.row[q];
                    let z = w.x.val[q];
                    gdiag[r] += (z.re * z.re + z.im * z.im) * w.d[c].abs();
                }
            }
            let gmax = gdiag.iter().fold(0.0f64, |m, &v| m.max(v));
            let dmin = w.d.iter().map(|d| d.abs()).fold(f64::INFINITY, f64::min);
            if std::env::var("PIVOTS").is_ok() {
                let names = ["u", "P", "s", "lam"];
                let mut idx: Vec<usize> = (0..n).collect();
                idx.sort_by(|&a, &b| gdiag[b].partial_cmp(&gdiag[a]).unwrap());
                let geo = |p: usize| -> String {
                    let o = fwd[p];
                    let g = if o < ng {
                        o
                    } else if o > ng + nd {
                        o - ng - nd - 1
                    } else {
                        return "-".into();
                    };
                    let (ix, iy) = (g / spec.ny, g % spec.ny);
                    let inside = ix >= spec.x0
                        && ix < spec.x0 + spec.lx
                        && iy >= spec.y0
                        && iy < spec.y0 + spec.ly;
                    format!("({ix},{iy}){}", if inside { " design" } else { "" })
                };
                let mut big = [0usize; 3];
                for p in 0..n {
                    if gdiag[p] > 1e5 {
                        let gs = geo(p);
                        if gs.ends_with("design") {
                            big[0] += 1
                        } else if gs == "-" {
                            big[2] += 1
                        } else {
                            big[1] += 1
                        }
                    }
                }
                eprintln!(
                    "rows with gdiag > 1e5: design {} outside {} other {}",
                    big[0], big[1], big[2]
                );
                for &p in idx.iter().take(12) {
                    eprintln!("  at {}", geo(p));
                    eprintln!(
                        "growth p {p} ({:.4} of n) {} d {:.3e} gdiag {:.3e} rowsum|R| {:.3e} H_pp {:.3e}",
                        p as f64 / n as f64,
                        names[kind(p)],
                        w.d[p],
                        gdiag[p],
                        rs[p],
                        h.val[h.col_ptr[fwd[p]]].re
                    );
                }
                idx.sort_by(|&a, &b| w.d[a].abs().partial_cmp(&w.d[b].abs()).unwrap());
                for &p in idx.iter().take(12) {
                    eprintln!(
                        "small p {p} ({:.4} of n) {} d {:.3e} gdiag {:.3e} rowsum|R| {:.3e} H_pp {:.3e}",
                        p as f64 / n as f64,
                        names[kind(p)],
                        w.d[p],
                        gdiag[p],
                        rs[p],
                        h.val[h.col_ptr[fwd[p]]].re
                    );
                }
                let mut hist = [[0usize; 4]; 24];
                for p in 0..n {
                    let b = ((gdiag[p].max(1e-16).log10() + 8.0).floor().clamp(0.0, 23.0)) as usize;
                    hist[b][kind(p)] += 1;
                }
                for (b, hrow) in hist.iter().enumerate() {
                    if hrow.iter().any(|&c| c > 0) {
                        eprintln!("gdiag 1e{} [u P s lam] {:?}", b as i32 - 8, hrow);
                    }
                }
            }
            let t_l = Instant::now();
            let (lmin, lmax) = if std::env::var("LANCZOS").is_ok() {
                lanczos(n, &ent, 80)
            } else {
                (f64::NAN, f64::NAN)
            };
            println!(
                "{{\"beta\": {beta}, \"sigma\": {sigma:e}, \"sigma_mult\": {mu}, \"negatives\": {neg}, \"m_c\": {}, \
             \"assembly\": {:e}, \"e_shift\": {e_shift:e}, \"rho_absR\": {rho_r:e}, \"rho_E\": {rho_e:e}, \
             \"rho_absR_plus_E\": {rho_b:e}, \"lanczos_lmin_R\": {lmin:e}, \"lanczos_lmax_R\": {lmax:e}, \
             \"rowsum_max_u_P_s_lam\": [{:e}, {:e}, {:e}, {:e}], \"rows_above_quarter\": {:?}, \
             \"growth_diag_max\": {gmax:e}, \"min_abs_pivot\": {dmin:e}, \"nnz_R\": {}, \"lanczos_s\": {:.1}, \"wall_s\": {:.1}, \"rss_gb\": {:.2}}}",
                sad.m_c,
                sad.err_norm,
                by[0],
                by[1],
                by[2],
                by[3],
                by_cnt,
                ent.len(),
                t_l.elapsed().as_secs_f64(),
                t0.elapsed().as_secs_f64(),
                peak_rss_gb()
            );
        }
    }
}
