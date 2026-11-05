//! Equilibration factors of the sparse-ldos saddle matrix, by row kind, and the largest shift
//! sigma* with the right inertia. A margin eps I in F(y) appears in the equilibrated matrix as
//! roughly eps s_i^2 on row i, so min s_i^2 over the F rows bounds how much of eps the proof
//! can see. Not part of the certificate.
//!
//! cargo run --release --example eq_probe -- SPEC.json Y threads [beta]

use certify::dense_assemble::Coefs;
use certify::inputs::parse_dual;
use certify::sparse_bound::{Factorizer, Layout, assemble, attempt, equilibrate};
use certify::sparse_input::{helmholtz, parse_sparse_spec};

fn stats(name: &str, v: &mut [f64]) {
    if v.is_empty() {
        return;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let q = |f: f64| v[((v.len() - 1) as f64 * f) as usize];
    println!(
        "{{\"rows\": \"{name}\", \"n\": {}, \"s2_min\": {:e}, \"s2_p01\": {:e}, \"s2_med\": {:e}, \"s2_max\": {:e}}}",
        v.len(),
        q(0.0),
        q(0.01),
        q(0.5),
        q(1.0)
    );
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = a[2].parse().unwrap();
    let beta: f64 = a.get(3).map(|s| s.parse().unwrap()).unwrap_or(0.0625);
    let spec = parse_sparse_spec(&std::fs::read(&a[0]).unwrap()).unwrap();
    let y = parse_dual(std::path::Path::new(&a[1]), &std::fs::read(&a[1]).unwrap()).unwrap();
    let m = helmholtz(&spec).unwrap();
    let mut coef = vec![-1.0];
    coef.extend_from_slice(&y);
    let co = Coefs::new(&spec.dense, &coef).unwrap();
    let mut sad = assemble(&spec, &m, &co, beta).unwrap();
    let n = sad.k.n;
    let mut mx = vec![0.0f64; n];
    for c in 0..n {
        for q in sad.k.col_ptr[c]..sad.k.col_ptr[c + 1] {
            let r = sad.k.row[q];
            let v = sad.k.val[q].re.abs() + sad.k.val[q].im.abs();
            mx[r] = mx[r].max(v);
            mx[c] = mx[c].max(v);
        }
    }
    let s2 = |i: usize| {
        let m = mx[i];
        if m > 0.0 {
            let e = (0.5 * m.log2()).round();
            (2.0f64).powf(-2.0 * e)
        } else {
            1.0
        }
    };
    let lay = Layout {
        ng: sad.ng,
        nd: sad.nd,
    };
    let mut u: Vec<f64> = (0..sad.ng).map(|k| s2(lay.u(k))).collect();
    let mut p: Vec<f64> = (0..sad.nd).map(|j| s2(lay.p(j))).collect();
    let mut l: Vec<f64> = (0..sad.m_c).map(|k| s2(lay.lam(k))).collect();
    stats("u", &mut u);
    stats("P", &mut p);
    stats("lambda", &mut l);
    println!(
        "{{\"rows\": \"s\", \"s2\": {:e}, \"max_entry\": {:e}}}",
        s2(lay.s()),
        mx[lay.s()]
    );
    let pre = sad.err_norm;
    equilibrate(&mut sad).unwrap();
    let fz = Factorizer::new(&sad.k, &lay, &sad.pix_of, threads).unwrap();
    let ok = |s: f64| {
        attempt(&sad, &fz, s, false)
            .ok()
            .flatten()
            .is_some_and(|a| a.negatives <= sad.m_c)
    };
    let (mut lo, mut hi) = (0.0f64, sad.scale);
    if !ok(lo.max(f64::MIN_POSITIVE)) {
        println!("{{\"sigma_star\": null}}");
        return;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if ok(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-3 * hi {
            break;
        }
    }
    println!(
        "{{\"sigma_star\": {lo:e}, \"assembly_pre_eq\": {pre:e}, \"assembly_eq\": {:e}, \"scale_eq\": {:e}}}",
        sad.err_norm, sad.scale
    );
}
