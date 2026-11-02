//! Times the parts of one sparse-ldos proof attempt: operator, assembly,
//! symbolic analysis, one numeric LDL^H, and the verified residual.
//! Not part of the certificate.
//!
//! cargo run --release --example sparse_timing -- SPEC.json Y [threads] [beta]

use std::time::Instant;

use certify::dense_assemble::Coefs;
use certify::dense_bound::peak_rss_gb;
use certify::inputs::parse_dual;
use certify::sparse_bound::{
    Factorizer, HermCsc, Layout, assemble, attempt, equilibrate, residual_bound, shifted,
};
use certify::sparse_input::{helmholtz, parse_sparse_spec};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(1);
    let beta: f64 = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(0.0625);
    let t = Instant::now();
    let lap = |what: &str, t0: &mut Instant| {
        println!(
            "{what:>10}: {:8.3} s  (rss {:.2} GB)",
            t0.elapsed().as_secs_f64(),
            peak_rss_gb()
        );
        *t0 = Instant::now();
    };
    let mut t0 = Instant::now();
    let spec = parse_sparse_spec(&std::fs::read(&a[0]).expect("spec")).expect("parse");
    let ybytes = std::fs::read(&a[1]).expect("y");
    let y = parse_dual(std::path::Path::new(&a[1]), &ybytes).expect("y parse");
    lap("parse", &mut t0);
    let m = helmholtz(&spec).expect("op");
    let mut coef = vec![-1.0];
    coef.extend_from_slice(&y);
    let co = Coefs::new(&spec.dense, &coef).expect("coefs");
    let mut sad = assemble(&spec, &m, &co, beta).expect("assemble");
    equilibrate(&mut sad).expect("eq");
    lap("assemble", &mut t0);
    let fz = Factorizer::new(
        &sad.k,
        &Layout {
            ng: sad.ng,
            nd: sad.nd,
        },
        &sad.pix_of,
        threads,
    )
    .expect("symbolic");
    lap("symbolic", &mut t0);
    let sigma = sad.scale * (2.0f64).powi(-30);
    let r = attempt(&sad, &fz, sigma, false).expect("attempt");
    lap("factor", &mut t0);
    let (val, _) = shifted(&sad.k, sigma).expect("shift");
    let lv = fz.factor(&val).expect("factor");
    let w = fz.extract(&lv).expect("extract");
    lap("factor2", &mut t0);
    let h = HermCsc {
        n: sad.k.n,
        col_ptr: sad.k.col_ptr.clone(),
        row: sad.k.row.clone(),
        val,
    };
    let res = residual_bound(&h, &w, threads).expect("residual");
    lap("residual", &mut t0);
    let r2: Option<f64> = Some(res);
    println!(
        "n_saddle {} nnz_K {} factor_nnz {} negatives {:?} error {:?} total {:.3} s",
        sad.k.n,
        sad.k.val.len(),
        fz.factor_nnz(),
        r.map(|x| x.negatives),
        r2,
        t.elapsed().as_secs_f64()
    );
}
