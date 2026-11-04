//! Negative-pivot counts of fl(K~ - sigma I) on the certifier's shift grid,
//! from faer's binary64 LDL^H and, at chosen grid steps, from the
//! double-double factorization. Not part of the certificate.
//!
//! cargo run --release --example shift_probe -- SPEC.json Y threads beta [dd_step ...]
//! A grid step j is the shift scale 2^(-20 - 2j). PROVE=1 also runs the
//! double-double residual at each dd step.

use std::time::Instant;

use certify::dense_assemble::Coefs;
use certify::inputs::parse_dual;
use certify::sparse_bound::{Factorizer, Layout, assemble, attempt, equilibrate};
use certify::sparse_input::{helmholtz, parse_sparse_spec};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let threads: usize = a[2].parse().unwrap();
    let beta: f64 = a[3].parse().unwrap();
    let dd_steps: Vec<i32> = a[4..].iter().map(|s| s.parse().unwrap()).collect();
    let prove = std::env::var("PROVE").is_ok_and(|v| v == "1");
    let t0 = Instant::now();
    let spec = parse_sparse_spec(&std::fs::read(&a[0]).unwrap()).unwrap();
    let yb = std::fs::read(&a[1]).unwrap();
    let y = parse_dual(std::path::Path::new(&a[1]), &yb).unwrap();
    let m = helmholtz(&spec).unwrap();
    let mut coef = vec![-1.0];
    coef.extend_from_slice(&y);
    if let Ok(mult) = std::env::var("YNU_MULT") {
        let last = coef.len() - 1;
        coef[last] *= mult.parse::<f64>().unwrap();
        eprintln!("y_nu scaled by {mult}: {:e}", coef[last]);
    }
    if let Ok(mb) = std::env::var("MARGIN_B") {
        let last = coef.len() - 1;
        let d = mb.parse::<f64>().unwrap() * coef[last];
        for i in (2..last).step_by(2) {
            coef[i] += d;
        }
        eprintln!("b_j raised by {d:e}");
    }
    let co = Coefs::new(&spec.dense, &coef).unwrap();
    let mut sad = assemble(&spec, &m, &co, beta).unwrap();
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
    eprintln!(
        "[{:.1} s] n {} m_c {} scale {:.6e} assembly {:.3e}",
        t0.elapsed().as_secs_f64(),
        sad.k.n,
        sad.m_c,
        sad.scale,
        sad.err_norm
    );
    let skip64 = std::env::var("SKIP64").is_ok_and(|v| v == "1");
    let grid: Vec<f64> = match std::env::var("SIGMAS") {
        Ok(s) => s.split(',').map(|x| x.parse().unwrap()).collect(),
        Err(_) => (0..17)
            .map(|j| sad.scale * (2.0f64).powi(-20 - 2 * j))
            .collect(),
    };
    for (j, &sigma) in grid.iter().enumerate() {
        let j = j as i32;
        if !skip64 {
            let t = Instant::now();
            let r = attempt(&sad, &fz, sigma, false).unwrap();
            match r {
                Some(at) => eprintln!(
                    "step {j:2} sigma {sigma:.4e} b64 negatives {} (excess {:+}) {:.1} s",
                    at.negatives,
                    at.negatives as i64 - sad.m_c as i64,
                    t.elapsed().as_secs_f64()
                ),
                None => eprintln!("step {j:2} sigma {sigma:.4e} b64 factorization failed"),
            }
        }
        if dd_steps.contains(&j) {
            let t = Instant::now();
            if prove {
                match attempt(&sad, &fz, sigma, true).unwrap() {
                    Some(at) => eprintln!(
                        "step {j:2} sigma {sigma:.4e}  dd negatives {} (excess {:+}) residual {:.3e} total {:.3e} proven {} {:.1} s",
                        at.negatives,
                        at.negatives as i64 - sad.m_c as i64,
                        at.residual,
                        at.total_err,
                        at.proven,
                        t.elapsed().as_secs_f64()
                    ),
                    None => eprintln!("step {j:2} sigma {sigma:.4e}  dd factorization failed"),
                }
            } else {
                let (val, _) = certify::sparse_bound::shifted(&sad.k, sigma).unwrap();
                match fz.factor_dd(&val) {
                    Ok(w) => eprintln!(
                        "step {j:2} sigma {sigma:.4e}  dd negatives {} (excess {:+}) {:.1} s",
                        w.negatives(),
                        w.negatives() as i64 - sad.m_c as i64,
                        t.elapsed().as_secs_f64()
                    ),
                    Err(e) => eprintln!("step {j:2} sigma {sigma:.4e}  dd failed: {e}"),
                }
            }
        }
    }
    eprintln!("[{:.1} s] done", t0.elapsed().as_secs_f64());
}
