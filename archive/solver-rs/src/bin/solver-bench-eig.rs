//! Times λ_min of the first SDP block of S(w) at a dual y: the 300-step
//! sparse Lanczos, the warm-started dense Lanczos cold, then warm (after a 1e-6 relative change in y), and
//! for n ≤ --dense-max a dense reference.
//!
//! usage: solver-bench-eig --sdpa X.dat-s [--y Y | --y-random S] [--threads T] [--dense-max N]

use std::path::Path;
use std::time::Instant;

use solver::operator::{SdpOperator, SparseOperator};
use solver::profile::Profile;
use solver::types::BlockIdx;

fn main() {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    let get = |f: &str| raw.iter().position(|x| x == f).and_then(|i| raw.get(i + 1)).cloned();
    let Some(sdpa) = get("--sdpa") else {
        eprintln!("usage: solver-bench-eig --sdpa X.dat-s [--y Y | --y-random S] [--threads T] [--dense-max N]");
        return;
    };
    let t = Instant::now();
    let p = match solver::sdpa::read(Path::new(&sdpa)) {
        Ok(p) => p,
        Err(e) => return eprintln!("{e}"),
    };
    let model = solver::model::build(&p, false);
    let mut op = match SparseOperator::<f64>::new(&model, true) {
        Ok(o) => o,
        Err(e) => return eprintln!("{e}"),
    };
    let load_s = t.elapsed().as_secs_f64();
    op.eig_threads = get("--threads").and_then(|s| s.parse().ok()).unwrap_or(op.eig_threads);
    let dense_max: usize = get("--dense-max").and_then(|s| s.parse().ok()).unwrap_or(4000);
    let sc = SdpOperator::<f64>::scaling(&op).clone();
    let m = sc.row.len();
    let y = match get("--y") {
        Some(f) => solver::dualio::read_dual(Path::new(&f)).unwrap_or_else(|e| {
            eprintln!("{e}");
            vec![0.0; m]
        }),
        None => match get("--y-random").and_then(|s| s.parse::<f64>().ok()) {
            Some(s) => {
                let mut rng = solver::rng::Rng::new(3);
                (0..m).map(|_| s * rng.normal()).collect()
            }
            None => vec![0.0; m],
        },
    };
    let w_of = |y: &[f64]| {
        let mut w = vec![0.0; m + 1];
        w[0] = 1.0;
        for i in 0..m {
            w[i + 1] = y[i] * sc.row[i] / sc.obj;
        }
        w
    };
    let w = w_of(&y);
    let b = (0..SdpOperator::<f64>::layout(&op).blocks.len())
        .find(|&i| SdpOperator::<f64>::layout(&op).blocks[i].kind != solver::layout::BlockKind::Lp)
        .unwrap_or(0);
    let b = BlockIdx::new(b);
    let n = SdpOperator::<f64>::layout(&op).blocks[b.get()].n;
    let mut prof = Profile::default();
    let t = Instant::now();
    let lz = solver::eig::min_eig_lanczos(&op, &w, b);
    let lanczos_s = t.elapsed().as_secs_f64();
    op.reset_eig_warm();
    let t = Instant::now();
    let cold = op.min_eig(&w, b, &mut prof);
    let cold_s = t.elapsed().as_secs_f64();
    let y2: Vec<f64> = y.iter().enumerate().map(|(i, v)| v * (1.0 + 1e-6 * ((i % 7) as f64 - 3.0))).collect();
    let w2 = w_of(&y2);
    let t = Instant::now();
    let warm = op.min_eig(&w2, b, &mut prof);
    let warm_s = t.elapsed().as_secs_f64();
    let (mut dense, mut dense2, mut dense_s) = (None, None, None);
    if n <= dense_max {
        let t = Instant::now();
        dense = solver::eig::min_eig_dense(&op, &w, b).ok();
        dense_s = Some(t.elapsed().as_secs_f64());
        dense2 = solver::eig::min_eig_dense(&op, &w2, b).ok();
    }
    let pair = |e: &Result<solver::eig::EigPair, _>| match e {
        Ok(e) => serde_json::json!({"value": e.value, "residual": e.residual, "iters": e.iters, "method": e.method}),
        Err(e) => serde_json::json!({"error": format!("{e:?}")}),
    };
    println!(
        "{}",
        serde_json::json!({
            "sdpa": sdpa, "n": n, "threads": op.eig_threads, "load_s": load_s,
            "lanczos": pair(&lz), "lanczos_s": lanczos_s,
            "new_cold": pair(&cold), "new_cold_s": cold_s,
            "new_warm": pair(&warm), "new_warm_s": warm_s,
            "dense": dense, "dense_perturbed": dense2, "dense_s": dense_s,
        })
    );
}
