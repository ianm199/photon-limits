//! Times the matrix-free Green's operator at one size and rank.
//!
//! One inner iteration of the ALM calls apply_a(V, D), apply_a(D, D) and
//! apply_s(w, V + τD). With the operator's apply cache that is two forward
//! batches (G_design·D and G_design·V') and one transpose batch per
//! iteration. Each repetition uses a fresh D, so nothing is served from the
//! cache that a real iteration would not reuse. Also reports setup time, one
//! Lanczos λ_min (wall time per step) and RSS. Prints one JSON line.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use serde_json::json;
use solver::eig;
use solver::factors::Factors;
use solver::green::{GreenData, GreenOp};
use solver::green_op::GreenSdp;
use solver::operator::SdpOperator;
use solver::profile::{Kernel, Profile};
use solver::rng::Rng;
use solver::types::BlockIdx;

fn run(dir: &PathBuf, rank: usize, reps: usize, threads: usize, lanczos: usize, dense_equiv: bool) -> Result<serde_json::Value, String> {
    let t0 = Instant::now();
    let data = GreenData::load(dir).map_err(|e| e.to_string())?;
    let mut g = GreenOp::new(data).map_err(|e| e.to_string())?;
    g.threads = threads;
    let setup_green_s = t0.elapsed().as_secs_f64();
    let (n_design, n_target, n_other, lu, padded) =
        (g.n_design(), g.n_target(), g.n_other(), g.uses_lu(), g.conv.padded());
    let t1 = Instant::now();
    let op = GreenSdp::new(g, false, 0).map_err(|e| e.to_string())?;
    let setup_sdp_s = t1.elapsed().as_secs_f64();
    let rss_setup = solver::trace::rss_bytes();
    let layout = op.layout().clone();
    let m = layout.m;
    let mut rng = Rng::new(1);
    let v = Factors::<f64>::random(&layout, &[rank, 1], &mut rng);
    let w: Vec<f64> = (0..=m).map(|_| rng.normal() * 1e-3).collect();
    let mut out = vec![0.0; m + 1];
    let mut sv = v.zeros_like();
    let mut prof = Profile::default();
    let _ = op.g.take_stats();
    let t2 = Instant::now();
    for _ in 0..reps {
        let d = Factors::<f64>::random(&layout, &[rank, 1], &mut rng);
        op.apply_a(&v, Some(&d), &mut out, &mut prof);
        op.apply_a(&d, None, &mut out, &mut prof);
        let mut vn = v.clone();
        vn.axpy(0.1, &d);
        op.apply_s(&w, &vn, &mut sv, &mut prof);
    }
    let per_iter_s = t2.elapsed().as_secs_f64() / reps as f64;
    let st = op.g.take_stats();
    if out.iter().any(|x| !x.is_finite()) || sv.data().iter().any(|x| !x.is_finite()) {
        return Err("non-finite operator output".into());
    }
    // Lanczos λ_min with a fixed step count: wall time per step.
    let t3 = Instant::now();
    let n = layout.blocks[0].n;
    let mut x = Factors::<f64>::zeros(&layout, &[1, 1]);
    let mut y = x.zeros_like();
    let mut sub = Profile::default();
    let e = eig::lanczos_matvec(n, lanczos, 0.0, 7, None, |xin, yout| {
        x.block_mut(BlockIdx::new(0)).copy_from_slice(xin);
        op.apply_s(&w, &x, &mut y, &mut sub);
        yout.copy_from_slice(y.block(BlockIdx::new(0)));
        Ok(())
    })
    .map_err(|e| e.to_string())?;
    let lanczos_step_s = t3.elapsed().as_secs_f64() / lanczos as f64;
    // The dense alternative: G_design stored, three N_d×N_d by N_d×r complex
    // products per iteration (forward D, forward V', transpose).
    let dense_per_iter_s = if dense_equiv {
        let mut g = faer::Mat::<faer::c64>::zeros(n_design, n_design);
        for j in 0..n_design {
            for i in 0..n_design {
                g[(i, j)] = faer::c64::new(rng.normal(), rng.normal());
            }
        }
        let b = faer::Mat::<faer::c64>::from_fn(n_design, rank, |i, j| faer::c64::new(((i + j) % 7) as f64, 0.5));
        let mut c = faer::Mat::<faer::c64>::zeros(n_design, rank);
        let t = Instant::now();
        for _ in 0..reps {
            for tr in [false, false, true] {
                let gm = if tr { g.as_ref().transpose() } else { g.as_ref() };
                faer::linalg::matmul::matmul(c.as_mut(), faer::Accum::Replace, gm, b.as_ref(), faer::c64::new(1.0, 0.0), faer::Par::Seq);
            }
        }
        Some(t.elapsed().as_secs_f64() / reps as f64)
    } else {
        None
    };
    let kernels: Vec<_> = Kernel::ALL
        .iter()
        .map(|&k| k as usize)
        .zip(prof.counts())
        .filter(|(_, c)| c.calls > 0)
        .map(|(i, c)| json!({"kernel": c.kernel, "ms_per_iter": prof.nanos[i] as f64 * 1e-6 / reps as f64}))
        .collect();
    Ok(json!({
        "green_dir": dir.display().to_string(),
        "n_design": n_design, "n_target": n_target, "n_background": n_other, "background": if lu { "lu" } else { "gmres" },
        "fft_grid": padded, "sdp_n": n, "m": m, "rank": rank, "threads": threads, "reps": reps,
        "setup_green_s": setup_green_s, "setup_sdp_s": setup_sdp_s,
        "per_inner_iter_s": per_iter_s,
        "solves_per_iter": st.solves as f64 / reps as f64,
        "gmres_iters_per_solve": if st.solves > 0 { st.gmres_iters as f64 / st.solves as f64 } else { 0.0 },
        "convs_per_iter": st.convs as f64 / reps as f64,
        "kernels": kernels,
        "lanczos_steps": lanczos, "lanczos_step_s": lanczos_step_s, "lanczos_value": e.value,
        "factor_bytes": v.bytes(), "operator_bytes": op.bytes(),
        "rss_after_setup": rss_setup, "rss_end": solver::trace::rss_bytes(),
        "dense_g_design_bytes": (n_design * n_design * 16) as u64,
        "dense_equiv_per_iter_s_1thread": dense_per_iter_s,
    }))
}

fn main() -> ExitCode {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let get = |f: &str| a.iter().position(|x| x == f).and_then(|i| a.get(i + 1)).cloned();
    let Some(dir) = get("--green") else {
        eprintln!("usage: solver-bench-green --green DIR [--rank R] [--reps K] [--threads T] [--lanczos S] [--dense-equiv]");
        return ExitCode::from(64);
    };
    let num = |f: &str, d: usize| get(f).and_then(|x| x.parse().ok()).unwrap_or(d);
    match run(&PathBuf::from(dir), num("--rank", 41), num("--reps", 3), num("--threads", 1), num("--lanczos", 20), a.iter().any(|x| x == "--dense-equiv")) {
        Ok(v) => {
            println!("{v}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(2)
        }
    }
}
