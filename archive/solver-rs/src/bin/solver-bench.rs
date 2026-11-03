//! Times the four data kernels of one inner iteration at a fixed rank.
//!
//! One inner iteration does apply_a(V, D), apply_a(D, D) and apply_s(w, V)
//! (the last is a transposed SpMV plus an SpMM). This tool repeats that
//! triple and prints one JSON line with per-kernel ns and flops per
//! iteration, so the complex and embedded forms can be compared at matched
//! rank (r complex columns against 2r real ones).

use std::path::PathBuf;
use std::process::ExitCode;

use serde_json::json;
use solver::factors::Factors;
use solver::model;
use solver::operator::{SdpOperator, SparseOperator};
use solver::profile::Profile;
use solver::rng::Rng;
use solver::scalar::Real;
use solver::sdpa;

fn bench<T: Real>(path: &PathBuf, complex: bool, rank: usize, reps: usize) -> Result<serde_json::Value, String> {
    let p = sdpa::read(path).map_err(|e| e.to_string())?;
    let m = model::build(&p, complex);
    let op = SparseOperator::<T>::new(&m, false).map_err(|e| e.to_string())?;
    let ranks: Vec<usize> = m.layout.blocks.iter().map(|_| rank).collect();
    let mut rng = Rng::new(1);
    let v = Factors::<T>::random(&m.layout, &ranks, &mut rng);
    let d = Factors::<T>::random(&m.layout, &ranks, &mut rng);
    let w: Vec<T> = (0..=m.layout.m).map(|_| T::from_f64(rng.normal())).collect();
    let mut out = vec![T::ZERO; m.layout.m + 1];
    let mut g = v.zeros_like();
    let mut warm = Profile::default();
    op.apply_a(&v, Some(&d), &mut out, &mut warm);
    op.apply_s(&w, &v, &mut g, &mut warm);
    let mut prof = Profile::default();
    for _ in 0..reps {
        op.apply_a(&v, Some(&d), &mut out, &mut prof);
        op.apply_a(&d, None, &mut out, &mut prof);
        op.apply_s(&w, &v, &mut g, &mut prof);
    }
    let kernels: Vec<_> = prof
        .counts()
        .iter()
        .zip(prof.times())
        .filter(|(c, _)| c.calls > 0)
        .map(|(c, t)| json!({"kernel": c.kernel, "ns_per_iter": t.ns as f64 / reps as f64, "flops_per_iter": c.flops as f64 / reps as f64}))
        .collect();
    Ok(json!({
        "instance": path.file_stem().map(|s| s.to_string_lossy().into_owned()),
        "complex_native": complex,
        "block_kind": m.layout.blocks[0].kind,
        "n": m.layout.blocks[0].n,
        "rank": rank,
        "precision": T::NAME,
        "reps": reps,
        "ns_per_iter": prof.total_nanos() as f64 / reps as f64,
        "flops_per_iter": prof.flops.iter().sum::<u64>() as f64 / reps as f64,
        "factor_bytes": v.bytes(),
        "operator_bytes": op.bytes(),
        "kernels": kernels,
    }))
}

fn main() -> ExitCode {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let get = |f: &str| a.iter().position(|x| x == f).and_then(|i| a.get(i + 1)).cloned();
    let (Some(sdpa), Some(rank)) = (get("--sdpa"), get("--rank").and_then(|r| r.parse::<usize>().ok())) else {
        eprintln!("usage: solver-bench --sdpa X --rank R [--complex-native] [--precision f32|f64] [--reps K]");
        return ExitCode::from(64);
    };
    let complex = a.iter().any(|x| x == "--complex-native");
    let reps = get("--reps").and_then(|r| r.parse().ok()).unwrap_or(200);
    let path = PathBuf::from(sdpa);
    let res = match get("--precision").as_deref() {
        Some("f32") => bench::<f32>(&path, complex, rank, reps),
        None | Some("f64") => bench::<f64>(&path, complex, rank, reps),
        Some(p) => Err(format!("--precision: '{p}' is not f32 or f64")),
    };
    match res {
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
