//! Recovers a dual y from a saved primal factor V by least squares on
//! S(y)·V = 0 (see `solver::recover`), reports λ_min of F(y) per block and
//! the predicted certified bound, and certifies y.
//!
//! usage: solver-recover --sdpa X.dat-s --meta X.json --v V.npy --out DIR
//!          [--y0 Y] [--row-scaling] [--complex-native] [--max-iter N] [--tol T]
//!          [--certifier PATH] [--strict-eps E] [--zero I ...]
//! --y0 starts CGLS from that dual (default 0). --strict-eps E targets
//! (C − E·I)V, so F(y) = E·I on range(V) (file units). --zero I (1-based,
//! repeatable) holds y_I = 0.

use std::path::PathBuf;
use std::process::ExitCode;

use solver::certify::Certifier;
use solver::error::SolverError;
use solver::operator::{SdpOperator, SparseOperator};
use solver::recover::{RecoverOptions, recover_report};
use solver::{dualio, meta, model, sdpa};

fn main() -> ExitCode {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    match run(&raw) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}

fn run(raw: &[String]) -> Result<(), SolverError> {
    let opt = |f: &str| raw.iter().position(|x| x == f).and_then(|i| raw.get(i + 1)).cloned();
    let need = |f: &str| opt(f).ok_or_else(|| SolverError::Options(format!("{f} is required")));
    let num = |f: &str, d: f64| -> Result<f64, SolverError> {
        opt(f).map(|s| s.parse().map_err(|_| SolverError::Options(format!("{f}: '{s}' is not a number")))).unwrap_or(Ok(d))
    };
    let flag = |f: &str| raw.iter().any(|x| x == f);
    let sdpa_path = PathBuf::from(need("--sdpa")?);
    let meta_path = PathBuf::from(need("--meta")?);
    let v_path = PathBuf::from(need("--v")?);
    let out = PathBuf::from(need("--out")?);
    std::fs::create_dir_all(&out).map_err(|e| SolverError::io(&out, e))?;

    let meta = meta::read(&meta_path, &sdpa_path)?;
    let problem = sdpa::read(&sdpa_path)?;
    let model = model::build(&problem, flag("--complex-native"));
    let op = SparseOperator::<f64>::new(&model, flag("--row-scaling"))?;
    let m = op.layout().m;
    let v = dualio::read_factor(&v_path, op.layout())?;
    let y0 = match opt("--y0") {
        Some(p) => dualio::read_dual(&PathBuf::from(p))?,
        None => vec![0.0; m],
    };
    if y0.len() != m {
        return Err(SolverError::Options(format!("--y0 has {} entries, m = {m}", y0.len())));
    }
    let eps = num("--strict-eps", 0.0)?;
    if eps != 0.0 && flag("--complex-native") {
        return Err(SolverError::Options("--strict-eps assumes block mult 1; drop --complex-native".into()));
    }
    let shift = eps / op.scaling().obj;
    let mut fixed = Vec::new();
    for (k, a) in raw.iter().enumerate() {
        if a == "--zero" {
            let i: usize = raw.get(k + 1).and_then(|s| s.parse().ok()).filter(|&i| i >= 1 && i <= m)
                .ok_or_else(|| SolverError::Options(format!("--zero needs an index in 1..={m}")))?;
            fixed.push(i - 1);
        }
    }
    let ropts = RecoverOptions { max_iter: num("--max-iter", 5000.0)? as usize, tol: num("--tol", 1e-12)?, shift, fixed: fixed.clone() };
    let nu = meta.identity_direction_index as usize - 1;
    let (y, mut report) = recover_report(&op, &v, &y0, &problem.c, nu, meta.sense, &ropts)?;
    let y_sha = dualio::write_npy(&out.join("y_recovered.npy"), &y)?;
    let cert = match opt("--certifier") {
        Some(exe) => {
            let mp = out.join("certifier-meta.json");
            std::fs::write(&mp, meta::certifier_json(&meta)).map_err(|e| SolverError::io(&mp, e))?;
            let c = Certifier { exe: PathBuf::from(exe), sdpa: sdpa_path.clone(), meta: mp };
            let dd = out.join("duals");
            std::fs::create_dir_all(&dd).map_err(|e| SolverError::io(&dd, e))?;
            Some(c.run(&dd, 0, &y, true)?)
        }
        None => None,
    };
    let extra = serde_json::json!({
        "sdpa": sdpa_path.display().to_string(), "sdpa_sha256": meta.sdpa_sha256,
        "v": v_path.display().to_string(), "v_sha256": meta::file_sha256(&v_path)?,
        "y0_sha256": opt("--y0").map(|p| meta::file_sha256(&PathBuf::from(p))).transpose()?,
        "strict_eps": eps, "zero": fixed.iter().map(|i| i + 1).collect::<Vec<_>>(), "row_scaling": flag("--row-scaling"), "y_recovered_npy_sha256": y_sha, "certificate": cert,
    });
    if let (Some(r), Some(e)) = (report.as_object_mut(), extra.as_object()) {
        r.extend(e.clone());
    }
    let rp = out.join("recover.json");
    std::fs::write(&rp, format!("{report:#}\n")).map_err(|e| SolverError::io(&rp, e))?;
    println!("{report}");
    Ok(())
}
