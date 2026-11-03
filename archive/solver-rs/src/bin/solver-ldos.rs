//! Solves the LDOS bound SDP (G4/G5b/G6a family) with the dense FDFD Green's
//! operator built in Rust, without an SDPA file.
//!
//! Writes the usual run directory plus `y_final.npy`, `y_best.npy` (SDPA y in
//! the G4 file convention, f64) with their sha256 in `summary.json`, and
//! `spec.json` naming the geometry, χ, θ and κ the dual belongs to. When
//! --sdpa and --meta name a matching file, the certifier runs on it.

use std::path::{Path, PathBuf};
use std::process::ExitCode;

use faer::c64;
use serde_json::json;
use solver::alm::{self, Identity, Options, Sense};
use solver::certify::Certifier;
use solver::dualio::write_npy;
use solver::error::SolverError;
use solver::fdfd::{LdosGeometry, LdosGreen};
use solver::ldos::LdosSdp;
use solver::recover::{RecoverOptions, recover_report};
use solver::operator::SdpOperator;
use solver::trace::RunWriter;
use tracing_subscriber::EnvFilter;

const USAGE: &str = "usage: solver-ldos --l-cells N --theta T --kappa K --out DIR [options]
  --chi-im X            Im chi (Re chi = 5), default 1e-4
  --instance-json F     read theta, kappa and chi from a G4/G5b instance JSON instead
  --sdpa X --meta Y     certify against this SDPA file (G4/G5b sizes)
  --certifier PATH --certify-every N
  --tol T --max-outer N --max-inner N --rho0 R --rho-factor F --lbfgs-mem K --rank-factor F --fit-init-scale --fixed-inner --inner-tol-rho C --patience N --target-bound X
  --warm-y PATH --trace-inner N --diverge-stop --safe-multipliers --timed --time-limit S
  --res R               cells per wavelength (default 40); source, margin and PML keep their physical size
  --warm-y-coarse Y     warm start from the dual of the same domain on an F-times coarser grid,
  --coarse-factor F     solved with kappa / F^2 (default F = 2); multipliers are divided by F^2
  --tile N              G column tile for the sparse solves (default 256)
  --green dense|lu      G as a stored dense matrix or through the sparse LU of M
                        (default dense up to 80 cells, about 6,400 pixels)
  --threads N           threads for the G products (default 1)
  --strict-eps E        solve with C − εI, so F(y) ⪰ εI on the original problem (file units)
  --no-rank-steps       keep the starting rank (no eigenvector rank steps)
  --save-v-every N      write the primal factor to factors/v_<iter>.npy every N outer iterations (v_final.npy always)
  --recover-v V         no solve: recover y from the primal factor V by least squares on S(y)V = 0, report
                        lambda_min and the predicted bound, certify, and write y_recovered.npy and recover.json.
                        With --strict-eps the least squares is on (C − εI − A*y)V = 0.
  --recover-y0 Y --recover-iters N   CGLS start (default 0) and iteration cap (default 5000)";

/// Maps a dual on an F-times coarser pixel grid to this one: each pixel takes
/// its parent's Re and Im multipliers, and every multiplier (the
/// normalization's included) is divided by F², since the pixel sums and the
/// normalization row grow with the pixel count.
fn refine_dual(yc: &[f64], l_cells: usize, f: usize) -> Result<Vec<f64>, SolverError> {
    let lc = l_cells / f.max(1);
    if f == 0 || lc * f != l_cells || yc.len() != 2 * lc * lc + 1 {
        return Err(SolverError::Options(format!("coarse dual of length {} does not fit L = {l_cells} cells at factor {f}", yc.len())));
    }
    let w = 1.0 / (f * f) as f64;
    let mut y = vec![0.0; 2 * l_cells * l_cells + 1];
    for i in 0..l_cells {
        for j in 0..l_cells {
            let (k, kc) = (i * l_cells + j, (i / f) * lc + j / f);
            y[2 * k] = w * yc[2 * kc];
            y[2 * k + 1] = w * yc[2 * kc + 1];
        }
    }
    y[2 * l_cells * l_cells] = w * yc[2 * lc * lc];
    Ok(y)
}

fn main() -> ExitCode {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    tracing_subscriber::fmt().with_env_filter(EnvFilter::from_env("SOLVER_LOG")).with_writer(std::io::stderr).init();
    match run(&raw) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("error: {e}\n{USAGE}");
            ExitCode::from(2)
        }
    }
}

fn run(raw: &[String]) -> Result<bool, SolverError> {
    let get = |f: &str| raw.iter().position(|x| x == f).and_then(|i| raw.get(i + 1)).cloned();
    let has = |f: &str| raw.iter().any(|x| x == f);
    let num = |f: &str| -> Result<Option<f64>, SolverError> {
        get(f).map(|s| s.parse::<f64>().map_err(|_| SolverError::Options(format!("{f}: '{s}'")))).transpose()
    };
    let l_cells = num("--l-cells")?.ok_or_else(|| SolverError::Options("--l-cells is required".into()))? as usize;
    let out = PathBuf::from(get("--out").ok_or_else(|| SolverError::Options("--out is required".into()))?);
    let (mut theta, mut kappa, mut chi_im) = (num("--theta")?, num("--kappa")?, num("--chi-im")?.unwrap_or(1e-4));
    if let Some(f) = get("--instance-json") {
        let v: serde_json::Value = serde_json::from_slice(&std::fs::read(&f).map_err(|e| SolverError::io(&f, e))?)
            .map_err(|e| SolverError::Meta(format!("{f}: {e}")))?;
        let fm = &v["formulation"];
        theta = theta.or(fm["theta"].as_f64());
        kappa = kappa.or(fm["kappa"].as_f64());
        if let Some(c) = fm["chi"].as_array().and_then(|c| c.get(1)).and_then(|x| x.as_f64()) {
            chi_im = c;
        }
    }
    let theta = theta.ok_or_else(|| SolverError::Options("--theta (or --instance-json) is required".into()))?;
    let kappa = kappa.ok_or_else(|| SolverError::Options("--kappa (or --instance-json) is required".into()))?;
    let mut o = Options { deterministic: !has("--timed"), ..Options::default() };
    if let Some(x) = num("--tol")? {
        o.tol = x;
    }
    if let Some(x) = num("--max-outer")? {
        o.max_outer = x as usize;
    }
    if let Some(x) = num("--max-inner")? {
        o.max_inner = x as usize;
    }
    o.rho0 = num("--rho0")?;
    if let Some(x) = num("--rho-factor")? {
        o.rho_factor = x;
    }
    if let Some(x) = num("--lbfgs-mem")? {
        o.lbfgs_mem = x as usize;
    }
    if let Some(x) = num("--rank-factor")? {
        o.rank_factor = x;
    }
    o.fit_init_scale = has("--fit-init-scale");
    o.rank_steps = !has("--no-rank-steps");
    o.patience = num("--patience")?.map(|x| x as usize);
    o.target_bound = num("--target-bound")?;
    o.trace_inner = num("--trace-inner")?.map(|x| x as usize);
    o.time_limit = num("--time-limit")?;
    o.diverge_stop = has("--diverge-stop");
    o.safe_multipliers = has("--safe-multipliers");
    o.adaptive_inner = !has("--fixed-inner");
    o.inner_tol_rho = num("--inner-tol-rho")?;
    o.precgd = has("--precgd");
    if let Some(x) = num("--precgd-eta")? {
        o.precgd_eta = x;
    }
    if let Some(p) = get("--warm-y") {
        o.warm_y = Some(solver::dualio::read_dual(Path::new(&p))?);
    }
    if let Some(p) = get("--warm-y-coarse") {
        let f = num("--coarse-factor")?.unwrap_or(2.0) as usize;
        o.warm_y = Some(refine_dual(&solver::dualio::read_dual(Path::new(&p))?, l_cells, f)?);
    }
    let tile = num("--tile")?.unwrap_or(256.0) as usize;

    std::fs::create_dir_all(&out).map_err(|e| SolverError::io(&out, e))?;
    let t0 = std::time::Instant::now();
    let res = num("--res")?.unwrap_or(40.0) as usize;
    let geom = LdosGeometry::with_res(l_cells, res);
    let dense = match get("--green").as_deref() {
        Some("dense") => true,
        Some("lu") => false,
        None => l_cells <= 80,
        Some(x) => return Err(SolverError::Options(format!("--green: '{x}' (dense or lu)"))),
    };
    let green = LdosGreen::build(geom, tile, dense)?;
    let build_s = t0.elapsed().as_secs_f64();
    let n_pix = green.n;
    let (scale, rho_vac) = (green.scale, green.rho_vac);
    let chi = c64::new(5.0, chi_im);
    let t1 = std::time::Instant::now();
    let threads = num("--threads")?.unwrap_or(1.0) as usize;
    let mut op = LdosSdp::new(green, chi, theta, kappa, true, threads)?;
    op.strict_eps = num("--strict-eps")?.unwrap_or(0.0);
    let setup_s = t1.elapsed().as_secs_f64();
    let m = op.layout().m;
    o.sense = Sense { scale, offset: 1.0 };
    o.identity = Some(Identity { index: m - 1, c_nu: kappa });

    let (nx, ny, src, design) = geom.layout();
    let spec = json!({
        "family": "2D TM LDOS bound, arXiv 2504.10469 App. A, pixel-level QCQP (G4 dense form), solved by solver-rs",
        "geometry": {"L_cells": l_cells, "L_wavelengths": l_cells as f64 / res as f64, "d_cells": geom.d_cells, "res": geom.res,
                     "margin_cells": geom.margin_cells, "pml_cells": geom.pml_cells, "fdfd_dims": [nx, ny],
                     "source_cell": [src.0, src.1], "design_first_cell": [design[0].0, design[0].1]},
        "chi": [5.0, chi_im], "theta": theta, "kappa": kappa, "n_pixels": n_pix, "m": m,
        "scale": scale, "rho_vac": rho_vac,
        "y_convention": "SDPA y of the G4 files: y_{2j-1} Re, y_{2j} Im multiplier of pixel j (1-based), y_m the normalization; eta = 1 + scale c^T y with c = kappa e_m",
        "green": "G[i,j] = omega^2 (M^-1)[design_i, design_j], M = -lap_h - omega^2 with SC-PML (order 3, R = 1e-8), built by solver-rs src/fdfd.rs (a port of builder/ldos.py); matches g4-ldos-L0p5-imchi4 to 5e-15",
    });
    std::fs::write(out.join("spec.json"), format!("{spec:#}\n")).map_err(|e| SolverError::io(out.join("spec.json"), e))?;

    let cert = match (get("--sdpa"), get("--meta"), get("--certifier")) {
        (Some(s), Some(mt), Some(exe)) => {
            let sdpa = PathBuf::from(s);
            let meta = solver::meta::read(Path::new(&mt), &sdpa)?;
            let mp = out.join("certifier-meta.json");
            std::fs::write(&mp, solver::meta::certifier_json(&meta)).map_err(|e| SolverError::io(&mp, e))?;
            let every = num("--certify-every")?.unwrap_or(10.0) as usize;
            Some((Certifier { exe: PathBuf::from(exe), sdpa, meta: mp }, every.max(1)))
        }
        _ => None,
    };
    if let Some(vp) = get("--recover-v") {
        let v = solver::dualio::read_factor(Path::new(&vp), op.layout())?;
        let y0 = match get("--recover-y0") {
            Some(p) => solver::dualio::read_dual(Path::new(&p))?,
            None => vec![0.0; m],
        };
        let mut c = vec![0.0; m];
        c[m - 1] = kappa;
        let ropts = RecoverOptions { max_iter: num("--recover-iters")?.unwrap_or(5000.0) as usize, tol: 1e-12, shift: 0.0, fixed: Vec::new() };
        let (y, mut report) = recover_report(&op, &v, &y0, &c, m - 1, o.sense, &ropts)?;
        let y_sha = write_npy(&out.join("y_recovered.npy"), &y)?;
        let rec = match &cert {
            Some((c, _)) => {
                let dd = out.join("duals");
                std::fs::create_dir_all(&dd).map_err(|e| SolverError::io(&dd, e))?;
                Some(c.run(&dd, 0, &y, true)?)
            }
            None => None,
        };
        let extra = json!({"v": vp, "v_sha256": solver::meta::file_sha256(Path::new(&vp))?, "strict_eps": op.strict_eps,
            "green_mode": if dense { "dense" } else { "lu" }, "threads": threads, "y_recovered_npy_sha256": y_sha, "certificate": rec});
        if let (Some(r), Some(e)) = (report.as_object_mut(), extra.as_object()) {
            r.extend(e.clone());
        }
        std::fs::write(out.join("recover.json"), format!("{report:#}
")).map_err(|e| SolverError::io(out.join("recover.json"), e))?;
        println!("{report}");
        return Ok(true);
    }
    let config = json!({"solver": "solver-ldos", "l_cells": l_cells, "chi_im": chi_im, "theta": theta, "kappa": kappa,
        "adaptive_inner": o.adaptive_inner, "inner_tol_rho": o.inner_tol_rho, "precgd": o.precgd, "precgd_eta": o.precgd_eta, "tol": o.tol, "rho0": o.rho0, "rho_factor": o.rho_factor, "lbfgs_mem": o.lbfgs_mem, "rank_factor": o.rank_factor, "fit_init_scale": o.fit_init_scale, "max_inner": o.max_inner, "max_outer": o.max_outer, "patience": o.patience, "target_bound": o.target_bound,
        "green_build_s": build_s, "operator_setup_s": setup_s, "deterministic": o.deterministic,
        "strict_eps": op.strict_eps, "threads": threads, "green_mode": if dense { "dense" } else { "lu" }, "precision": "f64", "complex_native": false, "row_scaling": true, "instance": format!("ldos-L{l_cells}cells-imchi{chi_im:e}")});
    std::fs::write(out.join("config.json"), format!("{config:#}\n")).map_err(|e| SolverError::io(out.join("config.json"), e))?;
    let mut writer = RunWriter::new(&out, cert, o.deterministic)?;
    writer.factor_every = num("--save-v-every")?.map(|x| x as usize);
    let sol = alm::solve::<f64, _>(&op, &o, &mut writer)?;
    if let Some(b) = &sol.best {
        if !writer.cert_records.iter().any(|c| c.iter == b.iter) {
            writer.certify(b.iter, &b.y)?;
        }
    }
    let final_sha = write_npy(&out.join("y_final.npy"), &sol.y)?;
    let v_sha = solver::dualio::write_factor(&out.join("v_final.npy"), &sol.v, sol.last.iter)?;
    let best_sha = match &sol.best {
        Some(b) => Some(write_npy(&out.join("y_best.npy"), &b.y)?),
        None => None,
    };
    let best_cert = writer
        .cert_records
        .iter()
        .filter_map(|c| c.certified_bound.map(|x| (c.iter, x.get())))
        .reduce(|a, b| if b.1 < a.1 { b } else { a });
    let summary = json!({
        "status": sol.status, "outer_iters": sol.last.iter, "pinf": sol.last.pinf, "dinf": sol.last.dinf, "gap": sol.last.gap,
        "rank": sol.last.rank, "dual_obj": sol.last.dual_obj, "primal_obj": sol.last.primal_obj,
        "best_predicted": sol.best.as_ref().map(|b| json!({"iter": b.iter, "predicted_certified": b.predicted})),
        "best_certified": best_cert.map(|(i, b)| json!({"iter": i, "certified_bound": b})),
        "v_final_npy_sha256": v_sha, "y_final_npy_sha256": final_sha, "y_best_npy_sha256": best_sha,
        "green_build_s": build_s, "n_pixels": n_pix,
    });
    std::fs::write(out.join("summary.json"), format!("{summary:#}\n")).map_err(|e| SolverError::io(out.join("summary.json"), e))?;
    println!("{}", out.display());
    Ok(matches!(sol.status, alm::Status::Converged | alm::Status::TargetReached))
}
