//! Solves one SDPA instance and writes a run directory.

use std::path::PathBuf;
use std::process::ExitCode;

use serde_json::json;
use solver::alm::{self, Options, Solution};
use solver::certify::Certifier;
use solver::error::SolverError;
use solver::model;
use solver::operator::SparseOperator;
use solver::scalar::Real;
use solver::trace::RunWriter;
use solver::{meta, sdpa};
use tracing_subscriber::EnvFilter;

const USAGE: &str = "usage: solver-solve --sdpa X.dat-s --meta X.json [options]
  --out DIR              run directory (default runs/<utc>-cpu-<name>-solver-rs-<prec>[-cplx])
  --precision f64|f32    iteration precision (default f64); the dual is always f64
  --complex-native       solve embedded Hermitian blocks as complex blocks
  --row-scaling          divide rows by their norms
  --deterministic        keep wall time out of trace.jsonl (default on)
  --timed                put wall time in trace.jsonl; allows --time-limit
  --time-limit S         stop after S seconds (needs --timed)
  --tol T  --max-outer N  --max-inner N  --rho0 R  --rank-factor F  --seed S
  --no-rank-steps        disable eigenvector rank steps
  --certifier PATH       certifier binary
  --certify-every N      certify y every N outer iterations and at the end
  --warm-y PATH          warm-start from an SDPA y (text or .npy), e.g. another solver's dual
  --target-bound X       stop once the predicted certified bound reaches X
  --patience N           stop after N outer iterations without a better predicted bound
  --green DIR            use the matrix-free Green's operator from DIR (scripts/export_green.py);
                         --sdpa and --meta still name the instance for the certifier
  --threads N            worker threads for the Green applies (default 1)
  --safe-multipliers     update λ only after a converged inner solve; otherwise grow ρ
  --trace-inner N        write inner.jsonl every N inner iterations
  --diverge-stop         stop when primal infeasibility exceeds 1000× its best value
  --fit-init-scale       scale the random cold start per block to fit A(VVᴴ) ≈ b
  --inner-tol-rho C      inner tolerance at least C / rho (LoRADS uses 0.1)
  --fixed-inner          keep the inner cap at --max-inner (default: double it, up to 8x, after a capped inner solve)
  --precgd               precondition the inner gradient by (VᵀV + ηI)⁻¹, η = precgd-eta · residual
  --precgd-eta X         default 1
  --save-v-every N       write the primal factor to factors/v_<iter>.npy every N outer iterations
                         (v_final.npy is always written)
  --gpu                  run the operator on the CUDA device in the chosen --precision (build with --features gpu)
exit codes: 0 converged or target reached, 1 otherwise, 2 error, 64 usage";

struct Args {
    sdpa: PathBuf,
    meta: PathBuf,
    out: Option<PathBuf>,
    f32: bool,
    complex: bool,
    row_scaling: bool,
    certifier: Option<PathBuf>,
    every: Option<usize>,
    warm_y: Option<PathBuf>,
    green: Option<PathBuf>,
    threads: usize,
    gpu: bool,
    save_v_every: Option<usize>,
    opts: Options,
}

fn parse_args(raw: &[String]) -> Result<Args, String> {
    let mut a = Args {
        sdpa: PathBuf::new(),
        meta: PathBuf::new(),
        out: None,
        f32: false,
        complex: false,
        row_scaling: false,
        certifier: None,
        every: None,
        warm_y: None,
        green: None,
        threads: 1,
        gpu: false,
        save_v_every: None,
        opts: Options::default(),
    };
    let mut it = raw.iter();
    let (mut have_sdpa, mut have_meta) = (false, false);
    while let Some(flag) = it.next() {
        let mut val = || it.next().cloned().ok_or_else(|| format!("{flag} needs a value"));
        fn num<F: std::str::FromStr>(flag: &str, s: String) -> Result<F, String> {
            s.parse().map_err(|_| format!("{flag}: '{s}' is not valid"))
        }
        match flag.as_str() {
            "--sdpa" => {
                a.sdpa = val()?.into();
                have_sdpa = true;
            }
            "--meta" => {
                a.meta = val()?.into();
                have_meta = true;
            }
            "--out" => a.out = Some(val()?.into()),
            "--precision" => match val()?.as_str() {
                "f64" => a.f32 = false,
                "f32" => a.f32 = true,
                p => return Err(format!("--precision: '{p}' is not f32 or f64")),
            },
            "--complex-native" => a.complex = true,
            "--row-scaling" => a.row_scaling = true,
            "--deterministic" => a.opts.deterministic = true,
            "--timed" => a.opts.deterministic = false,
            "--time-limit" => a.opts.time_limit = Some(num(flag, val()?)?),
            "--tol" => a.opts.tol = num(flag, val()?)?,
            "--max-outer" => a.opts.max_outer = num(flag, val()?)?,
            "--max-inner" => a.opts.max_inner = num(flag, val()?)?,
            "--rho0" => a.opts.rho0 = Some(num(flag, val()?)?),
            "--rank-factor" => a.opts.rank_factor = num(flag, val()?)?,
            "--seed" => a.opts.seed = num(flag, val()?)?,
            "--no-rank-steps" => a.opts.rank_steps = false,
            "--certifier" => a.certifier = Some(val()?.into()),
            "--certify-every" => a.every = Some(num(flag, val()?)?),
            "--warm-y" => a.warm_y = Some(val()?.into()),
            "--green" => a.green = Some(val()?.into()),
            "--threads" => a.threads = num(flag, val()?)?,
            "--gpu" => a.gpu = true,
            "--save-v-every" => a.save_v_every = Some(num(flag, val()?)?),
            "--safe-multipliers" => a.opts.safe_multipliers = true,
            "--trace-inner" => a.opts.trace_inner = Some(num(flag, val()?)?),
            "--diverge-stop" => a.opts.diverge_stop = true,
            "--fit-init-scale" => a.opts.fit_init_scale = true,
            "--fixed-inner" => a.opts.adaptive_inner = false,
            "--inner-tol-rho" => a.opts.inner_tol_rho = Some(num(flag, val()?)?),
            "--precgd" => a.opts.precgd = true,
            "--precgd-eta" => a.opts.precgd_eta = num(flag, val()?)?,
            "--target-bound" => a.opts.target_bound = Some(num(flag, val()?)?),
            "--patience" => a.opts.patience = Some(num(flag, val()?)?),
            f => return Err(format!("unknown flag {f}")),
        }
    }
    if !have_sdpa || !have_meta {
        return Err("--sdpa and --meta are required".into());
    }
    if a.every.is_some() != a.certifier.is_some() {
        return Err("--certify-every and --certifier go together".into());
    }
    if a.every == Some(0) {
        return Err("--certify-every must be positive".into());
    }
    if a.gpu && (a.green.is_some() || a.complex) {
        return Err("--gpu runs the SDPA operator on the real embedding; drop --green and --complex-native".into());
    }
    if a.green.is_some() && (a.f32 || a.complex) {
        return Err("--green runs in f64 on the real embedding; drop --precision f32 and --complex-native".into());
    }
    Ok(a)
}

fn utc_stamp() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let (days, rem) = (secs / 86400, secs % 86400);
    // Civil date from days since 1970-01-01 (Howard Hinnant's algorithm).
    let z = days as i64 + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let mo = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + if mo <= 2 { 1 } else { 0 };
    format!("{y:04}{mo:02}{d:02}T{:02}{:02}{:02}Z", rem / 3600, rem % 3600 / 60, rem % 60)
}

fn run<T: Real>(a: &Args, model: &model::Model, writer: &mut RunWriter) -> Result<Solution, SolverError> {
    let op = SparseOperator::<T>::new(model, a.row_scaling)?;
    alm::solve::<T, _>(&op, &a.opts, writer)
}

#[cfg(feature = "gpu")]
fn run_gpu(a: &Args, model: &model::Model, writer: &mut RunWriter) -> Result<Solution, SolverError> {
    let dev = solver::gpu::Device::new(0)?;
    eprintln!("gpu: {} (sync after every kernel: {})", dev.name, dev.sync_each);
    if a.f32 {
        let op = solver::gpu::GpuOperator::<f32>::new(model, a.row_scaling, dev)?;
        alm::solve::<f32, _>(&op, &a.opts, writer)
    } else {
        let op = solver::gpu::GpuOperator::<f64>::new(model, a.row_scaling, dev)?;
        alm::solve::<f64, _>(&op, &a.opts, writer)
    }
}

#[cfg(not(feature = "gpu"))]
fn run_gpu(_: &Args, _: &model::Model, _: &mut RunWriter) -> Result<Solution, SolverError> {
    Err(SolverError::Options("this binary was built without --features gpu".into()))
}

fn run_green(a: &Args, dir: &std::path::Path, m_file: usize, writer: &mut RunWriter) -> Result<Solution, SolverError> {
    let data = solver::green::GreenData::load(dir)?;
    let mut g = solver::green::GreenOp::new(data)?;
    g.threads = a.threads.max(1);
    let op = solver::green_op::GreenSdp::new(g, a.row_scaling, 1600)?;
    let m = solver::operator::SdpOperator::<f64>::layout(&op).m;
    if m != m_file {
        return Err(SolverError::Options(format!("Green operator has m = {m}, the SDPA file m = {m_file}")));
    }
    alm::solve::<f64, _>(&op, &a.opts, writer)
}

fn main() -> ExitCode {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    let a = match parse_args(&raw) {
        Ok(a) => a,
        Err(e) => {
            eprintln!("{e}\n{USAGE}");
            return ExitCode::from(64);
        }
    };
    tracing_subscriber::fmt()
        .with_env_filter(EnvFilter::from_env("SOLVER_LOG"))
        .with_writer(std::io::stderr)
        .init();
    match main_inner(a) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::from(2)
        }
    }
}

fn main_inner(mut a: Args) -> Result<bool, SolverError> {
    let meta = meta::read(&a.meta, &a.sdpa)?;
    a.opts.sense = meta.sense;
    let problem = sdpa::read(&a.sdpa)?;
    let nu = meta.identity_direction_index as usize - 1;
    let c_nu = *problem
        .c
        .get(nu)
        .ok_or_else(|| SolverError::Meta(format!("identity_direction_index {} exceeds m = {}", nu + 1, problem.m)))?;
    a.opts.identity = Some(alm::Identity { index: nu, c_nu });
    if let Some(p) = &a.warm_y {
        a.opts.warm_y = Some(solver::dualio::read_dual(p)?);
    }
    let model = model::build(&problem, a.complex);
    let prec = if a.f32 { "f32" } else { "f64" };
    let name = meta
        .name
        .clone()
        .unwrap_or_else(|| a.sdpa.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default());
    let dir = a.out.clone().unwrap_or_else(|| {
        PathBuf::from(format!(
            "runs/{}-cpu-{name}-solver-rs-{prec}{}",
            utc_stamp(),
            if a.complex { "-cplx" } else { "" }
        ))
    });
    std::fs::create_dir_all(&dir).map_err(|e| SolverError::io(&dir, e))?;
    let meta_path = dir.join("certifier-meta.json");
    std::fs::write(&meta_path, meta::certifier_json(&meta)).map_err(|e| SolverError::io(&meta_path, e))?;
    let cert = a.certifier.as_ref().map(|exe| {
        (Certifier { exe: exe.clone(), sdpa: a.sdpa.clone(), meta: meta_path.clone() }, a.every.unwrap_or(1))
    });
    let mut writer = RunWriter::new(&dir, cert, a.opts.deterministic)?;
    writer.factor_every = a.save_v_every;
    let config = json!({
        "instance": name,
        "sdpa": a.sdpa.file_name().map(|s| s.to_string_lossy().into_owned()),
        "sdpa_sha256": meta.sdpa_sha256,
        "precision": prec,
        "complex_native": a.complex,
        "row_scaling": a.row_scaling,
        "blocks": model.conversions,
        "layout": model.layout,
        "tol": a.opts.tol,
        "max_outer": a.opts.max_outer,
        "max_inner": a.opts.max_inner,
        "lbfgs_mem": a.opts.lbfgs_mem,
        "rho0": a.opts.rho0,
        "rank_factor": a.opts.rank_factor,
        "rank_steps": a.opts.rank_steps,
        "warm_y": a.warm_y.as_ref().map(|p| p.display().to_string()),
        "warm_y_sha256": a.warm_y.as_ref().map(|p| meta::file_sha256(p)).transpose()?,
        "target_bound": a.opts.target_bound,
        "patience": a.opts.patience,
        "safe_multipliers": a.opts.safe_multipliers,
        "trace_inner": a.opts.trace_inner,
        "diverge_stop": a.opts.diverge_stop,
        "fit_init_scale": a.opts.fit_init_scale,
        "adaptive_inner": a.opts.adaptive_inner,
        "inner_tol_rho": a.opts.inner_tol_rho,
        "precgd": a.opts.precgd,
        "precgd_eta": a.opts.precgd_eta,
        "seed": a.opts.seed,
        "deterministic": a.opts.deterministic,
        "sense": a.opts.sense,
        "expected": meta.expected,
        "solver": format!("solver-rs {}", env!("CARGO_PKG_VERSION")),
        "operator": if a.green.is_some() { "green-matrix-free" } else if a.gpu { "sdpa-gpu" } else { "sdpa-sparse" },
        "green_dir": a.green.as_ref().map(|p| p.display().to_string()),
        "threads": a.threads,
        "save_v_every": a.save_v_every,
    });
    let cpath = dir.join("config.json");
    std::fs::write(&cpath, format!("{config:#}\n")).map_err(|e| SolverError::io(&cpath, e))?;

    let sol = if let Some(gdir) = a.green.clone() {
        run_green(&a, &gdir, problem.m, &mut writer)?
    } else if a.gpu {
        run_gpu(&a, &model, &mut writer)?
    } else if a.f32 {
        run::<f32>(&a, &model, &mut writer)?
    } else {
        run::<f64>(&a, &model, &mut writer)?
    };
    let final_cert = match writer.cert_records.last() {
        Some(c) if c.iter == sol.last.iter => Some(c.clone()),
        _ => writer.certify(sol.last.iter, &sol.y)?,
    };
    // Certify the iterate with the best predicted bound too.
    if let Some(b) = &sol.best {
        if !writer.cert_records.iter().any(|c| c.iter == b.iter) {
            writer.certify(b.iter, &b.y)?;
        }
        std::fs::write(dir.join("y_best_predicted.txt"), solver::certify::format_dual(&b.y))
            .map_err(|e| SolverError::io(dir.join("y_best_predicted.txt"), e))?;
    }
    let best = writer
        .cert_records
        .iter()
        .filter_map(|c| c.certified_bound.map(|b| (c.iter, b.get())))
        .reduce(|x, y| {
            let better = if a.opts.sense.scale > 0.0 { y.1 < x.1 } else { y.1 > x.1 };
            if better { y } else { x }
        });
    let v_sha = solver::dualio::write_factor(&dir.join("v_final.npy"), &sol.v, sol.last.iter)?;
    let summary = json!({
        "status": sol.status,
        "outer_iters": sol.last.iter,
        "primal_obj": sol.last.primal_obj,
        "dual_obj": sol.last.dual_obj,
        "raw_physical_bound": sol.last.raw_physical_bound,
        "pinf": sol.last.pinf,
        "dinf": sol.last.dinf,
        "gap": sol.last.gap,
        "rank": sol.last.rank,
        "final_certificate": final_cert,
        "v_final_npy_sha256": v_sha,
        "best_predicted": sol.best.as_ref().map(|b| json!({"iter": b.iter, "predicted_certified": b.predicted})),
        "best_certified": best.map(|(i, b)| json!({"iter": i, "certified_bound": b})),
        "expected": meta.expected,
    });
    let spath = dir.join("summary.json");
    std::fs::write(&spath, format!("{summary:#}\n")).map_err(|e| SolverError::io(&spath, e))?;
    std::fs::write(dir.join("y_final.txt"), solver::certify::format_dual(&sol.y))
        .map_err(|e| SolverError::io(dir.join("y_final.txt"), e))?;
    println!("{}", dir.display());
    Ok(matches!(sol.status, alm::Status::Converged | alm::Status::TargetReached))
}
