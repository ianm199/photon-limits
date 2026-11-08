//! Certification of one dual vector against a dense LDOS instance given by a
//! spec and a Green's matrix, without an SDPA file. The steps and the
//! margin policy are the file mode's (certify.rs); only the matrices are
//! assembled in native complex Hermitian form.

use std::path::Path;

use faer::c64;
use num_rational::BigRational;
use num_traits::{Signed, Zero};
use serde_json::{Map, Value, json};

use crate::certify::{
    CertifiedObjective, Outcome, RIGOR, r_dependence, read, sha256_hex, source_sha256,
};
use crate::dense_assemble::Coefs;
use crate::dense_bound::{
    Ctx, DenseBound, EIG_MAX, lambda_min_lower, lower_at_fixed_shift, peak_rss_gb,
};
use crate::dense_input::{parse_spec, read_green};
use crate::error::CertError;
use crate::exact::{json_down, json_up, rat, round_down, round_up};
use crate::inputs::{Direction, RowNuRole, parse_dual};

#[derive(Clone, Copy, Debug)]
pub struct DenseOptions {
    /// Worker threads for assembly, factorization and residual.
    pub threads: usize,
    /// Complex dimension above which lambda_min is estimated by inverse
    /// iteration instead of a dense eigensolver.
    pub eig_max: usize,
    /// Progress and timing on stderr.
    pub verbose: bool,
    pub margin: Margin,
}

/// The margin the corrected point must clear before the direct re-check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Margin {
    /// The file mode's: boost (8 slack + 2^-30 max|F|).
    File,
    /// boost (4 slack + 2^-52 max|F|). The direct re-check still has to pass,
    /// so a margin that is too small is retried with boost 16, 256, 4096.
    Tight,
}

impl Margin {
    pub fn as_str(self) -> &'static str {
        match self {
            Margin::File => "file",
            Margin::Tight => "tight",
        }
    }
}

impl Default for DenseOptions {
    fn default() -> Self {
        Self {
            threads: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            eig_max: EIG_MAX,
            verbose: false,
            margin: Margin::File,
        }
    }
}

fn f(x: f64) -> Value {
    json!(x)
}

/// Where the proof's slack went: estimate - lower = gap + assembly +
/// shift_rounding + residual_computed + residual_rounding, up to rounding.
fn parts_json(b: &DenseBound) -> Value {
    let p = &b.parts;
    json!({
        "shift": p.shift,
        "gap": b.estimate - p.shift,
        "assembly": p.assembly,
        "shift_rounding": p.shift_rounding,
        "residual_computed": p.residual_computed,
        "residual_rounding": p.residual_rounding,
    })
}

/// The margin the corrected point must clear: the file mode's
/// boost (8 slack + 2^-30 scale), or the tight one.
fn tau(b: &DenseBound, boost: f64, margin: Margin) -> f64 {
    match margin {
        Margin::File => boost * (8.0 * b.slack.max(0.0) + b.scale * (2.0f64).powi(-30)),
        Margin::Tight => boost * (4.0 * b.slack.max(0.0) + b.scale * (2.0f64).powi(-52)),
    }
}

pub fn certify_dense(spec: &Path, g: &Path, y: &Path, opts: &DenseOptions) -> Outcome {
    faer::set_global_parallelism(faer::Par::Seq);
    let mut rep = Map::new();
    rep.insert(
        "certifier".into(),
        json!({
            "name": "certify",
            "version": env!("CARGO_PKG_VERSION"),
            "source_sha256": source_sha256(),
        }),
    );
    rep.insert("mode".into(), json!("dense-ldos"));
    for k in [
        "certified_objective",
        "certified_physical_bound",
        "physical_bound_direction",
        "correction",
        "r_dependence",
    ] {
        rep.insert(k.into(), Value::Null);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        crate::exact::check_fp_env().and_then(|()| run(spec, g, y, opts, &mut rep))
    }));
    let (status, certified) = match result {
        Ok(Ok(c)) => ("certified".to_owned(), Some(c)),
        Ok(Err(e)) => (format!("refused: {e}"), None),
        Err(_) => ("refused: internal panic".to_owned(), None),
    };
    if certified.is_none() {
        for k in [
            "certified_objective",
            "certified_physical_bound",
            "physical_bound_direction",
            "r_dependence",
        ] {
            rep.insert(k.into(), Value::Null);
        }
    }
    rep.insert("status".into(), Value::String(status));
    Outcome {
        json: Value::Object(rep),
        certified,
    }
}

fn run(
    spec_path: &Path,
    g_path: &Path,
    ypath: &Path,
    opts: &DenseOptions,
    rep: &mut Map<String, Value>,
) -> Result<CertifiedObjective, CertError> {
    let t0 = std::time::Instant::now();
    let spec_bytes = read(spec_path, "spec file")?;
    let y_bytes = read(ypath, "dual vector file")?;
    let spec = parse_spec(&spec_bytes)?;
    let (green, g_sha) = read_green(g_path, spec.n_px)?;
    rep.insert(
        "inputs".into(),
        json!({
            "spec_sha256": sha256_hex(&spec_bytes),
            "g_sha256": g_sha,
            "y_sha256": sha256_hex(&y_bytes),
        }),
    );
    rep.insert(
        "sense".into(),
        json!({"scale": spec.scale_text, "offset": spec.offset_text}),
    );
    if spec.g_sha256 != g_sha {
        return Err(CertError::HashMismatch {
            expected: spec.g_sha256.clone(),
            actual: g_sha,
        });
    }
    let n_px = spec.n_px;
    let m = spec.m();
    let n = n_px + 1;
    rep.insert("m".into(), json!(m));
    rep.insert("n_px".into(), json!(n_px));
    rep.insert("block_sizes".into(), json!([2 * n_px + 1]));
    rep.insert("complex_size".into(), json!(n));

    let y = parse_dual(ypath, &y_bytes)?;
    if y.len() != m {
        return Err(CertError::Dual(format!(
            "dual vector has {} entries, m is {m}",
            y.len()
        )));
    }
    rep.insert("identity_direction_index".into(), json!(m));
    let c_nu = rat(spec.kappa)?;
    rep.insert("c_nu".into(), f(round_up(&c_nu)?));
    if c_nu.is_negative() {
        return Err(CertError::IdentityClaim(format!(
            "c_nu = kappa = {} < 0: raising y_nu lowers c^T y without bound, so the instance is unbounded or the claim is wrong",
            spec.kappa
        )));
    }
    let y_nu = y[m - 1];
    let raw = &c_nu * rat(y_nu)?;
    rep.insert("raw_objective".into(), json_up(&raw)?);

    let ctx = Ctx {
        spec: &spec,
        g: &green,
        threads: opts.threads.max(1),
        eig_max: opts.eig_max,
        verbose: opts.verbose,
        t0,
    };
    ctx.log(&format!("read inputs: n_px = {n_px}, complex size {n}"));
    let mut buf: Vec<c64> = Vec::new();
    buf.try_reserve_exact(n * n)
        .map_err(|_| CertError::Numerical("cannot allocate the work matrix".into()))?;
    buf.resize(n * n, c64::new(0.0, 0.0));
    ctx.log("allocated work matrix");

    // d: verify the identity-direction claim.
    let mut e_nu = vec![0.0f64; m + 1];
    e_nu[m] = 1.0;
    let dir = lambda_min_lower(&ctx, &Coefs::new(&spec, &e_nu)?, &mut buf)?;
    ctx.log(&format!(
        "F_nu: lambda_min estimate {:.6e}, proven >= {:.6e}",
        dir.estimate, dir.lower
    ));
    if dir.lower.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        rep.insert("d".into(), f(dir.lower));
        return Err(CertError::IdentityClaim(format!(
            "lambda_min(F_nu) on block 1 has proven lower bound {} (estimate {}), not > 0",
            dir.lower, dir.estimate
        )));
    }
    rep.insert("d".into(), f(dir.lower));

    // F(y) = sum y_i F_i - F_0.
    let mut coef = Vec::with_capacity(m + 1);
    coef.push(-1.0);
    coef.extend_from_slice(&y);
    let fy = lambda_min_lower(&ctx, &Coefs::new(&spec, &coef)?, &mut buf)?;
    ctx.log(&format!(
        "F(y): lambda_min estimate {:.6e}, proven >= {:.6e}",
        fy.estimate, fy.lower
    ));
    rep.insert("lambda_min_estimate".into(), f(fy.estimate));
    rep.insert("lambda_min_lower_bound".into(), f(fy.lower));
    let delta = if fy.lower >= 0.0 {
        BigRational::zero()
    } else {
        -rat(fy.lower)?
    };
    rep.insert("delta".into(), f(round_up(&delta)?));

    let mut block = json!({
        "block": 1,
        "size": 2 * n_px + 1,
        "complex_size": n,
        "method": fy.method,
        "lambda_min_estimate": fy.estimate,
        "lambda_min_lower_bound": fy.lower,
        "proof_slack": fy.slack,
        "d_lower_bound": dir.lower,
        "d_method": dir.method,
        "factorizations": fy.factorizations + dir.factorizations,
        "slack_parts": parts_json(&fy),
        "d_slack_parts": parts_json(&dir),
    });

    let mut t_exact = BigRational::zero();
    let mut y_nu_new = y_nu;
    let mut attempts = 0u32;
    let needs_correction = fy.lower < 0.0;
    if needs_correction {
        let mut done = false;
        for attempt in 0..4u32 {
            attempts = attempt + 1;
            let boost = (16.0f64).powi(attempt as i32);
            let t_need = (rat(tau(&fy, boost, opts.margin))? - rat(fy.lower)?) / rat(dir.lower)?;
            y_nu_new = round_up(&(rat(y_nu)? + &t_need))?;
            t_exact = rat(y_nu_new)? - rat(y_nu)?;
            if t_exact < t_need {
                return Err(CertError::Verification(
                    "rounded correction below requirement".into(),
                ));
            }
            // Weyl: lambda_min(F(y) + t F_nu) >= lower + t d, exactly.
            let weyl = rat(fy.lower)? + &t_exact * rat(dir.lower)?;
            if weyl.is_negative() {
                return Err(CertError::Verification(
                    "Weyl bound negative on block 1".into(),
                ));
            }
            // Independent direct check of F(y') at the rounded point.
            let mut coef2 = coef.clone();
            coef2[m] = y_nu_new;
            let co2 = Coefs::new(&spec, &coef2)?;
            let fy2 = if n <= ctx.eig_max {
                Some(lambda_min_lower(&ctx, &co2, &mut buf)?)
            } else {
                let s = round_down(&weyl)? / 2.0;
                lower_at_fixed_shift(&ctx, &co2, s, &mut buf)?
            };
            ctx.log(&format!(
                "F(y') attempt {attempts}: proven >= {:?}",
                fy2.as_ref().map(|b| b.lower)
            ));
            if let Some(b2) = fy2
                && b2.lower >= 0.0
            {
                if let Value::Object(o) = &mut block {
                    o.insert("corrected_lambda_min_lower_bound".into(), f(b2.lower));
                    o.insert("corrected_method".into(), json!(b2.method));
                    o.insert("corrected_weyl_lower_bound".into(), f(round_down(&weyl)?));
                }
                done = true;
                break;
            }
        }
        if !done {
            return Err(CertError::Verification(
                "direct check of the corrected F(y') failed after 4 margin increases".into(),
            ));
        }
    }
    rep.insert("blocks".into(), Value::Array(vec![block]));
    rep.insert(
        "correction".into(),
        json!({
            "applied": needs_correction,
            "attempts": attempts,
            "t": round_up(&t_exact)?,
            "y_nu_raw": y_nu,
            "y_nu_corrected": y_nu_new,
            "margin": opts.margin.as_str(),
            "objective_increase": json_up(&(&c_nu * &t_exact))?,
        }),
    );

    let cert = CertifiedObjective::proven(&raw + &c_nu * &t_exact);
    if *cert.exact() < raw {
        return Err(CertError::Verification(
            "certified objective below raw objective".into(),
        ));
    }
    rep.insert("certified_objective".into(), json_up(cert.exact())?);
    // Row nu is the normalization of the instance (README.md, dense-ldos), so
    // no trace bound enters.
    rep.insert(
        "r_dependence".into(),
        r_dependence(Some(RowNuRole::Constraint), &(&c_nu * rat(y_nu_new)?), None)?,
    );
    let phys = &spec.scale * cert.exact() + &spec.offset;
    let dirn = spec.direction();
    let phys_json = match dirn {
        Direction::Upper => json_up(&phys)?,
        Direction::Lower => json_down(&phys)?,
    };
    rep.insert("certified_physical_bound".into(), phys_json);
    rep.insert("physical_bound_direction".into(), json!(dirn.as_str()));
    rep.insert(
        "method".into(),
        json!(
            "dense-ldos: F(y) assembled as a complex Hermitian matrix from G; lambda_min lower bounds \
             from Cholesky witnesses with recomputed residuals; correction y' = y + t e_nu with t from \
             Weyl's inequality; F(y') re-verified directly"
        ),
    );
    rep.insert("rigor".into(), json!(RIGOR));
    ctx.log(&format!("done; peak rss {:.1} GB", peak_rss_gb()));
    Ok(cert)
}
