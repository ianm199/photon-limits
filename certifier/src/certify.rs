//! Certification of one dual vector against one SDPA instance.

use std::path::Path;

use num_rational::BigRational;
use num_traits::{Signed, Zero};
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};

use crate::assemble::assemble;
use crate::bound::{BlockBound, lambda_min_lower};
use crate::error::CertError;
use crate::exact::{rat, round_down, round_up};
use crate::inputs::{Direction, parse_dual, parse_meta};
use crate::sdpa::{BlockIdx, Instance, VarIdx, parse};

/// c^T y for the dual vector exactly as read.
#[derive(Clone, Debug)]
pub struct RawObjective(pub BigRational);

/// c^T y' for a y' proven feasible. Only `certify` and `certify_dense`
/// construct it.
#[derive(Clone, Debug)]
pub struct CertifiedObjective {
    exact: BigRational,
}

impl CertifiedObjective {
    /// For the dense mode, which proves feasibility of y' by the same argument.
    pub(crate) fn proven(exact: BigRational) -> Self {
        Self { exact }
    }
    pub fn exact(&self) -> &BigRational {
        &self.exact
    }
    /// Smallest binary64 number >= the exact value.
    pub fn rounded_up(&self) -> Result<f64, CertError> {
        round_up(&self.exact)
    }
}

pub struct Outcome {
    pub json: Value,
    pub certified: Option<CertifiedObjective>,
}

impl Outcome {
    pub fn is_certified(&self) -> bool {
        self.certified.is_some()
    }
    pub fn status(&self) -> &str {
        self.json
            .get("status")
            .and_then(Value::as_str)
            .unwrap_or("")
    }
}

const SOURCES: &[(&str, &str)] = &[
    ("Cargo.toml", include_str!("../Cargo.toml")),
    ("Cargo.lock", include_str!("../Cargo.lock")),
    ("src/lib.rs", include_str!("lib.rs")),
    ("src/main.rs", include_str!("main.rs")),
    ("src/error.rs", include_str!("error.rs")),
    ("src/exact.rs", include_str!("exact.rs")),
    ("src/sdpa.rs", include_str!("sdpa.rs")),
    ("src/inputs.rs", include_str!("inputs.rs")),
    ("src/assemble.rs", include_str!("assemble.rs")),
    ("src/bound.rs", include_str!("bound.rs")),
    ("src/certify.rs", include_str!("certify.rs")),
    ("src/sandwich.rs", include_str!("sandwich.rs")),
    ("src/par.rs", include_str!("par.rs")),
    ("src/dense_input.rs", include_str!("dense_input.rs")),
    ("src/dense_assemble.rs", include_str!("dense_assemble.rs")),
    ("src/dense_bound.rs", include_str!("dense_bound.rs")),
    ("src/dense_certify.rs", include_str!("dense_certify.rs")),
];

/// sha256 over the certifier's own source files and lockfile.
pub fn source_sha256() -> String {
    let mut h = Sha256::new();
    for (name, body) in SOURCES {
        h.update(name.as_bytes());
        h.update([0u8]);
        h.update(body.as_bytes());
        h.update([0u8]);
    }
    hex(&h.finalize())
}

pub(crate) fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

pub(crate) fn sha256_hex(b: &[u8]) -> String {
    hex(&Sha256::digest(b))
}

pub(crate) fn read(path: &Path, what: &'static str) -> Result<Vec<u8>, CertError> {
    std::fs::read(path).map_err(|e| CertError::Io {
        what,
        msg: e.kind().to_string(),
    })
}

fn f(x: f64) -> Value {
    json!(x)
}

/// Margin policy for the corrected point, per block: the corrected smallest
/// eigenvalue must clear tau_k = boost * (8 * slack_k + 2^-30 * scale_k), so
/// that the direct re-check of F(y') succeeds despite its own slack.
fn tau(b: &BlockBound, boost: f64) -> f64 {
    boost * (8.0 * b.slack.max(0.0) + b.scale * (2.0f64).powi(-30))
}

pub const RIGOR: &str = "rigorous: IEEE 754 binary64 round-to-nearest; every bound is checked by an \
exact residual computation and exact rational arithmetic (see README.md, Guarantee)";

pub fn certify(sdpa: &Path, meta: &Path, y: &Path) -> Outcome {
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
    for k in [
        "certified_objective",
        "certified_physical_bound",
        "physical_bound_direction",
        "correction",
    ] {
        rep.insert(k.into(), Value::Null);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run(sdpa, meta, y, &mut rep)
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

struct Bounds {
    blocks: Vec<BlockBound>,
}

fn bound_all(inst: &Instance, coef: &[f64]) -> Result<Bounds, CertError> {
    let mut blocks = Vec::with_capacity(inst.blocks.len());
    for b in &inst.blocks {
        let a = assemble(b, coef)?;
        blocks.push(lambda_min_lower(&a)?);
    }
    Ok(Bounds { blocks })
}

fn run(
    sdpa: &Path,
    meta: &Path,
    ypath: &Path,
    rep: &mut Map<String, Value>,
) -> Result<CertifiedObjective, CertError> {
    let sdpa_bytes = read(sdpa, "sdpa file")?;
    let meta_bytes = read(meta, "metadata file")?;
    let y_bytes = read(ypath, "dual vector file")?;
    let sdpa_sha = sha256_hex(&sdpa_bytes);
    rep.insert(
        "inputs".into(),
        json!({
            "sdpa_sha256": sdpa_sha,
            "meta_sha256": sha256_hex(&meta_bytes),
            "y_sha256": sha256_hex(&y_bytes),
        }),
    );

    let meta = parse_meta(&meta_bytes)?;
    rep.insert(
        "sense".into(),
        json!({"scale": meta.scale_text, "offset": meta.offset_text}),
    );
    if meta.sdpa_sha256 != sdpa_sha {
        return Err(CertError::HashMismatch {
            expected: meta.sdpa_sha256.clone(),
            actual: sdpa_sha,
        });
    }

    let text = std::str::from_utf8(&sdpa_bytes)
        .map_err(|_| CertError::Sdpa("file is not UTF-8".into()))?;
    let inst = parse(text)?;
    let m = inst.m;
    rep.insert("m".into(), json!(m));
    rep.insert(
        "block_sizes".into(),
        json!(
            inst.blocks
                .iter()
                .map(|b| b.signed_size())
                .collect::<Vec<_>>()
        ),
    );

    let y = parse_dual(ypath, &y_bytes)?;
    if y.len() != m {
        return Err(CertError::Dual(format!(
            "dual vector has {} entries, m is {m}",
            y.len()
        )));
    }

    let nu = VarIdx::new(meta.identity_direction_index, m)?;
    rep.insert("identity_direction_index".into(), json!(nu.one_based()));
    let c_nu = inst.c[nu.zero_based()].clone();
    rep.insert("c_nu".into(), f(round_up(&c_nu)?));
    if c_nu.is_negative() {
        return Err(CertError::IdentityClaim(format!(
            "c_nu = {} < 0: raising y_nu lowers c^T y without bound, so the instance is unbounded or the claim is wrong",
            round_down(&c_nu)?
        )));
    }

    let mut raw = BigRational::zero();
    for (ci, &yi) in inst.c.iter().zip(&y) {
        raw += ci * rat(yi)?;
    }
    let raw = RawObjective(raw);
    rep.insert("raw_objective".into(), f(round_up(&raw.0)?));

    // d: verify the identity-direction claim on every block.
    let mut e_nu = vec![0.0f64; m + 1];
    e_nu[nu.mat().0] = 1.0;
    let dirs = bound_all(&inst, &e_nu)?;
    let mut d_min = f64::INFINITY;
    for (k, b) in dirs.blocks.iter().enumerate() {
        if b.lower.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            rep.insert("d".into(), f(b.lower));
            return Err(CertError::IdentityClaim(format!(
                "lambda_min(F_nu) on block {} has proven lower bound {} (estimate {}), not > 0",
                BlockIdx(k).0 + 1,
                b.lower,
                b.estimate
            )));
        }
        d_min = d_min.min(b.lower);
    }
    rep.insert("d".into(), f(d_min));

    // F(y) = sum y_i F_i - F_0.
    let mut coef = Vec::with_capacity(m + 1);
    coef.push(-1.0);
    coef.extend_from_slice(&y);
    let fy = bound_all(&inst, &coef)?;
    let est = fy
        .blocks
        .iter()
        .fold(f64::INFINITY, |a, b| a.min(b.estimate));
    let low = fy.blocks.iter().fold(f64::INFINITY, |a, b| a.min(b.lower));
    rep.insert("lambda_min_estimate".into(), f(est));
    rep.insert("lambda_min_lower_bound".into(), f(low));
    let delta = if low >= 0.0 {
        BigRational::zero()
    } else {
        -rat(low)?
    };
    rep.insert("delta".into(), f(round_up(&delta)?));

    let mut blocks_json: Vec<Value> = fy
        .blocks
        .iter()
        .zip(&dirs.blocks)
        .zip(&inst.blocks)
        .enumerate()
        .map(|(k, ((b, dk), blk))| {
            json!({
                "block": k + 1,
                "size": blk.signed_size(),
                "method": b.method.as_str(),
                "lambda_min_estimate": b.estimate,
                "lambda_min_lower_bound": b.lower,
                "proof_slack": b.slack,
                "d_lower_bound": dk.lower,
            })
        })
        .collect();

    let y_nu = y[nu.zero_based()];
    let mut t_exact = BigRational::zero();
    let mut y_nu_new = y_nu;
    let mut attempts = 0u32;
    let needs_correction = fy.blocks.iter().any(|b| b.lower < 0.0);
    if needs_correction {
        let mut done = false;
        for attempt in 0..4u32 {
            attempts = attempt + 1;
            let boost = (16.0f64).powi(attempt as i32);
            let mut t_need = BigRational::zero();
            for (b, dk) in fy.blocks.iter().zip(&dirs.blocks) {
                let need = (rat(tau(b, boost))? - rat(b.lower)?) / rat(dk.lower)?;
                if need > t_need {
                    t_need = need;
                }
            }
            y_nu_new = round_up(&(rat(y_nu)? + &t_need))?;
            t_exact = rat(y_nu_new)? - rat(y_nu)?;
            if t_exact < t_need {
                return Err(CertError::Verification(
                    "rounded correction below requirement".into(),
                ));
            }
            // Weyl: lambda_min(F(y) + t F_nu) >= lower_k + t d_k, exactly.
            for (k, (b, dk)) in fy.blocks.iter().zip(&dirs.blocks).enumerate() {
                let weyl = rat(b.lower)? + &t_exact * rat(dk.lower)?;
                if weyl.is_negative() {
                    return Err(CertError::Verification(format!(
                        "Weyl bound negative on block {}",
                        k + 1
                    )));
                }
            }
            // Independent direct check of F(y') at the rounded point.
            let mut y2 = y.clone();
            y2[nu.zero_based()] = y_nu_new;
            let mut coef2 = Vec::with_capacity(m + 1);
            coef2.push(-1.0);
            coef2.extend_from_slice(&y2);
            let fy2 = bound_all(&inst, &coef2)?;
            if fy2.blocks.iter().all(|b| b.lower >= 0.0) {
                for (k, b) in fy2.blocks.iter().enumerate() {
                    let weyl = rat(fy.blocks[k].lower)? + &t_exact * rat(dirs.blocks[k].lower)?;
                    if let Some(Value::Object(o)) = blocks_json.get_mut(k) {
                        o.insert("corrected_lambda_min_lower_bound".into(), f(b.lower));
                        o.insert("corrected_weyl_lower_bound".into(), f(round_down(&weyl)?));
                    }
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
    rep.insert("blocks".into(), Value::Array(blocks_json));
    rep.insert(
        "correction".into(),
        json!({
            "applied": needs_correction,
            "attempts": attempts,
            "t": round_up(&t_exact)?,
            "y_nu_raw": y_nu,
            "y_nu_corrected": y_nu_new,
            "objective_increase": round_up(&(&c_nu * &t_exact))?,
        }),
    );

    let cert = CertifiedObjective {
        exact: &raw.0 + &c_nu * &t_exact,
    };
    if cert.exact < raw.0 {
        return Err(CertError::Verification(
            "certified objective below raw objective".into(),
        ));
    }
    rep.insert("certified_objective".into(), f(cert.rounded_up()?));

    let phys = &meta.scale * cert.exact() + &meta.offset;
    let dir = meta.direction();
    let phys_f = match dir {
        Direction::Upper => round_up(&phys)?,
        Direction::Lower => round_down(&phys)?,
    };
    rep.insert("certified_physical_bound".into(), f(phys_f));
    rep.insert("physical_bound_direction".into(), json!(dir.as_str()));
    rep.insert(
        "method".into(),
        json!(
            "lambda_min lower bounds from Cholesky witnesses with recomputed residuals; \
               correction y' = y + t e_nu with t from Weyl's inequality; F(y') re-verified directly"
        ),
    );
    rep.insert("rigor".into(), json!(RIGOR));
    Ok(cert)
}
