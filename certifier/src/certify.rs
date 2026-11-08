//! Certification of one dual vector against one SDPA instance.

use std::path::{Path, PathBuf};

use num_rational::BigRational;
use num_traits::{Signed, Zero};
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};

use crate::assemble::assemble;
use crate::bound::{BlockBound, lambda_min_lower};
use crate::error::CertError;
use crate::exact::{json_down, json_up, rat, round_down, round_up};
use crate::inputs::{Direction, RowNuRole, parse_dual, parse_meta};
use crate::sdpa::{Block, BlockIdx, BlockKind, Instance, VarIdx, parse};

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
    ("src/sparse_input.rs", include_str!("sparse_input.rs")),
    ("src/sparse_bound.rs", include_str!("sparse_bound.rs")),
    ("src/sparse_certify.rs", include_str!("sparse_certify.rs")),
    ("src/dd_ldl.rs", include_str!("dd_ldl.rs")),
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

/// Options for the file mode.
#[derive(Clone, Debug, Default)]
pub struct FileOptions {
    /// Dual vector z proving that c_nu bounds tr(F_nu X) over the instance
    /// without row nu (README.md, "Trace bound").
    pub trace_dual: Option<PathBuf>,
}

pub fn certify(sdpa: &Path, meta: &Path, y: &Path) -> Outcome {
    certify_with(sdpa, meta, y, &FileOptions::default())
}

pub fn certify_with(sdpa: &Path, meta: &Path, y: &Path, opts: &FileOptions) -> Outcome {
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
        "r_dependence",
    ] {
        rep.insert(k.into(), Value::Null);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        crate::exact::check_fp_env().and_then(|()| run(sdpa, meta, y, opts, &mut rep))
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
    opts: &FileOptions,
    rep: &mut Map<String, Value>,
) -> Result<CertifiedObjective, CertError> {
    let sdpa_bytes = read(sdpa, "sdpa file")?;
    let meta_bytes = read(meta, "metadata file")?;
    let y_bytes = read(ypath, "dual vector file")?;
    let z_bytes = match &opts.trace_dual {
        Some(p) => Some(read(p, "trace dual file")?),
        None => None,
    };
    let sdpa_sha = sha256_hex(&sdpa_bytes);
    let mut inputs = json!({
        "sdpa_sha256": sdpa_sha,
        "meta_sha256": sha256_hex(&meta_bytes),
        "y_sha256": sha256_hex(&y_bytes),
    });
    if let (Some(b), Value::Object(o)) = (&z_bytes, &mut inputs) {
        o.insert("trace_dual_sha256".into(), json!(sha256_hex(b)));
    }
    rep.insert("inputs".into(), inputs);

    let meta = parse_meta(&meta_bytes)?;
    let role = match (meta.identity_direction_role, z_bytes.is_some()) {
        (Some(RowNuRole::Constraint), true) => {
            return Err(CertError::Meta(
                "identity_direction_role is \"constraint\", so row nu has no trace bound to prove; \
                 drop --trace-dual"
                    .into(),
            ));
        }
        (Some(r), _) => Some(r),
        (None, true) => Some(RowNuRole::TraceBound),
        (None, false) => None,
    };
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
    rep.insert("raw_objective".into(), json_up(&raw.0)?);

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
            "objective_increase": json_up(&(&c_nu * &t_exact))?,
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
    rep.insert("certified_objective".into(), json_up(cert.exact())?);

    let nu_term = &c_nu * rat(y_nu_new)?;
    let trace = match &z_bytes {
        Some(b) => {
            let z = parse_dual(opts.trace_dual.as_deref().unwrap_or(ypath), b)?;
            Some(prove_trace_bound(&inst, nu, &c_nu, &z, y_nu_new)?)
        }
        None => None,
    };
    rep.insert("r_dependence".into(), r_dependence(role, &nu_term, trace)?);

    let phys = &meta.scale * cert.exact() + &meta.offset;
    let dir = meta.direction();
    let phys_json = match dir {
        Direction::Upper => json_up(&phys)?,
        Direction::Lower => json_down(&phys)?,
    };
    rep.insert("certified_physical_bound".into(), phys_json);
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

/// The `r_dependence` report: how the certified objective depends on row nu.
/// `nu_term` is c_nu y'_nu. The bound is R-free when row nu is a constraint
/// of the instance or when the term is zero.
pub(crate) fn r_dependence(
    role: Option<RowNuRole>,
    nu_term: &BigRational,
    trace: Option<Value>,
) -> Result<Value, CertError> {
    let zero = nu_term.is_zero();
    let r_free = role == Some(RowNuRole::Constraint) || zero;
    let verified = trace.is_some();
    let note = match (role, zero, verified) {
        (Some(RowNuRole::Constraint), _, _) => {
            "row nu is a constraint of the instance (metadata), so no trace bound R enters"
        }
        (_, true, _) => "c_nu * y_nu = 0, so the bound does not depend on c_nu",
        (_, false, true) => {
            "the bound holds for the instance without row nu: the trace dual proves \
             tr(F_nu X) <= r_proven <= c_nu there"
        }
        (Some(RowNuRole::TraceBound), false, false) => {
            "the bound holds for the instance without row nu only if c_nu bounds tr(F_nu X) \
             there; --trace-dual proves it"
        }
        (None, false, false) => {
            "c_nu * y_nu != 0. If row nu is a redundant trace bound, the bound holds without \
             row nu only if c_nu bounds tr(F_nu X) there (--trace-dual proves it). If row nu \
             is a constraint of the problem, set identity_direction_role to \"constraint\""
        }
    };
    Ok(json!({
        "row_nu_role": role.map_or("undeclared", RowNuRole::as_str),
        "c_nu_y_nu": json_up(nu_term)?,
        "r_free": r_free,
        "trace_bound": trace.unwrap_or_else(|| json!({"status": "not checked"})),
        "note": note,
    }))
}

/// The instance with the diagonal positions that only row nu touches
/// removed: positions where F_nu is positive and every other F_i, F_0
/// included, is zero. Those positions hold the slack of row nu itself.
/// Returns the reduced instance and the number of positions removed.
fn without_row_nu_slacks(inst: &Instance, nu: VarIdx) -> (Instance, usize) {
    let mut removed = 0;
    let mut blocks = Vec::with_capacity(inst.blocks.len());
    for b in &inst.blocks {
        match b.kind {
            BlockKind::Matrix => blocks.push(Block {
                size: b.size,
                kind: b.kind,
                entries: b.entries.clone(),
            }),
            BlockKind::Diagonal => {
                let mut nu_pos = vec![false; b.size];
                let mut other = vec![false; b.size];
                for e in &b.entries {
                    if e.mat == nu.mat() {
                        nu_pos[e.row] = e.val > 0.0;
                    } else if e.val != 0.0 {
                        other[e.row] = true;
                    }
                }
                let mut index = vec![usize::MAX; b.size];
                let mut kept = 0;
                for p in 0..b.size {
                    if nu_pos[p] && !other[p] {
                        removed += 1;
                    } else {
                        index[p] = kept;
                        kept += 1;
                    }
                }
                if kept == 0 {
                    continue;
                }
                let entries = b
                    .entries
                    .iter()
                    .filter(|e| index[e.row] != usize::MAX)
                    .map(|e| crate::sdpa::Entry {
                        row: index[e.row],
                        col: index[e.col],
                        ..*e
                    })
                    .collect();
                blocks.push(Block {
                    size: kept,
                    kind: b.kind,
                    entries,
                });
            }
        }
    }
    (
        Instance {
            m: inst.m,
            c: inst.c.clone(),
            blocks,
        },
        removed,
    )
}

/// Proves that c_nu bounds tr(F_nu X) for every X >= 0 with
/// tr(F_i X) = c_i for all i other than 0 and nu (README.md, "Trace
/// bound"). On the reduced instance, with G = sum_{i != nu} z_i F_i - F_nu,
/// it proves lambda_min(G_k) >= l_k and lambda_min(F_nu,k) >= d_k > 0 on
/// every block. Then sum z_i F_i >= (1 - rho) F_nu with
/// rho = max_k max(0, -l_k / d_k), so tr(F_nu X) <= c^T z / (1 - rho).
fn prove_trace_bound(
    inst: &Instance,
    nu: VarIdx,
    c_nu: &BigRational,
    z: &[f64],
    y_nu_new: f64,
) -> Result<Value, CertError> {
    let m = inst.m;
    if z.len() != m {
        return Err(CertError::Dual(format!(
            "trace dual has {} entries, m is {m}",
            z.len()
        )));
    }
    if z[nu.zero_based()] != 0.0 {
        return Err(CertError::Dual(format!(
            "trace dual entry nu = {} must be 0",
            z[nu.zero_based()]
        )));
    }
    let (red, removed) = without_row_nu_slacks(inst, nu);
    let mut coef = Vec::with_capacity(m + 1);
    coef.push(0.0);
    coef.extend_from_slice(z);
    coef[nu.mat().0] = -1.0;
    let g = bound_all(&red, &coef)?;
    let mut e_nu = vec![0.0f64; m + 1];
    e_nu[nu.mat().0] = 1.0;
    let dirs = bound_all(&red, &e_nu)?;

    let mut rho = BigRational::zero();
    let mut blocks = Vec::with_capacity(red.blocks.len());
    for (k, ((gk, dk), b)) in g
        .blocks
        .iter()
        .zip(&dirs.blocks)
        .zip(&red.blocks)
        .enumerate()
    {
        if dk.lower.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
            return Err(CertError::TraceBound(format!(
                "lambda_min(F_nu) on reduced block {} has proven lower bound {}, not > 0",
                k + 1,
                dk.lower
            )));
        }
        if gk.lower < 0.0 {
            let r = -rat(gk.lower)? / rat(dk.lower)?;
            if r > rho {
                rho = r;
            }
        }
        blocks.push(json!({
            "size": b.signed_size(),
            "lambda_min_lower_bound": gk.lower,
            "d_lower_bound": dk.lower,
        }));
    }
    let one = BigRational::from_integer(1.into());
    if rho >= one {
        return Err(CertError::TraceBound(format!(
            "sum z_i F_i - F_nu has a proven lambda_min of only -{} times lambda_min(F_nu)",
            round_up(&rho)?
        )));
    }
    let mut c_z = BigRational::zero();
    for (i, (ci, &zi)) in inst.c.iter().zip(z).enumerate() {
        if i != nu.zero_based() {
            c_z += ci * rat(zi)?;
        }
    }
    let r_proven = &c_z / (&one - &rho);
    if &r_proven > c_nu {
        return Err(CertError::TraceBound(format!(
            "the trace dual proves tr(F_nu X) <= {}, above c_nu = {}",
            round_up(&r_proven)?,
            round_down(c_nu)?
        )));
    }
    if y_nu_new < 0.0 {
        return Err(CertError::TraceBound(format!(
            "y_nu' = {y_nu_new} < 0, so the bound without row nu is not c^T y'"
        )));
    }
    Ok(json!({
        "status": "verified",
        "r_proven": json_up(&r_proven)?,
        "c_t_z": json_up(&c_z)?,
        "rho": json_up(&rho)?,
        "row_nu_slack_positions_removed": removed,
        "blocks": blocks,
    }))
}

#[cfg(test)]
mod tests {
    use super::SOURCES;

    #[test]
    fn source_hash_covers_every_source_file() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let mut on_disk: Vec<String> = std::fs::read_dir(&dir)
            .into_iter()
            .flatten()
            .flatten()
            .filter_map(|e| e.file_name().into_string().ok())
            .filter(|n| n.ends_with(".rs"))
            .map(|n| format!("src/{n}"))
            .collect();
        on_disk.sort();
        let mut hashed: Vec<String> = SOURCES
            .iter()
            .map(|(n, _)| n.to_string())
            .filter(|n| n.starts_with("src/"))
            .collect();
        hashed.sort();
        assert_eq!(on_disk, hashed);
    }
}
