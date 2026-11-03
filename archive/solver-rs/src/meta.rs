//! Instance metadata. Reads the builder's JSON (`sha256`) or the
//! certifier's (`sdpa_sha256`) and writes the certifier's form for a run.

use std::path::Path;

use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use crate::alm::Sense;
use crate::certify::hex;
use crate::error::SolverError;

#[derive(Clone, Debug, PartialEq)]
pub struct Meta {
    pub identity_direction_index: u64,
    pub sense: Sense,
    pub sdpa_sha256: String,
    pub expected: Option<f64>,
    pub name: Option<String>,
}

pub fn file_sha256(path: &Path) -> Result<String, SolverError> {
    let bytes = std::fs::read(path).map_err(|e| SolverError::io(path, e))?;
    Ok(hex(&Sha256::digest(&bytes)))
}

pub fn read(meta: &Path, sdpa: &Path) -> Result<Meta, SolverError> {
    let bytes = std::fs::read(meta).map_err(|e| SolverError::io(meta, e))?;
    let v: Value = serde_json::from_slice(&bytes).map_err(|e| SolverError::Meta(format!("invalid JSON: {e}")))?;
    let nu = v
        .get("identity_direction_index")
        .and_then(Value::as_u64)
        .filter(|&n| n >= 1)
        .ok_or_else(|| SolverError::Meta("identity_direction_index (1-based) is required".into()))?;
    let sense = v.get("sense").ok_or_else(|| SolverError::Meta("sense is required".into()))?;
    let num = |k: &str| -> Result<f64, SolverError> {
        let x = sense.get(k).ok_or_else(|| SolverError::Meta(format!("sense.{k} is required")))?;
        x.as_f64()
            .or_else(|| x.as_str().and_then(|s| s.trim().parse().ok()))
            .filter(|f: &f64| f.is_finite())
            .ok_or_else(|| SolverError::Meta(format!("sense.{k} is not a finite number")))
    };
    let actual = file_sha256(sdpa)?;
    let claimed = v.get("sdpa_sha256").or_else(|| v.get("sha256")).and_then(Value::as_str);
    if let Some(c) = claimed {
        if !c.eq_ignore_ascii_case(&actual) {
            return Err(SolverError::Meta(format!("metadata sha256 {c} does not match the file ({actual})")));
        }
    }
    Ok(Meta {
        identity_direction_index: nu,
        sense: Sense { scale: num("scale")?, offset: num("offset")? },
        sdpa_sha256: actual,
        expected: v.get("expected").and_then(|e| e.get("value")).and_then(Value::as_f64),
        name: v.get("name").and_then(Value::as_str).map(str::to_owned),
    })
}

/// The certifier's metadata form.
pub fn certifier_json(m: &Meta) -> String {
    let v = json!({
        "identity_direction_index": m.identity_direction_index,
        "sense": { "scale": m.sense.scale, "offset": m.sense.offset },
        "sdpa_sha256": m.sdpa_sha256,
    });
    format!("{v:#}\n")
}
