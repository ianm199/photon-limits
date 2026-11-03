//! Runs the independent certifier CLI on a dual vector.
//!
//! The certifier is a black box: `certify --sdpa X --meta M --y Y --out R`,
//! exit 0 when certified and 2 when refused. Only its `status` and
//! `certified_physical_bound` fields are trusted here.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

use serde::Serialize;
use sha2::{Digest, Sha256};

use crate::error::SolverError;
use crate::types::CertifiedBound;

#[derive(Clone, Debug)]
pub struct Certifier {
    pub exe: PathBuf,
    pub sdpa: PathBuf,
    pub meta: PathBuf,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct CertRecord {
    pub iter: usize,
    pub status: String,
    pub certified_bound: Option<CertifiedBound>,
    pub raw_objective: Option<f64>,
    /// Shift t the certifier added along the identity direction.
    pub correction_t: Option<f64>,
    pub y_file: String,
    pub y_sha256: String,
    pub certifier_source_sha256: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub certifier_ns: Option<u64>,
}

/// One value per line in Rust's shortest round-trip form.
pub fn format_dual(y: &[f64]) -> String {
    let mut s = String::with_capacity(y.len() * 24);
    for v in y {
        s.push_str(&format!("{v:?}\n"));
    }
    s
}

impl Certifier {
    pub fn run(&self, dir: &Path, iter: usize, y: &[f64], timed: bool) -> Result<CertRecord, SolverError> {
        let name = format!("y_{iter:06}.txt");
        let ypath = dir.join(&name);
        let text = format_dual(y);
        std::fs::write(&ypath, &text).map_err(|e| SolverError::io(&ypath, e))?;
        let out = dir.join(format!("cert_{iter:06}.json"));
        let t = Instant::now();
        let res = Command::new(&self.exe)
            .arg("--sdpa")
            .arg(&self.sdpa)
            .arg("--meta")
            .arg(&self.meta)
            .arg("--y")
            .arg(&ypath)
            .arg("--out")
            .arg(&out)
            .output()
            .map_err(|e| SolverError::io(&self.exe, e))?;
        let ns = t.elapsed().as_nanos() as u64;
        let code = res.status.code();
        if !matches!(code, Some(0) | Some(2)) {
            return Err(SolverError::Certifier(format!(
                "exit {:?}: {}",
                code,
                String::from_utf8_lossy(&res.stderr).trim()
            )));
        }
        let v: serde_json::Value = serde_json::from_slice(&res.stdout)
            .map_err(|e| SolverError::Certifier(format!("unparseable output: {e}")))?;
        let status = v.get("status").and_then(|s| s.as_str()).unwrap_or("missing").to_owned();
        let bound = match (code, status.as_str()) {
            (Some(0), "certified") => v
                .get("certified_physical_bound")
                .and_then(|x| x.as_f64())
                .map(CertifiedBound::from_certifier),
            _ => None,
        };
        Ok(CertRecord {
            iter,
            status,
            certified_bound: bound,
            raw_objective: v.get("raw_objective").and_then(|x| x.as_f64()),
            correction_t: v.get("correction").and_then(|c| c.get("t")).and_then(|x| x.as_f64()),
            y_file: format!("duals/{name}"),
            y_sha256: hex(&Sha256::digest(text.as_bytes())),
            certifier_source_sha256: v
                .get("certifier")
                .and_then(|c| c.get("source_sha256"))
                .and_then(|x| x.as_str())
                .map(str::to_owned),
            certifier_ns: timed.then_some(ns),
        })
    }
}

pub fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}
