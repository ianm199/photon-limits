//! Run records.
//!
//! - `trace.jsonl`: one `IterRecord` per outer iteration. In deterministic
//!   mode it holds no wall-clock or RSS value, so two runs are byte-identical.
//! - `timing.jsonl`: one `IterTiming` per outer iteration. Kernel times plus
//!   `untimed_ns` equal `iter_ns` exactly.
//! - `certify.jsonl`: one `CertRecord` per certifier call.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::alm::{InnerRecord, Observer};
use crate::certify::{CertRecord, Certifier};
use crate::error::SolverError;
use crate::factors::Factors;
use crate::profile::{KernelCount, KernelTime};
use crate::types::{DualObjective, PrimalObjective};

#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct StepStats {
    pub count: usize,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub last: Option<f64>,
}

impl StepStats {
    pub fn add(&mut self, t: f64) {
        self.count += 1;
        self.min = Some(self.min.map_or(t, |m| m.min(t)));
        self.max = Some(self.max.map_or(t, |m| m.max(t)));
        self.last = Some(t);
    }

    pub fn merge(&mut self, o: &StepStats) {
        if o.count == 0 {
            return;
        }
        self.count += o.count;
        self.min = match (self.min, o.min) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        };
        self.max = match (self.max, o.max) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };
        self.last = o.last;
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct RankStep {
    /// 1-based SDPA-order block.
    pub block: usize,
    /// Î»_min of S that triggered the step, in file units.
    pub lambda_min: f64,
    pub tau: f64,
    /// Change in the augmented Lagrangian from the step.
    pub lagrangian_change: f64,
    pub grew: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BlockDual {
    pub block: usize,
    /// Î»_min of F(y) on this block, file units.
    pub lambda_min: f64,
    pub eig_residual: f64,
    pub method: &'static str,
    pub eig_iters: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Bytes {
    pub factors: usize,
    pub lbfgs: usize,
    pub operator: usize,
    pub vectors: usize,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct IterRecord {
    pub iter: usize,
    pub precision: &'static str,
    pub deterministic: bool,
    pub inner_iters: usize,
    /// Inner iteration cap in force after this outer iteration.
    pub inner_cap: usize,
    pub inner_converged: bool,
    pub inner_stalled: bool,
    /// The line search found no positive curvature; the run stops as stalled.
    pub line_search_cap_hit: bool,
    pub grad_rel: f64,
    pub rho: f64,
    pub rho_change: crate::alm::RhoChange,
    pub rank: Vec<usize>,
    pub rank_steps: Vec<RankStep>,
    pub steps: StepStats,
    pub lbfgs_pairs: usize,
    pub primal_obj: PrimalObjective,
    pub dual_obj: DualObjective,
    /// sense applied to cáµy. Not a bound: only certified numbers are.
    pub raw_physical_bound: f64,
    /// What the certifier will return for this y: cᵀy plus c_ν times the shift
    /// along F_ν that restores F(y) ⪰ 0. A prediction, not a bound.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub predicted_certified: Option<f64>,
    /// False when the safe rule skipped the λ update (inner solve not converged).
    pub multipliers_updated: bool,
    /// ‖V‖_F² = tr X in solver units; growth flags an unbounded direction.
    pub v_norm2: f64,
    /// ‖y‖₂ in file units.
    pub y_norm: f64,
    /// 1-based constraint with the largest file-unit residual, and that residual.
    pub worst_row: usize,
    pub worst_residual: f64,
    pub pinf: f64,
    pub dinf: f64,
    pub gap: f64,
    pub blocks: Vec<BlockDual>,
    pub kernels: Vec<KernelCount>,
    pub bytes: Bytes,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub timing: Option<IterTiming>,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct IterTiming {
    pub iter: usize,
    pub iter_ns: u64,
    /// Solver time since the first outer iteration, certifier calls excluded.
    pub elapsed_ns: u64,
    pub kernels: Vec<KernelTime>,
    pub untimed_ns: u64,
    pub rss_bytes: Option<u64>,
}

/// Resident set size from /proc/self/statm.
pub fn rss_bytes() -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/statm").ok()?;
    let pages: u64 = s.split_whitespace().nth(1)?.parse().ok()?;
    Some(pages * 4096)
}

fn create(path: &Path) -> Result<BufWriter<File>, SolverError> {
    Ok(BufWriter::new(File::create(path).map_err(|e| SolverError::io(path, e))?))
}

fn line(w: &mut BufWriter<File>, path: &Path, v: &impl Serialize) -> Result<(), SolverError> {
    let s = serde_json::to_string(v).map_err(|e| SolverError::Numerical(format!("cannot serialize record: {e}")))?;
    writeln!(w, "{s}").and_then(|_| w.flush()).map_err(|e| SolverError::io(path, e))
}

/// Writes the three JSONL files and calls the certifier every N iterations.
pub struct RunWriter {
    dir: PathBuf,
    trace: BufWriter<File>,
    timing: BufWriter<File>,
    certs: BufWriter<File>,
    inner: Option<BufWriter<File>>,
    certifier: Option<(Certifier, usize)>,
    deterministic: bool,
    pub cert_records: Vec<CertRecord>,
    /// Write the primal factor to factors/v_<iter>.npy every this many outer iterations.
    pub factor_every: Option<usize>,
}

impl RunWriter {
    pub fn new(dir: &Path, certifier: Option<(Certifier, usize)>, deterministic: bool) -> Result<Self, SolverError> {
        std::fs::create_dir_all(dir).map_err(|e| SolverError::io(dir, e))?;
        if certifier.is_some() {
            let duals = dir.join("duals");
            std::fs::create_dir_all(&duals).map_err(|e| SolverError::io(&duals, e))?;
        }
        Ok(RunWriter {
            dir: dir.into(),
            trace: create(&dir.join("trace.jsonl"))?,
            timing: create(&dir.join("timing.jsonl"))?,
            certs: create(&dir.join("certify.jsonl"))?,
            inner: None,
            certifier,
            deterministic,
            cert_records: Vec::new(),
            factor_every: None,
        })
    }

    /// Certifies y now (used for the final iterate as well as the cadence).
    pub fn certify(&mut self, iter: usize, y: &[f64]) -> Result<Option<CertRecord>, SolverError> {
        let Some((cert, _)) = &self.certifier else { return Ok(None) };
        let rec = cert.run(&self.dir.join("duals"), iter, y, !self.deterministic)?;
        let path = self.dir.join("certify.jsonl");
        line(&mut self.certs, &path, &rec)?;
        self.cert_records.push(rec.clone());
        Ok(Some(rec))
    }
}

impl Observer for RunWriter {
    fn factor_every(&self) -> Option<usize> {
        self.factor_every
    }

    fn factor(&mut self, iter: usize, v: &Factors<f64>) -> Result<(), SolverError> {
        let dir = self.dir.join("factors");
        std::fs::create_dir_all(&dir).map_err(|e| SolverError::io(&dir, e))?;
        crate::dualio::write_factor(&dir.join(format!("v_{iter:06}.npy")), v, iter)?;
        Ok(())
    }

    fn inner(&mut self, rec: &InnerRecord) -> Result<(), SolverError> {
        let path = self.dir.join("inner.jsonl");
        if self.inner.is_none() {
            self.inner = Some(create(&path)?);
        }
        match self.inner.as_mut() {
            Some(w) => line(w, &path, rec),
            None => Ok(()),
        }
    }

    fn iteration(&mut self, rec: &IterRecord, timing: &IterTiming, y: &[f64]) -> Result<(), SolverError> {
        let tpath = self.dir.join("trace.jsonl");
        if self.deterministic {
            line(&mut self.trace, &tpath, rec)?;
        } else {
            let mut r = rec.clone();
            r.timing = Some(timing.clone());
            line(&mut self.trace, &tpath, &r)?;
        }
        let ipath = self.dir.join("timing.jsonl");
        line(&mut self.timing, &ipath, timing)?;
        if let Some((_, every)) = &self.certifier {
            if rec.iter % *every == 0 {
                self.certify(rec.iter, y)?;
            }
        }
        Ok(())
    }
}
