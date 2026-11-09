//! Inputs of the dense LDOS mode: the problem spec (JSON) and the Green's
//! matrix G (raw little-endian complex128, row-major, n_px x n_px).
//!
//! Every number in the spec denotes the binary64 value nearest its decimal
//! text, and G holds binary64 values. The instance is defined by those
//! binary64 values (README.md, "dense-ldos"). Only `sense.scale` and
//! `sense.offset` are read as exact decimals, as in the file mode.

use std::io::Read;
use std::path::Path;

use num_rational::BigRational;
use serde_json::{Map, Value};
use sha2::{Digest, Sha256};

use crate::error::CertError;
use crate::exact::parse_f64_strict;
use crate::inputs::Direction;

/// Accepted value of the spec's `format` key.
pub const FORMAT: &str = "dense-ldos-v1";

/// A complex vector stored as separate real and imaginary parts.
#[derive(Clone, Debug)]
pub struct CVec {
    pub re: Vec<f64>,
    pub im: Vec<f64>,
}

#[derive(Debug)]
pub struct DenseSpec {
    pub n_px: usize,
    pub g_sha256: String,
    pub chi_re: f64,
    pub chi_im: f64,
    /// Incident field E_i on the design pixels.
    pub incident: CVec,
    /// Green's function from the design pixels to the source, G0[source, design].
    pub source: CVec,
    pub rho_vac: f64,
    /// Normalization direction weights: F_nu = -sum_j (w_re Re_j + w_im Im_j) + kappa e_s e_s^T.
    pub w_re: f64,
    pub w_im: f64,
    /// Optional per-pixel weights replacing (w_re, w_im) in row j of F_nu.
    pub w_rows: Option<CVec>,
    pub kappa: f64,
    pub scale: BigRational,
    pub offset: BigRational,
    pub scale_text: String,
    pub offset_text: String,
}

impl DenseSpec {
    /// Number of dual multipliers: two per pixel and the normalization.
    pub fn m(&self) -> usize {
        2 * self.n_px + 1
    }

    /// The F_nu weights of pixel r: w_rows when given, else the uniform (w_re, w_im).
    #[inline]
    pub fn w(&self, r: usize) -> (f64, f64) {
        match &self.w_rows {
            Some(w) => (w.re[r], w.im[r]),
            None => (self.w_re, self.w_im),
        }
    }

    pub fn direction(&self) -> Direction {
        if self.scale > BigRational::from_integer(0.into()) {
            Direction::Upper
        } else {
            Direction::Lower
        }
    }
}

fn bad(msg: impl Into<String>) -> CertError {
    CertError::Meta(msg.into())
}

pub(crate) fn number_text(v: &Value, what: &str) -> Result<String, CertError> {
    match v {
        Value::Number(n) => Ok(n.to_string()),
        Value::String(s) => Ok(s.trim().to_owned()),
        _ => Err(bad(format!("{what} must be a number or a decimal string"))),
    }
}

pub(crate) fn float(v: Option<&Value>, what: &str) -> Result<f64, CertError> {
    let v = v.ok_or_else(|| bad(format!("{what} is required")))?;
    let t = number_text(v, what)?;
    parse_f64_strict(&t).ok_or_else(|| bad(format!("{what} '{t}' is not a finite decimal")))
}

pub(crate) fn exact(v: Option<&Value>, what: &str) -> Result<(BigRational, String), CertError> {
    let v = v.ok_or_else(|| bad(format!("{what} is required")))?;
    let t = number_text(v, what)?;
    if parse_f64_strict(&t).is_none() {
        return Err(bad(format!("{what} '{t}' is not a finite decimal")));
    }
    let q = crate::exact::parse_decimal(&t)
        .ok_or_else(|| bad(format!("{what} '{t}' is not a finite decimal")))?;
    Ok((q, t))
}

pub(crate) fn object<'a>(
    o: &'a Map<String, Value>,
    key: &str,
) -> Result<&'a Map<String, Value>, CertError> {
    o.get(key)
        .and_then(Value::as_object)
        .ok_or_else(|| bad(format!("{key} object is required")))
}

pub(crate) fn array(
    o: &Map<String, Value>,
    key: &str,
    what: &str,
    n: usize,
) -> Result<Vec<f64>, CertError> {
    let a = o
        .get(key)
        .and_then(Value::as_array)
        .ok_or_else(|| bad(format!("{what}.{key} array is required")))?;
    if a.len() != n {
        return Err(bad(format!(
            "{what}.{key} has {} entries, n_px is {n}",
            a.len()
        )));
    }
    a.iter()
        .enumerate()
        .map(|(i, v)| float(Some(v), &format!("{what}.{key}[{i}]")))
        .collect()
}

pub(crate) fn cvec(o: &Map<String, Value>, key: &str, n: usize) -> Result<CVec, CertError> {
    let c = object(o, key)?;
    Ok(CVec {
        re: array(c, "re", key, n)?,
        im: array(c, "im", key, n)?,
    })
}

pub fn parse_spec(bytes: &[u8]) -> Result<DenseSpec, CertError> {
    let v: Value = serde_json::from_slice(bytes).map_err(|e| bad(format!("invalid JSON: {e}")))?;
    let o = v
        .as_object()
        .ok_or_else(|| bad("top level must be an object"))?;
    match o.get("format").and_then(Value::as_str) {
        Some(FORMAT) => {}
        other => {
            return Err(bad(format!("format must be \"{FORMAT}\", found {other:?}")));
        }
    }
    let n_px = match o.get("n_px") {
        Some(Value::Number(n)) => {
            let t = n.to_string();
            if t.is_empty() || !t.bytes().all(|b| b.is_ascii_digit()) {
                return Err(bad(format!("n_px '{t}' is not a positive integer")));
            }
            t.parse::<usize>()
                .ok()
                .filter(|&k| (1..=1_000_000).contains(&k))
                .ok_or_else(|| bad(format!("n_px '{t}' out of range 1..=1000000")))?
        }
        _ => return Err(bad("n_px (positive integer) is required")),
    };
    let g_sha256 = o
        .get("g_sha256")
        .and_then(Value::as_str)
        .ok_or_else(|| bad("g_sha256 (hex sha256 of G.bin) is required"))?
        .to_ascii_lowercase();
    if g_sha256.len() != 64 || !g_sha256.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err(bad("g_sha256 must be 64 hex characters"));
    }
    let chi = object(o, "chi")?;
    let chi_re = float(chi.get("re"), "chi.re")?;
    let chi_im = float(chi.get("im"), "chi.im")?;
    if chi_re == 0.0 && chi_im == 0.0 {
        return Err(bad("chi must be nonzero"));
    }
    let incident = cvec(o, "incident_field", n_px)?;
    let source = cvec(o, "source_coupling", n_px)?;
    let rho_vac = float(o.get("rho_vac"), "rho_vac")?;
    if rho_vac.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Err(bad("rho_vac must be positive"));
    }
    // The assembly forms 4 rho_vac, exact only while it stays finite.
    if !(4.0 * rho_vac).is_finite() {
        return Err(bad(format!(
            "4 rho_vac overflows binary64 (rho_vac = {rho_vac:e})"
        )));
    }
    let norm = object(o, "normalization")?;
    let w_re = float(norm.get("w_re"), "normalization.w_re")?;
    let w_im = float(norm.get("w_im"), "normalization.w_im")?;
    let kappa = float(norm.get("kappa"), "normalization.kappa")?;
    let w_rows = if norm.contains_key("w_rows") {
        Some(cvec(norm, "w_rows", n_px)?)
    } else {
        None
    };
    let sense = object(o, "sense")?;
    let (scale, scale_text) = exact(sense.get("scale"), "sense.scale")?;
    let (offset, offset_text) = exact(sense.get("offset"), "sense.offset")?;
    if scale == BigRational::from_integer(0.into()) {
        return Err(bad("sense.scale must be nonzero"));
    }
    let m = 2 * n_px + 1;
    if let Some(v) = o.get("identity_direction_index") {
        let ok = matches!(v, Value::Number(n) if n.to_string() == m.to_string());
        if !ok {
            return Err(bad(format!(
                "identity_direction_index must be 2 n_px + 1 = {m} in this format"
            )));
        }
    }
    Ok(DenseSpec {
        n_px,
        g_sha256,
        chi_re,
        chi_im,
        incident,
        source,
        rho_vac,
        w_re,
        w_im,
        w_rows,
        kappa,
        scale,
        offset,
        scale_text,
        offset_text,
    })
}

/// G as interleaved (re, im) binary64 pairs in row-major order:
/// G[r, c] is at `2 * (r * n + c)`.
pub struct Green {
    pub n: usize,
    pub v: Vec<f64>,
}

impl Green {
    #[inline]
    pub fn at(&self, r: usize, c: usize) -> (f64, f64) {
        let k = 2 * (r * self.n + c);
        (self.v[k], self.v[k + 1])
    }
}

/// Reads G.bin in one pass, hashing it and checking its size and values.
/// Returns G and the sha256 of the file.
pub fn read_green(path: &Path, n_px: usize) -> Result<(Green, String), CertError> {
    let io = |e: std::io::Error| CertError::Io {
        what: "G file",
        msg: e.kind().to_string(),
    };
    let mut f = std::fs::File::open(path).map_err(io)?;
    let want = (n_px as u64)
        .checked_mul(n_px as u64)
        .and_then(|x| x.checked_mul(16))
        .ok_or_else(|| bad("n_px too large"))?;
    let have = f.metadata().map_err(io)?.len();
    if have != want {
        return Err(bad(format!(
            "G file has {have} bytes; n_px = {n_px} needs {want} (n_px^2 complex128)"
        )));
    }
    let mut v: Vec<f64> = Vec::new();
    v.try_reserve_exact(2 * n_px * n_px)
        .map_err(|_| CertError::Numerical("cannot allocate G".into()))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 26];
    let mut left = want as usize;
    while left > 0 {
        let k = left.min(buf.len());
        f.read_exact(&mut buf[..k]).map_err(io)?;
        h.update(&buf[..k]);
        for c in buf[..k].as_chunks::<8>().0 {
            let x = f64::from_le_bytes(*c);
            if !x.is_finite() {
                return Err(bad(format!("G entry {} is not finite", v.len() / 2)));
            }
            v.push(x);
        }
        left -= k;
    }
    let sha = h.finalize().iter().map(|x| format!("{x:02x}")).collect();
    Ok((Green { n: n_px, v }, sha))
}
