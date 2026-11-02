//! Metadata JSON and dual-vector readers.

use num_rational::BigRational;
use num_traits::Zero;
use serde_json::Value;

use crate::error::CertError;
use crate::exact::{is_decimal_literal, parse_decimal, parse_f64_strict};

/// Whether the physical bound bounds the figure of merit from above or below.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    Upper,
    Lower,
}

impl Direction {
    pub fn as_str(self) -> &'static str {
        match self {
            Direction::Upper => "upper",
            Direction::Lower => "lower",
        }
    }
}

/// What row nu is, as the metadata declares it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RowNuRole {
    /// A redundant constraint tr(F_nu X) <= c_nu added to bound the trace;
    /// c_nu is the trace bound R.
    TraceBound,
    /// A constraint of the modeled problem, such as a normalization.
    Constraint,
}

impl RowNuRole {
    pub fn as_str(self) -> &'static str {
        match self {
            RowNuRole::TraceBound => "trace_bound",
            RowNuRole::Constraint => "constraint",
        }
    }
}

#[derive(Debug)]
pub struct Meta {
    pub identity_direction_index: u64,
    pub identity_direction_role: Option<RowNuRole>,
    pub scale: BigRational,
    pub offset: BigRational,
    pub scale_text: String,
    pub offset_text: String,
    pub sdpa_sha256: String,
}

impl Meta {
    /// A feasible y bounds the SDP optimum from above, so a positive scale
    /// gives an upper physical bound and a negative scale a lower one.
    pub fn direction(&self) -> Direction {
        if self.scale > BigRational::zero() {
            Direction::Upper
        } else {
            Direction::Lower
        }
    }
}

fn bad(msg: impl Into<String>) -> CertError {
    CertError::Meta(msg.into())
}

fn exact_number(v: &Value, what: &str) -> Result<(BigRational, String), CertError> {
    let text = match v {
        Value::Number(n) => n.to_string(),
        Value::String(s) => s.trim().to_owned(),
        _ => return Err(bad(format!("{what} must be a number or a decimal string"))),
    };
    if parse_f64_strict(&text).is_none() {
        return Err(bad(format!("{what} '{text}' is not a finite decimal")));
    }
    let q = parse_decimal(&text)
        .ok_or_else(|| bad(format!("{what} '{text}' is not a finite decimal")))?;
    Ok((q, text))
}

pub fn parse_meta(bytes: &[u8]) -> Result<Meta, CertError> {
    let v: Value = serde_json::from_slice(bytes).map_err(|e| bad(format!("invalid JSON: {e}")))?;
    let obj = v
        .as_object()
        .ok_or_else(|| bad("top level must be an object"))?;

    let nu = match obj.get("identity_direction_index") {
        Some(Value::Number(n)) => {
            let t = n.to_string();
            if t.is_empty() || !t.bytes().all(|b| b.is_ascii_digit()) {
                return Err(bad(format!(
                    "identity_direction_index '{t}' is not a positive integer"
                )));
            }
            t.parse::<u64>()
                .map_err(|_| bad(format!("identity_direction_index '{t}' out of range")))?
        }
        _ => {
            return Err(bad(
                "identity_direction_index (1-based integer) is required",
            ));
        }
    };

    let sense = obj
        .get("sense")
        .and_then(Value::as_object)
        .ok_or_else(|| bad("sense object with scale and offset is required"))?;
    let (scale, scale_text) = exact_number(
        sense
            .get("scale")
            .ok_or_else(|| bad("sense.scale is required"))?,
        "sense.scale",
    )?;
    let (offset, offset_text) = exact_number(
        sense
            .get("offset")
            .ok_or_else(|| bad("sense.offset is required"))?,
        "sense.offset",
    )?;
    if scale.is_zero() {
        return Err(bad("sense.scale must be nonzero"));
    }

    let sha = obj
        .get("sdpa_sha256")
        .and_then(Value::as_str)
        .ok_or_else(|| bad("sdpa_sha256 (hex sha256 of the .dat-s file) is required"))?
        .to_ascii_lowercase();
    if sha.len() != 64 || !sha.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Err(bad("sdpa_sha256 must be 64 hex characters"));
    }

    let role = match obj.get("identity_direction_role") {
        None => None,
        Some(Value::String(s)) if s == "trace_bound" => Some(RowNuRole::TraceBound),
        Some(Value::String(s)) if s == "constraint" => Some(RowNuRole::Constraint),
        Some(other) => {
            return Err(bad(format!(
                "identity_direction_role must be \"trace_bound\" or \"constraint\", found {other}"
            )));
        }
    };

    Ok(Meta {
        identity_direction_index: nu,
        identity_direction_role: role,
        scale,
        offset,
        scale_text,
        offset_text,
        sdpa_sha256: sha,
    })
}

fn dbad(msg: impl Into<String>) -> CertError {
    CertError::Dual(msg.into())
}

/// Reads y from a `.npy` file, a MATLAB v5 `.mat` file holding a variable
/// named `dual`, or otherwise a text file of decimal numbers separated by
/// whitespace or commas.
pub fn parse_dual(path: &std::path::Path, bytes: &[u8]) -> Result<Vec<f64>, CertError> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .unwrap_or_default();
    let y = match ext.as_str() {
        "npy" => parse_npy(bytes)?,
        "mat" => parse_mat(bytes)?,
        _ => parse_text(bytes)?,
    };
    if let Some(i) = y.iter().position(|x| !x.is_finite()) {
        return Err(dbad(format!("entry {} is not finite ({})", i + 1, y[i])));
    }
    Ok(y)
}

fn parse_text(bytes: &[u8]) -> Result<Vec<f64>, CertError> {
    let text = std::str::from_utf8(bytes).map_err(|_| dbad("text file is not UTF-8"))?;
    let mut y = Vec::new();
    for tok in text.split(|c: char| c.is_whitespace() || c == ',') {
        if tok.is_empty() {
            continue;
        }
        if !is_decimal_literal(tok) {
            return Err(dbad(format!(
                "entry {} '{tok}' is not a finite decimal",
                y.len() + 1
            )));
        }
        let x = parse_f64_strict(tok).ok_or_else(|| {
            dbad(format!(
                "entry {} '{tok}' is not finite in binary64",
                y.len() + 1
            ))
        })?;
        y.push(x);
    }
    Ok(y)
}

fn vector_len(shape: &[usize]) -> Result<usize, CertError> {
    let non_unit: Vec<usize> = shape.iter().copied().filter(|&d| d != 1).collect();
    match non_unit.len() {
        0 => Ok(if shape.contains(&0) { 0 } else { 1 }),
        1 => Ok(non_unit[0]),
        _ => Err(dbad(format!("array of shape {shape:?} is not a vector"))),
    }
}

fn parse_npy(bytes: &[u8]) -> Result<Vec<f64>, CertError> {
    if bytes.len() < 10 || &bytes[..6] != b"\x93NUMPY" {
        return Err(dbad("not a .npy file"));
    }
    let major = bytes[6];
    let (hlen, hstart): (usize, usize) = match major {
        1 => (u16::from_le_bytes([bytes[8], bytes[9]]) as usize, 10),
        2 | 3 => {
            if bytes.len() < 12 {
                return Err(dbad("truncated .npy header"));
            }
            (
                u32::from_le_bytes([bytes[8], bytes[9], bytes[10], bytes[11]]) as usize,
                12,
            )
        }
        _ => return Err(dbad(format!("unsupported .npy version {major}"))),
    };
    let hend = hstart
        .checked_add(hlen)
        .filter(|&e| e <= bytes.len())
        .ok_or_else(|| dbad("truncated .npy header"))?;
    let header =
        std::str::from_utf8(&bytes[hstart..hend]).map_err(|_| dbad(".npy header is not text"))?;
    let compact: String = header.chars().filter(|c| !c.is_whitespace()).collect();

    let descr = compact
        .split("'descr':'")
        .nth(1)
        .and_then(|s| s.split('\'').next())
        .ok_or_else(|| dbad(".npy header lacks descr"))?;
    let item = match descr {
        "<f8" | "|f8" => 8,
        "<f4" | "|f4" => 4,
        other => {
            return Err(dbad(format!(
                ".npy dtype {other} is not little-endian float32/float64"
            )));
        }
    };
    let shape_txt = compact
        .split("'shape':(")
        .nth(1)
        .and_then(|s| s.split(')').next())
        .ok_or_else(|| dbad(".npy header lacks shape"))?;
    let mut shape = Vec::new();
    for d in shape_txt.split(',').filter(|d| !d.is_empty()) {
        shape.push(
            d.parse::<usize>()
                .map_err(|_| dbad(format!(".npy shape entry '{d}' invalid")))?,
        );
    }
    let n = vector_len(&shape)?;
    let data = &bytes[hend..];
    if Some(data.len()) != n.checked_mul(item) {
        return Err(dbad(format!(
            ".npy data has {} bytes, expected {} values of {item} bytes",
            data.len(),
            n
        )));
    }
    Ok(match item {
        8 => data
            .as_chunks::<8>()
            .0
            .iter()
            .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
            .collect(),
        _ => data
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64)
            .collect(),
    })
}

fn parse_mat(bytes: &[u8]) -> Result<Vec<f64>, CertError> {
    let mf =
        matfile::MatFile::parse(bytes).map_err(|e| dbad(format!(".mat parse error: {e:?}")))?;
    let arr = mf
        .find_by_name("dual")
        .ok_or_else(|| dbad(".mat file has no numeric variable named 'dual'"))?;
    let n = vector_len(arr.size())?;
    let y: Vec<f64> = match arr.data() {
        matfile::NumericData::Double { real, imag: None } => real.clone(),
        matfile::NumericData::Single { real, imag: None } => {
            real.iter().map(|&x| x as f64).collect()
        }
        matfile::NumericData::Double { imag: Some(_), .. }
        | matfile::NumericData::Single { imag: Some(_), .. } => {
            return Err(dbad(".mat variable 'dual' is complex"));
        }
        _ => {
            return Err(dbad(
                ".mat variable 'dual' is not double or single precision",
            ));
        }
    };
    if y.len() != n {
        return Err(dbad(".mat variable 'dual' size does not match its data"));
    }
    Ok(y)
}
