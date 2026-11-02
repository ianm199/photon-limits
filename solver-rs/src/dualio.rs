//! Reads a dual vector y: `.npy` (little-endian f8 or f4, one dimension
//! after dropping unit axes) or text with values separated by whitespace or
//! commas. Writes f64 vectors and primal factors as `.npy`.

use std::path::Path;

use sha2::{Digest, Sha256};

use crate::certify::hex;
use crate::error::SolverError;
use crate::factors::Factors;
use crate::layout::Layout;

fn bad(path: &Path, msg: impl Into<String>) -> SolverError {
    SolverError::Options(format!("{}: {}", path.display(), msg.into()))
}

pub fn read_dual(path: &Path) -> Result<Vec<f64>, SolverError> {
    let bytes = std::fs::read(path).map_err(|e| SolverError::io(path, e))?;
    let y = if path.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).as_deref() == Some("npy") {
        read_npy(path, &bytes)?
    } else {
        let text = std::str::from_utf8(&bytes).map_err(|_| bad(path, "not UTF-8 text"))?;
        text.split(|c: char| c.is_whitespace() || c == ',')
            .filter(|t| !t.is_empty())
            .enumerate()
            .map(|(i, t)| t.parse::<f64>().map_err(|_| bad(path, format!("entry {} '{t}' is not a number", i + 1))))
            .collect::<Result<Vec<_>, _>>()?
    };
    if let Some(i) = y.iter().position(|x| !x.is_finite()) {
        return Err(bad(path, format!("entry {} is not finite", i + 1)));
    }
    Ok(y)
}

fn read_npy(path: &Path, b: &[u8]) -> Result<Vec<f64>, SolverError> {
    if b.len() < 10 || &b[..6] != b"\x93NUMPY" {
        return Err(bad(path, "not a .npy file"));
    }
    let (hlen, start): (usize, usize) = match b[6] {
        1 => (u16::from_le_bytes([b[8], b[9]]) as usize, 10),
        2 | 3 if b.len() >= 12 => (u32::from_le_bytes([b[8], b[9], b[10], b[11]]) as usize, 12),
        v => return Err(bad(path, format!("unsupported .npy version {v}"))),
    };
    let end = start.checked_add(hlen).filter(|&e| e <= b.len()).ok_or_else(|| bad(path, "truncated header"))?;
    let header: String = std::str::from_utf8(&b[start..end])
        .map_err(|_| bad(path, "header is not text"))?
        .chars()
        .filter(|c| !c.is_whitespace())
        .collect();
    if header.contains("'fortran_order':True") {
        return Err(bad(path, "fortran-order arrays are not supported"));
    }
    let descr = header.split("'descr':'").nth(1).and_then(|s| s.split('\'').next()).unwrap_or("");
    let item = match descr {
        "<f8" | "|f8" => 8,
        "<f4" | "|f4" => 4,
        d => return Err(bad(path, format!("dtype '{d}' is not little-endian float"))),
    };
    let shape = header.split("'shape':(").nth(1).and_then(|s| s.split(')').next()).unwrap_or("");
    let dims: Vec<usize> = shape
        .split(',')
        .filter(|d| !d.is_empty())
        .map(|d| d.parse().map_err(|_| bad(path, format!("shape entry '{d}'"))))
        .collect::<Result<_, _>>()?;
    if dims.iter().filter(|&&d| d != 1).count() > 1 {
        return Err(bad(path, format!("shape {dims:?} is not a vector")));
    }
    let n: usize = dims.iter().product();
    let data = &b[end..];
    if Some(data.len()) != n.checked_mul(item) {
        return Err(bad(path, format!("{} data bytes for {n} values of {item} bytes", data.len())));
    }
    Ok(match item {
        8 => data.chunks_exact(8).map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])).collect(),
        _ => data.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64).collect(),
    })
}

/// Writes y as a one-dimensional little-endian f8 `.npy` and returns the
/// file's sha256.
pub fn write_npy(path: &Path, y: &[f64]) -> Result<String, SolverError> {
    let mut header = format!("{{'descr': '<f8', 'fortran_order': False, 'shape': ({},), }}", y.len());
    while (10 + header.len() + 1) % 64 != 0 {
        header.push(' ');
    }
    header.push('\n');
    let mut b = Vec::with_capacity(10 + header.len() + 8 * y.len());
    b.extend_from_slice(b"\x93NUMPY\x01\x00");
    b.extend_from_slice(&(header.len() as u16).to_le_bytes());
    b.extend_from_slice(header.as_bytes());
    for v in y {
        b.extend_from_slice(&v.to_le_bytes());
    }
    std::fs::write(path, &b).map_err(|e| SolverError::io(path, e))?;
    Ok(hex(&Sha256::digest(&b)))
}

/// The sidecar of a factor file `v.npy` is `v.json`.
fn sidecar(path: &Path) -> std::path::PathBuf {
    path.with_extension("json")
}

/// Writes the flat factor data to `path` (`.npy`) and its block ranks and
/// sha256 to the `.json` sidecar. Returns the sha256.
pub fn write_factor(path: &Path, v: &Factors<f64>, iter: usize) -> Result<String, SolverError> {
    let sha = write_npy(path, v.data())?;
    let side = serde_json::json!({
        "iter": iter,
        "ranks": v.ranks(),
        "n": (0..v.n_blocks()).map(|b| v.n(crate::types::BlockIdx::new(b))).collect::<Vec<_>>(),
        "len": v.len(),
        "npy_sha256": sha,
    });
    let sp = sidecar(path);
    std::fs::write(&sp, format!("{side:#}\n")).map_err(|e| SolverError::io(&sp, e))?;
    Ok(sha)
}

/// Reads a factor written by `write_factor` for this layout.
pub fn read_factor(path: &Path, layout: &Layout) -> Result<Factors<f64>, SolverError> {
    let sp = sidecar(path);
    let text = std::fs::read_to_string(&sp).map_err(|e| SolverError::io(&sp, e))?;
    let side: serde_json::Value = serde_json::from_str(&text).map_err(|e| bad(&sp, e.to_string()))?;
    let ranks: Vec<usize> = side
        .get("ranks")
        .and_then(|r| r.as_array())
        .map(|r| r.iter().filter_map(|x| x.as_u64()).map(|x| x as usize).collect())
        .ok_or_else(|| bad(&sp, "no ranks"))?;
    if ranks.len() != layout.blocks.len() {
        return Err(bad(&sp, format!("{} ranks for {} blocks", ranks.len(), layout.blocks.len())));
    }
    let bytes = std::fs::read(path).map_err(|e| SolverError::io(path, e))?;
    let data = read_npy(path, &bytes)?;
    let n = data.len();
    Factors::from_data(layout, &ranks, data).ok_or_else(|| bad(path, format!("{n} values do not fit ranks {ranks:?}")))
}
