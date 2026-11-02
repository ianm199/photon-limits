//! Reads a dual vector y: `.npy` (little-endian f8 or f4, one dimension
//! after dropping unit axes) or text with values separated by whitespace or
//! commas.

use std::path::Path;

use crate::error::SolverError;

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
