//! Reader for the sparse-ldos-v1 spec and the Helmholtz operator it defines
//! (README.md, "sparse-ldos mode").

use num_rational::BigRational;
use serde_json::{Map, Value};

use crate::dense_input::{CVec, DenseSpec, cvec, exact, float, number_text, object};
use crate::error::CertError;

pub const FORMAT: &str = "sparse-ldos-v1";

/// Rows of the operator M: (column, re, im), diagonal first.
pub type OpRows = Vec<Vec<(usize, f64, f64)>>;

/// The field-form LDOS instance: the dense-ldos data without G, plus the
/// grid that defines the operator M.
#[derive(Debug)]
pub struct SparseSpec {
    pub nx: usize,
    pub ny: usize,
    pub inv_h2: f64,
    pub omega_sq: f64,
    /// 1/s at integer and half-integer points along x and y, as (re, im).
    pub sx_int: Vec<(f64, f64)>,
    pub sx_half: Vec<(f64, f64)>,
    pub sy_int: Vec<(f64, f64)>,
    pub sy_half: Vec<(f64, f64)>,
    pub x0: usize,
    pub y0: usize,
    pub lx: usize,
    pub ly: usize,
    /// Flat grid index of the source cell.
    pub src: usize,
    /// The pixel data in the dense spec's form, with G absent and
    /// `source` unused.
    pub dense: DenseSpec,
}

impl SparseSpec {
    pub fn n_px(&self) -> usize {
        self.lx * self.ly
    }
    pub fn n_grid(&self) -> usize {
        self.nx * self.ny
    }
    pub fn m(&self) -> usize {
        2 * self.n_px() + 1
    }
    /// Flat grid index of design pixel k = i * ly + j, cell (x0 + i, y0 + j).
    pub fn pix(&self, k: usize) -> usize {
        let (i, j) = (k / self.ly, k % self.ly);
        (self.x0 + i) * self.ny + (self.y0 + j)
    }
}

fn bad(msg: impl Into<String>) -> CertError {
    CertError::Meta(msg.into())
}

fn count(o: &Map<String, Value>, key: &str, what: &str) -> Result<usize, CertError> {
    let v = o
        .get(key)
        .ok_or_else(|| bad(format!("{what}.{key} is required")))?;
    let t = number_text(v, &format!("{what}.{key}"))?;
    if t.is_empty() || !t.bytes().all(|b| b.is_ascii_digit()) {
        return Err(bad(format!(
            "{what}.{key} '{t}' is not a non-negative integer"
        )));
    }
    t.parse::<usize>()
        .ok()
        .filter(|&k| k <= 1 << 24)
        .ok_or_else(|| bad(format!("{what}.{key} '{t}' out of range")))
}

fn profile(o: &Map<String, Value>, key: &str, n: usize) -> Result<Vec<(f64, f64)>, CertError> {
    let c = object(o, key)?;
    let get = |part: &str| -> Result<Vec<f64>, CertError> {
        let a = c
            .get(part)
            .and_then(Value::as_array)
            .ok_or_else(|| bad(format!("grid.{key}.{part} array is required")))?;
        if a.len() != n {
            return Err(bad(format!(
                "grid.{key}.{part} has {} entries, the axis has {n} points",
                a.len()
            )));
        }
        a.iter()
            .enumerate()
            .map(|(i, v)| float(Some(v), &format!("grid.{key}.{part}[{i}]")))
            .collect()
    };
    let (re, im) = (get("re")?, get("im")?);
    Ok(re.into_iter().zip(im).collect())
}

pub fn parse_sparse_spec(bytes: &[u8]) -> Result<SparseSpec, CertError> {
    let v: Value = serde_json::from_slice(bytes).map_err(|e| bad(format!("invalid JSON: {e}")))?;
    let o = v
        .as_object()
        .ok_or_else(|| bad("top level must be an object"))?;
    match o.get("format").and_then(Value::as_str) {
        Some(FORMAT) => {}
        other => return Err(bad(format!("format must be \"{FORMAT}\", found {other:?}"))),
    }
    let g = object(o, "grid")?;
    let nx = count(g, "nx", "grid")?;
    let ny = count(g, "ny", "grid")?;
    if nx < 2 || ny < 2 || nx.checked_mul(ny).is_none_or(|t| t > 1 << 26) {
        return Err(bad(format!("grid {nx} x {ny} out of range")));
    }
    let inv_h2 = float(g.get("inv_h2"), "grid.inv_h2")?;
    let omega_sq = float(g.get("omega_sq"), "grid.omega_sq")?;
    if !(inv_h2 > 0.0 && omega_sq > 0.0) {
        return Err(bad("grid.inv_h2 and grid.omega_sq must be positive"));
    }
    let sx_int = profile(g, "inv_s_x_int", nx)?;
    let sx_half = profile(g, "inv_s_x_half", nx)?;
    let sy_int = profile(g, "inv_s_y_int", ny)?;
    let sy_half = profile(g, "inv_s_y_half", ny)?;

    let d = object(o, "design")?;
    let (x0, y0) = (count(d, "x0", "design")?, count(d, "y0", "design")?);
    let (lx, ly) = (count(d, "lx", "design")?, count(d, "ly", "design")?);
    if lx == 0 || ly == 0 || x0 + lx > nx || y0 + ly > ny {
        return Err(bad("design square must be nonempty and inside the grid"));
    }
    let s = object(o, "source")?;
    let (sx, sy) = (count(s, "ix", "source")?, count(s, "iy", "source")?);
    if sx >= nx || sy >= ny {
        return Err(bad("source cell outside the grid"));
    }
    if (x0..x0 + lx).contains(&sx) && (y0..y0 + ly).contains(&sy) {
        return Err(bad("source cell inside the design square"));
    }
    let n_px = lx * ly;

    let chi = object(o, "chi")?;
    let chi_re = float(chi.get("re"), "chi.re")?;
    let chi_im = float(chi.get("im"), "chi.im")?;
    if chi_re == 0.0 && chi_im == 0.0 {
        return Err(bad("chi must be nonzero"));
    }
    let incident = cvec(o, "incident_field", n_px)?;
    let rho_vac = float(o.get("rho_vac"), "rho_vac")?;
    if rho_vac.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Err(bad("rho_vac must be positive"));
    }
    if !(4.0 * rho_vac).is_finite() {
        return Err(bad(format!(
            "4 rho_vac overflows binary64 (rho_vac = {rho_vac:e})"
        )));
    }
    let norm = object(o, "normalization")?;
    let w_re = float(norm.get("w_re"), "normalization.w_re")?;
    let w_im = float(norm.get("w_im"), "normalization.w_im")?;
    let kappa = float(norm.get("kappa"), "normalization.kappa")?;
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
    let dense = DenseSpec {
        n_px,
        g_sha256: String::new(),
        chi_re,
        chi_im,
        incident,
        source: CVec {
            re: vec![0.0; n_px],
            im: vec![0.0; n_px],
        },
        rho_vac,
        w_re,
        w_im,
        w_rows: None,
        kappa,
        scale,
        offset,
        scale_text,
        offset_text,
    };
    Ok(SparseSpec {
        nx,
        ny,
        inv_h2,
        omega_sq,
        sx_int,
        sx_half,
        sy_int,
        sy_half,
        x0,
        y0,
        lx,
        ly,
        src: sx * ny + sy,
        dense,
    })
}

#[inline]
fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// The Helmholtz operator M = -(Lx (x) I + I (x) Ly) - omega^2 I as rows of
/// (column, re, im), diagonal first. Per axis with 1/s values p_i (integer
/// points) and q_i (half points i + 1/2):
///
///   (L f)_i = p_i (q_i (f_{i+1} - f_i) - q_{i-1} (f_i - f_{i-1})) inv_h2,
///
/// with f_n = 0 and no q_{-1} term (the backward difference of a forward
/// difference, truncated at the ends). Each entry is computed in binary64 in
/// the order below, and those binary64 values define M exactly:
///
///   c+_i = p_i q_i,  c-_i = p_i q_{i-1} (i >= 1), c-_0 = 0,
///   M[k, k +- step] = -(c+-_i inv_h2),
///   M[k, k] = ((c+_x + c-_x) + (c+_y + c-_y)) inv_h2 - omega^2.
pub fn helmholtz(spec: &SparseSpec) -> Result<OpRows, CertError> {
    let coefs = |int: &[(f64, f64)], half: &[(f64, f64)]| {
        let n = int.len();
        let mut cp = Vec::with_capacity(n);
        let mut cm = Vec::with_capacity(n);
        for i in 0..n {
            cp.push(cmul(int[i], half[i]));
            cm.push(if i == 0 {
                (0.0, 0.0)
            } else {
                cmul(int[i], half[i - 1])
            });
        }
        (cp, cm)
    };
    let (cpx, cmx) = coefs(&spec.sx_int, &spec.sx_half);
    let (cpy, cmy) = coefs(&spec.sy_int, &spec.sy_half);
    let (nx, ny, s) = (spec.nx, spec.ny, spec.inv_h2);
    let mut rows = Vec::with_capacity(nx * ny);
    for ix in 0..nx {
        for iy in 0..ny {
            let k = ix * ny + iy;
            let sxx = (cpx[ix].0 + cmx[ix].0, cpx[ix].1 + cmx[ix].1);
            let syy = (cpy[iy].0 + cmy[iy].0, cpy[iy].1 + cmy[iy].1);
            let t = (sxx.0 + syy.0, sxx.1 + syy.1);
            let mut row = vec![(k, t.0 * s - spec.omega_sq, t.1 * s)];
            let mut off = |c: usize, v: (f64, f64)| row.push((c, -(v.0 * s), -(v.1 * s)));
            if ix > 0 {
                off(k - ny, cmx[ix]);
            }
            if ix + 1 < nx {
                off(k + ny, cpx[ix]);
            }
            if iy > 0 {
                off(k - 1, cmy[iy]);
            }
            if iy + 1 < ny {
                off(k + 1, cpy[iy]);
            }
            for &(_, re, im) in &row {
                if !(re.is_finite() && im.is_finite()) {
                    return Err(CertError::Numerical(
                        "overflow in the Helmholtz operator".into(),
                    ));
                }
            }
            rows.push(row);
        }
    }
    Ok(rows)
}
