//! Matrix-free Green's-function operator for the g1 mode-converter family.
//!
//! The builder forms the integral-equation matrix on every pixel with
//! nonzero contrast plus the target line,
//!   M_pq = k² K(p − q) contrast_q + [p ∉ design] δ_pq,
//! with K the translation-invariant 2D kernel on the uniform grid, then
//! eliminates every non-design pixel o (waveguide and target):
//!   G_design = M_dd − M_do M_oo⁻¹ M_od,   G_target = W_t (−M_oo⁻¹ M_od)_t,
//!   b_design = s (b_d − M_do M_oo⁻¹ b_o),  b_target = s W_t (M_oo⁻¹ b_o)_t.
//! Here every block product is one FFT convolution on the zero-padded grid,
//! and M_oo⁻¹ is a dense LU while |o| is small, restarted GMRES otherwise.
//! Grid points are column-major (index = row + col · rows), as in the builder.

use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use faer::linalg::solvers::{PartialPivLu, Solve};
use faer::{Mat, c64};
use rustfft::{Fft, FftPlanner};
use serde_json::Value;

use crate::error::SolverError;

/// The exported problem description (see scripts/export_green.py).
#[derive(Clone, Debug)]
pub struct GreenData {
    pub rows: usize,
    pub cols: usize,
    pub k: f64,
    pub contrast: Vec<f64>,
    pub input: Vec<c64>,
    pub design: Vec<usize>,
    pub target: Vec<usize>,
    pub c: Vec<c64>,
    pub wt: Vec<f64>,
    pub b_scale: f64,
    pub b_factor: f64,
    pub trace_bound: f64,
    /// K(dr, dc) at [(dr + rows − 1) · (2·cols − 1) + dc + cols − 1].
    pub kernel: Vec<c64>,
}

fn bad(msg: impl Into<String>) -> SolverError {
    SolverError::Meta(msg.into())
}

fn read_f64(path: &Path, n: usize) -> Result<Vec<f64>, SolverError> {
    let b = std::fs::read(path).map_err(|e| SolverError::io(path, e))?;
    if b.len() != 8 * n {
        return Err(bad(format!("{}: {} bytes, expected {}", path.display(), b.len(), 8 * n)));
    }
    Ok(b.chunks_exact(8)
        .map(|c| f64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]))
        .collect())
}

pub fn read_c64(path: &Path, n: usize) -> Result<Vec<c64>, SolverError> {
    let v = read_f64(path, 2 * n)?;
    Ok(v.chunks_exact(2).map(|p| c64::new(p[0], p[1])).collect())
}

impl GreenData {
    pub fn load(dir: &Path) -> Result<Self, SolverError> {
        let mp = dir.join("meta.json");
        let m: Value = serde_json::from_slice(&std::fs::read(&mp).map_err(|e| SolverError::io(&mp, e))?)
            .map_err(|e| bad(format!("{}: {e}", mp.display())))?;
        let num = |k: &str| m.get(k).and_then(Value::as_f64).ok_or_else(|| bad(format!("meta.{k} missing")));
        let idx = |k: &str| -> Result<Vec<usize>, SolverError> {
            m.get(k)
                .and_then(Value::as_array)
                .ok_or_else(|| bad(format!("meta.{k} missing")))?
                .iter()
                .map(|v| v.as_u64().map(|x| x as usize).ok_or_else(|| bad(format!("meta.{k} entry"))))
                .collect()
        };
        let dims = idx("dims")?;
        let (rows, cols) = match dims[..] {
            [r, c] if r > 0 && c > 0 => (r, c),
            _ => return Err(bad("meta.dims must be [rows, cols]")),
        };
        let n = rows * cols;
        let design = idx("design_mask")?;
        let target = idx("target_mask")?;
        if design.iter().chain(&target).any(|&p| p >= n) {
            return Err(bad("design or target index outside the grid"));
        }
        let nt = target.len();
        Ok(GreenData {
            rows,
            cols,
            k: num("k")?,
            contrast: read_f64(&dir.join("contrast.bin"), n)?,
            input: read_c64(&dir.join("input.bin"), n)?,
            design,
            target,
            c: read_c64(&dir.join("c.bin"), nt)?,
            wt: read_f64(&dir.join("wt.bin"), nt)?,
            b_scale: num("b_scale")?,
            b_factor: num("b_factor")?,
            trace_bound: num("trace_bound")?,
            kernel: read_c64(&dir.join("kernel.bin"), (2 * rows - 1) * (2 * cols - 1))?,
        })
    }

    fn kern(&self, p: usize, q: usize) -> c64 {
        let (rp, cp) = (p % self.rows, p / self.rows);
        let (rq, cq) = (q % self.rows, q / self.rows);
        let dr = rp + self.rows - 1 - rq;
        let dc = cp + self.cols - 1 - cq;
        self.kernel[dr * (2 * self.cols - 1) + dc]
    }
}

/// Smallest 2·3·5-smooth integer ≥ n.
fn smooth(n: usize) -> usize {
    let mut m = n.max(1);
    loop {
        let mut x = m;
        for p in [2, 3, 5] {
            while x % p == 0 {
                x /= p;
            }
        }
        if x == 1 {
            return m;
        }
        m += 1;
    }
}

/// Linear 2D convolution with the kernel on the grid via a padded FFT.
pub struct Conv {
    rows: usize,
    cols: usize,
    nr: usize,
    nc: usize,
    /// FFT of the padded kernel, stored transposed (nc × nr).
    kfft: Vec<c64>,
    row_fwd: Arc<dyn Fft<f64>>,
    row_inv: Arc<dyn Fft<f64>>,
    col_fwd: Arc<dyn Fft<f64>>,
    col_inv: Arc<dyn Fft<f64>>,
}

impl Conv {
    fn new(d: &GreenData) -> Self {
        let (rows, cols) = (d.rows, d.cols);
        let (nr, nc) = (smooth(2 * rows - 1), smooth(2 * cols - 1));
        let mut planner = FftPlanner::<f64>::new();
        let row_fwd = planner.plan_fft_forward(nc);
        let row_inv = planner.plan_fft_inverse(nc);
        let col_fwd = planner.plan_fft_forward(nr);
        let col_inv = planner.plan_fft_inverse(nr);
        let mut conv = Conv { rows, cols, nr, nc, kfft: Vec::new(), row_fwd, row_inv, col_fwd, col_inv };
        let mut buf = vec![c64::new(0.0, 0.0); nr * nc];
        let kw = 2 * cols - 1;
        for dr in 0..(2 * rows - 1) {
            for dc in 0..kw {
                let r = (dr + nr - (rows - 1)) % nr;
                let c = (dc + nc - (cols - 1)) % nc;
                buf[r * nc + c] = d.kernel[dr * kw + dc];
            }
        }
        conv.kfft = conv.forward(buf);
        conv
    }

    /// Row-major nr×nc buffer → transposed spectrum (nc × nr).
    fn forward(&self, mut buf: Vec<c64>) -> Vec<c64> {
        self.row_fwd.process(&mut buf);
        let mut t = vec![c64::new(0.0, 0.0); self.nr * self.nc];
        for r in 0..self.nr {
            for c in 0..self.nc {
                t[c * self.nr + r] = buf[r * self.nc + c];
            }
        }
        self.col_fwd.process(&mut t);
        t
    }

    fn inverse(&self, mut t: Vec<c64>) -> Vec<c64> {
        self.col_inv.process(&mut t);
        let mut buf = vec![c64::new(0.0, 0.0); self.nr * self.nc];
        for c in 0..self.nc {
            for r in 0..self.nr {
                buf[r * self.nc + c] = t[c * self.nr + r];
            }
        }
        self.row_inv.process(&mut buf);
        let s = 1.0 / (self.nr * self.nc) as f64;
        buf.iter_mut().for_each(|x| *x *= s);
        buf
    }

    /// y = K * x over the grid (both column-major, length rows·cols).
    pub fn apply(&self, x: &[c64]) -> Vec<c64> {
        let mut buf = vec![c64::new(0.0, 0.0); self.nr * self.nc];
        for c in 0..self.cols {
            for r in 0..self.rows {
                buf[r * self.nc + c] = x[r + c * self.rows];
            }
        }
        let mut t = self.forward(buf);
        for (a, k) in t.iter_mut().zip(&self.kfft) {
            *a *= *k;
        }
        let buf = self.inverse(t);
        let mut y = vec![c64::new(0.0, 0.0); self.rows * self.cols];
        for c in 0..self.cols {
            for r in 0..self.rows {
                y[r + c * self.rows] = buf[r * self.nc + c];
            }
        }
        y
    }

    pub fn flops(&self) -> u64 {
        // Two 2D FFTs of nr·nc points, about 5 N log2 N real flops each.
        let n = (self.nr * self.nc) as f64;
        (2.0 * 5.0 * n * n.log2()) as u64
    }

    pub fn padded(&self) -> (usize, usize) {
        (self.nr, self.nc)
    }
}

enum Background {
    Lu(PartialPivLu<c64>),
    Gmres,
}

/// Counters for the background solves, read by the operator's profile.
#[derive(Clone, Debug, Default)]
pub struct SolveStats {
    pub solves: u64,
    pub gmres_iters: u64,
    pub convs: u64,
}

#[derive(Debug, Default)]
struct Counters {
    solves: AtomicU64,
    gmres_iters: AtomicU64,
    convs: AtomicU64,
}

pub struct GreenOp {
    pub data: GreenData,
    pub conv: Conv,
    k2: f64,
    /// Grid indices of the eliminated pixels (nonzero contrast or target, not design).
    other: Vec<usize>,
    /// Position in `other` of each target pixel, in target order.
    target_in_other: Vec<usize>,
    bg: Background,
    pub bd: Vec<c64>,
    pub bt: Vec<c64>,
    pub gmres_tol: f64,
    stats: Counters,
    /// Worker threads for batched applies; columns are independent, so the
    /// result does not depend on this.
    pub threads: usize,
}

/// Background systems up to this size are factored densely.
pub const LU_MAX: usize = 4000;

fn zero() -> c64 {
    c64::new(0.0, 0.0)
}

impl GreenOp {
    pub fn new(data: GreenData) -> Result<Self, SolverError> {
        Self::with_lu_max(data, LU_MAX)
    }

    /// As `new`, factoring the background densely only when |o| ≤ lu_max.
    pub fn with_lu_max(data: GreenData, lu_max: usize) -> Result<Self, SolverError> {
        let n = data.rows * data.cols;
        let mut is_design = vec![false; n];
        data.design.iter().for_each(|&p| is_design[p] = true);
        let mut is_target = vec![false; n];
        data.target.iter().for_each(|&p| is_target[p] = true);
        if data.design.iter().any(|&p| is_target[p]) {
            return Err(bad("design and target overlap"));
        }
        let other: Vec<usize> =
            (0..n).filter(|&p| !is_design[p] && (data.contrast[p] != 0.0 || is_target[p])).collect();
        let mut pos = vec![usize::MAX; n];
        other.iter().enumerate().for_each(|(i, &p)| pos[p] = i);
        let target_in_other: Vec<usize> = data.target.iter().map(|&p| pos[p]).collect();
        let conv = Conv::new(&data);
        let k2 = data.k * data.k;
        let bg = if other.len() <= lu_max {
            let no = other.len();
            let mut m = Mat::<c64>::zeros(no, no);
            for j in 0..no {
                let cj = data.contrast[other[j]] * k2;
                for i in 0..no {
                    m[(i, j)] = data.kern(other[i], other[j]) * cj;
                }
                m[(j, j)] += c64::new(1.0, 0.0);
            }
            Background::Lu(m.partial_piv_lu())
        } else {
            Background::Gmres
        };
        let mut op = GreenOp {
            data,
            conv,
            k2,
            other,
            target_in_other,
            bg,
            bd: Vec::new(),
            bt: Vec::new(),
            gmres_tol: 1e-13,
            stats: Default::default(),
            threads: 1,
        };
        // b_design = s (b_d − M_do M_oo⁻¹ b_o), b_target = s W_t (M_oo⁻¹ b_o)_t.
        let bo: Vec<c64> = op.other.iter().map(|&p| op.data.input[p]).collect();
        let uo = op.solve(&bo, false)?;
        let mdo = op.m_from_other(&uo);
        let s = op.data.b_scale;
        op.bd = op.data.design.iter().zip(&mdo).map(|(&p, m)| (op.data.input[p] - m) * s).collect();
        op.bt = op.target_in_other.iter().zip(&op.data.wt).map(|(&i, &w)| uo[i] * w * s).collect();
        Ok(op)
    }

    pub fn n_design(&self) -> usize {
        self.data.design.len()
    }
    pub fn n_target(&self) -> usize {
        self.data.target.len()
    }
    pub fn n_other(&self) -> usize {
        self.other.len()
    }
    pub fn uses_lu(&self) -> bool {
        matches!(self.bg, Background::Lu(_))
    }

    fn convolve(&self, x: &[c64]) -> Vec<c64> {
        self.stats.convs.fetch_add(1, Ordering::Relaxed);
        self.conv.apply(x)
    }

    /// k² K * (contrast ∘ x) for x given on `idx`; returns the full grid.
    fn m_cols(&self, idx: &[usize], x: &[c64]) -> Vec<c64> {
        let mut g = vec![zero(); self.data.rows * self.data.cols];
        for (&p, &v) in idx.iter().zip(x) {
            g[p] = v * (self.data.contrast[p] * self.k2);
        }
        self.convolve(&g)
    }

    /// k² K * x for x given on `idx`; returns the full grid (Mᵀ before the contrast factor).
    fn mt_cols(&self, idx: &[usize], x: &[c64]) -> Vec<c64> {
        let mut g = vec![zero(); self.data.rows * self.data.cols];
        for (&p, &v) in idx.iter().zip(x) {
            g[p] = v * self.k2;
        }
        self.convolve(&g)
    }

    /// M_do u for u on `other`, read at the design pixels.
    fn m_from_other(&self, u: &[c64]) -> Vec<c64> {
        let y = self.m_cols(&self.other, u);
        self.data.design.iter().map(|&p| y[p]).collect()
    }

    /// M_oo x (or M_ooᵀ x).
    fn m_oo(&self, x: &[c64], transpose: bool) -> Vec<c64> {
        if transpose {
            let y = self.mt_cols(&self.other, x);
            self.other.iter().zip(x).map(|(&p, &v)| y[p] * self.data.contrast[p] + v).collect()
        } else {
            let y = self.m_cols(&self.other, x);
            self.other.iter().zip(x).map(|(&p, &v)| y[p] + v).collect()
        }
    }

    /// Solves M_oo u = b (or M_ooᵀ u = b).
    fn solve(&self, b: &[c64], transpose: bool) -> Result<Vec<c64>, SolverError> {
        self.stats.solves.fetch_add(1, Ordering::Relaxed);
        match &self.bg {
            Background::Lu(lu) => {
                let rhs = Mat::<c64>::from_fn(b.len(), 1, |i, _| b[i]);
                let x = if transpose { lu.solve_transpose(&rhs) } else { lu.solve(&rhs) };
                Ok((0..b.len()).map(|i| x[(i, 0)]).collect())
            }
            Background::Gmres => self.gmres(b, transpose),

        }
    }

    fn gmres(&self, b: &[c64], transpose: bool) -> Result<Vec<c64>, SolverError> {
        let n = b.len();
        let restart = 80;
        let max_restarts = 50;
        let bn = norm(b);
        let mut x = vec![zero(); n];
        if bn == 0.0 {
            return Ok(x);
        }
        for _ in 0..max_restarts {
            let ax = self.m_oo(&x, transpose);
            let r: Vec<c64> = b.iter().zip(&ax).map(|(a, c)| a - c).collect();
            let beta = norm(&r);
            if beta <= self.gmres_tol * bn {
                return Ok(x);
            }
            let mut v: Vec<Vec<c64>> = vec![r.iter().map(|z| z / beta).collect()];
            let mut h = vec![vec![zero(); restart]; restart + 1];
            let (mut cs, mut sn) = (vec![zero(); restart], vec![zero(); restart]);
            let mut g = vec![zero(); restart + 1];
            g[0] = c64::new(beta, 0.0);
            let mut kdone = 0;
            for j in 0..restart {
                let mut w = self.m_oo(&v[j], transpose);
                self.stats.gmres_iters.fetch_add(1, Ordering::Relaxed);
                for i in 0..=j {
                    let hij = dotc(&v[i], &w);
                    h[i][j] = hij;
                    w.iter_mut().zip(&v[i]).for_each(|(a, b)| *a -= hij * b);
                }
                let hn = norm(&w);
                h[j + 1][j] = c64::new(hn, 0.0);
                for i in 0..j {
                    let t = cs[i].conj() * h[i][j] + sn[i].conj() * h[i + 1][j];
                    h[i + 1][j] = -sn[i] * h[i][j] + cs[i] * h[i + 1][j];
                    h[i][j] = t;
                }
                let (a, bb) = (h[j][j], h[j + 1][j]);
                let den = (a.norm_sqr() + bb.norm_sqr()).sqrt();
                if den == 0.0 {
                    return Err(SolverError::Numerical("GMRES breakdown in the background solve".into()));
                }
                cs[j] = a / den;
                sn[j] = bb / den;
                h[j][j] = c64::new(den, 0.0);
                h[j + 1][j] = zero();
                g[j + 1] = -sn[j] * g[j];
                g[j] = cs[j].conj() * g[j];
                kdone = j + 1;
                if g[j + 1].norm() <= self.gmres_tol * bn || hn == 0.0 {
                    break;
                }
                v.push(w.iter().map(|z| z / hn).collect());
            }
            let mut y = vec![zero(); kdone];
            for i in (0..kdone).rev() {
                let mut s = g[i];
                for l in i + 1..kdone {
                    s -= h[i][l] * y[l];
                }
                y[i] = s / h[i][i];
            }
            for (i, yi) in y.iter().enumerate() {
                x.iter_mut().zip(&v[i]).for_each(|(a, b)| *a += yi * b);
            }
        }
        let ax = self.m_oo(&x, transpose);
        let res = norm(&b.iter().zip(&ax).map(|(a, c)| a - c).collect::<Vec<_>>()) / bn;
        if res <= 1e3 * self.gmres_tol {
            Ok(x)
        } else {
            Err(SolverError::Numerical(format!("GMRES stopped at relative residual {res:.2e}")))
        }
    }

    /// (G_design w, G_target w) from one background solve.
    pub fn forward(&self, w: &[c64]) -> Result<(Vec<c64>, Vec<c64>), SolverError> {
        let y = self.m_cols(&self.data.design, w);
        let rhs: Vec<c64> = self.other.iter().map(|&p| -y[p]).collect();
        let uo = self.solve(&rhs, false)?;
        let y2 = self.m_from_other(&uo);
        let gd = self.data.design.iter().zip(&y2).map(|(&p, a)| y[p] + a).collect();
        let gt = self.target_in_other.iter().zip(&self.data.wt).map(|(&i, &w)| uo[i] * w).collect();
        Ok((gd, gt))
    }

    /// G_designᵀ a + G_targetᵀ b (plain transpose) from one background solve.
    pub fn adjoint(&self, a: &[c64], b: &[c64]) -> Result<Vec<c64>, SolverError> {
        let t = self.mt_cols(&self.data.design, a);
        let mut rhs: Vec<c64> = self.other.iter().map(|&p| t[p] * self.data.contrast[p]).collect();
        for ((&i, &w), &bv) in self.target_in_other.iter().zip(&self.data.wt).zip(b) {
            rhs[i] += bv * w;
        }
        let vo = self.solve(&rhs, true)?;
        let t2 = self.mt_cols(&self.other, &vo);
        Ok(self
            .data
            .design
            .iter()
            .map(|&p| (t[p] - t2[p]) * self.data.contrast[p])
            .collect())
    }

    pub fn take_stats(&self) -> SolveStats {
        SolveStats {
            solves: self.stats.solves.swap(0, Ordering::Relaxed),
            gmres_iters: self.stats.gmres_iters.swap(0, Ordering::Relaxed),
            convs: self.stats.convs.swap(0, Ordering::Relaxed),
        }
    }

    /// Solves M_oo U = B for several right-hand sides (one LU call when factored).
    fn solve_many(&self, bs: &[Vec<c64>], transpose: bool) -> Result<Vec<Vec<c64>>, SolverError> {
        match &self.bg {
            Background::Lu(lu) => {
                self.stats.solves.fetch_add(bs.len() as u64, Ordering::Relaxed);
                let n = self.other.len();
                let rhs = Mat::<c64>::from_fn(n, bs.len(), |i, j| bs[j][i]);
                let x = if transpose { lu.solve_transpose(&rhs) } else { lu.solve(&rhs) };
                Ok((0..bs.len()).map(|j| (0..n).map(|i| x[(i, j)]).collect()).collect())
            }
            Background::Gmres => {
                self.stats.solves.fetch_add(bs.len() as u64, Ordering::Relaxed);
                bs.iter().map(|b| self.gmres(b, transpose)).collect()
            }
        }
    }

    fn forward_chunk(&self, ws: &[Vec<c64>]) -> Result<Vec<(Vec<c64>, Vec<c64>)>, SolverError> {
        let ys: Vec<Vec<c64>> = ws.iter().map(|w| self.m_cols(&self.data.design, w)).collect();
        let rhs: Vec<Vec<c64>> = ys.iter().map(|y| self.other.iter().map(|&p| -y[p]).collect()).collect();
        let us = self.solve_many(&rhs, false)?;
        Ok(ys
            .iter()
            .zip(&us)
            .map(|(y, uo)| {
                let y2 = self.m_from_other(uo);
                let gd = self.data.design.iter().zip(&y2).map(|(&p, a)| y[p] + a).collect();
                let gt = self.target_in_other.iter().zip(&self.data.wt).map(|(&i, &w)| uo[i] * w).collect();
                (gd, gt)
            })
            .collect())
    }

    fn adjoint_chunk(&self, ab: &[(Vec<c64>, Vec<c64>)]) -> Result<Vec<Vec<c64>>, SolverError> {
        let ts: Vec<Vec<c64>> = ab.iter().map(|(a, _)| self.mt_cols(&self.data.design, a)).collect();
        let rhs: Vec<Vec<c64>> = ts
            .iter()
            .zip(ab)
            .map(|(t, (_, b))| {
                let mut r: Vec<c64> = self.other.iter().map(|&p| t[p] * self.data.contrast[p]).collect();
                for ((&i, &w), &bv) in self.target_in_other.iter().zip(&self.data.wt).zip(b) {
                    r[i] += bv * w;
                }
                r
            })
            .collect();
        let vs = self.solve_many(&rhs, true)?;
        Ok(ts
            .iter()
            .zip(&vs)
            .map(|(t, vo)| {
                let t2 = self.mt_cols(&self.other, vo);
                self.data.design.iter().map(|&p| (t[p] - t2[p]) * self.data.contrast[p]).collect()
            })
            .collect())
    }

    fn par<I: Sync, O: Send>(
        &self,
        items: &[I],
        f: impl Fn(&[I]) -> Result<Vec<O>, SolverError> + Sync,
    ) -> Result<Vec<O>, SolverError> {
        let t = self.threads.max(1).min(items.len().max(1));
        if t <= 1 {
            return f(items);
        }
        let chunk = items.len().div_ceil(t);
        let parts: Vec<Result<Vec<O>, SolverError>> = std::thread::scope(|s| {
            let hs: Vec<_> = items.chunks(chunk).map(|c| s.spawn(|| f(c))).collect();
            hs.into_iter()
                .map(|h| h.join().unwrap_or_else(|_| Err(SolverError::Numerical("worker thread panicked".into()))))
                .collect()
        });
        let mut out = Vec::with_capacity(items.len());
        for p in parts {
            out.extend(p?);
        }
        Ok(out)
    }

    /// Batched `forward`: one LU call per worker for its columns.
    pub fn forward_batch(&self, ws: &[Vec<c64>]) -> Result<Vec<(Vec<c64>, Vec<c64>)>, SolverError> {
        self.par(ws, |c| self.forward_chunk(c))
    }

    /// Batched `adjoint` over (a, b) pairs.
    pub fn adjoint_batch(&self, ab: &[(Vec<c64>, Vec<c64>)]) -> Result<Vec<Vec<c64>>, SolverError> {
        self.par(ab, |c| self.adjoint_chunk(c))
    }
}

fn norm(v: &[c64]) -> f64 {
    v.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt()
}

fn dotc(a: &[c64], b: &[c64]) -> c64 {
    a.iter().zip(b).map(|(x, y)| x.conj() * y).sum()
}
