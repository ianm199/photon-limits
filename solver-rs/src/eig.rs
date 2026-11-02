//! Smallest eigenpair of one block of S(w), in f64.
//!
//! Blocks up to `DENSE_MAX` are formed dense and handed to faer's
//! self-adjoint eigensolver. Larger blocks use Lanczos with full
//! reorthogonalization on the f64 product S·x. A Hermitian block is treated
//! as the real-linear operator on ℝ²ⁿ, which has the same spectrum with
//! doubled multiplicity, so one real Lanczos serves both kinds.

use faer::{Mat, Side, c64};
use serde::Serialize;

use crate::error::SolverError;
use crate::layout::BlockKind;
use crate::operator::SparseOperator;
use crate::profile::{Kernel, Profile};
use crate::rng::Rng;
use crate::scalar::Real;
use crate::types::BlockIdx;

pub const DENSE_MAX: usize = 1024;
const LANCZOS_STEPS: usize = 300;
/// Lanczos stops once the Ritz residual is below EIG_TOL·‖S‖_F.
const EIG_TOL: f64 = 1e-13;

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct EigPair {
    /// Smallest eigenvalue in solver units (block mult included).
    pub value: f64,
    /// Unit eigenvector: length n, or 2n interleaved (re, im) for Hermitian.
    #[serde(skip)]
    pub vector: Vec<f64>,
    /// ‖S x − λ x‖₂ for the returned pair.
    pub residual: f64,
    pub method: &'static str,
    /// Iterations of an iterative method (0 for direct ones).
    pub iters: usize,
}

pub(crate) fn min_eig<T: Real>(
    op: &SparseOperator<T>,
    w: &[f64],
    b: BlockIdx,
    prof: &mut Profile,
) -> Result<EigPair, SolverError> {
    let bd = &op.blocks[b.get()];
    let n = bd.n;
    let (sre, sim) = op.block_s_f64(w, b);
    let nnz = bd.adj_col.len() as u64;
    match bd.kind {
        BlockKind::Lp => prof.run(Kernel::Eig, n as u64, || {
            let mut diag = vec![0.0; n];
            for (p, &r) in bd.pat_rows.iter().enumerate() {
                diag[r as usize] = sre[p];
            }
            let mut best = 0;
            for (i, &d) in diag.iter().enumerate() {
                if d < diag[best] {
                    best = i;
                }
            }
            let mut vector = vec![0.0; n];
            vector[best] = 1.0;
            Ok(EigPair { value: diag[best], vector, residual: 0.0, method: "lp-diagonal", iters: 0 })
        }),
        BlockKind::Sym if n <= DENSE_MAX => prof.run(Kernel::Eig, 9 * (n as u64).pow(3), || {
            let mut m = Mat::<f64>::zeros(n, n);
            for (p, (&r, &c)) in bd.pat_rows.iter().zip(&bd.pat_cols).enumerate() {
                m[(r as usize, c as usize)] = sre[p];
                m[(c as usize, r as usize)] = sre[p];
            }
            let e = m
                .self_adjoint_eigen(Side::Lower)
                .map_err(|e| SolverError::Eig { block: b.get() + 1, msg: format!("{e:?}") })?;
            let value = e.S().column_vector()[0];
            let vector: Vec<f64> = e.U().col(0).iter().copied().collect();
            let residual = residual_of(bd, &sre, &sim, &vector, value);
            Ok(EigPair { value, vector, residual, method: "dense-faer", iters: 0 })
        }),
        BlockKind::Herm if n <= DENSE_MAX => prof.run(Kernel::Eig, 36 * (n as u64).pow(3), || {
            let mut m = Mat::<c64>::zeros(n, n);
            for (p, (&r, &c)) in bd.pat_rows.iter().zip(&bd.pat_cols).enumerate() {
                m[(r as usize, c as usize)] = c64::new(sre[p], sim[p]);
                m[(c as usize, r as usize)] = c64::new(sre[p], -sim[p]);
            }
            let e = m
                .self_adjoint_eigen(Side::Lower)
                .map_err(|e| SolverError::Eig { block: b.get() + 1, msg: format!("{e:?}") })?;
            let value = e.S().column_vector()[0].re;
            let mut vector = Vec::with_capacity(2 * n);
            for z in e.U().col(0).iter() {
                vector.push(z.re);
                vector.push(z.im);
            }
            let residual = residual_of(bd, &sre, &sim, &vector, value);
            Ok(EigPair { value, vector, residual, method: "dense-faer", iters: 0 })
        }),
        _ => {
            let herm = bd.kind == BlockKind::Herm;
            let dim = if herm { 2 * n } else { n };
            let warm = op.eig_warm.lock().map(|g| g[b.get()].clone()).unwrap_or_default();
            let threads = op.eig_threads.max(1);
            // Dense when the pattern covers a quarter of the upper triangle.
            let dense = 4 * bd.pat_rows.len() >= n * (n + 1) / 2;
            let frob = bd
                .pat_rows
                .iter()
                .zip(&bd.pat_cols)
                .enumerate()
                .map(|(p, (r, c))| (if r == c { 1.0 } else { 2.0 }) * (sre[p] * sre[p] + if herm { sim[p] * sim[p] } else { 0.0 }))
                .sum::<f64>()
                .sqrt()
                * if herm { std::f64::consts::SQRT_2 } else { 1.0 };
            let t0 = std::time::Instant::now();
            let steps = LANCZOS_STEPS.min(dim);
            let seed = 0x5eed_0000 + b.get() as u64;
            let mut e = if dense {
                let s = dense_real(bd, &sre, &sim, dim);
                let mut x = Mat::<f64>::zeros(dim, 1);
                lanczos_matvec(dim, steps, EIG_TOL * frob, seed, warm.as_deref(), |xin, yout| {
                    x.col_as_slice_mut(0).copy_from_slice(xin);
                    yout.copy_from_slice(dense_apply(&s, &x, threads).col_as_slice(0));
                    Ok(())
                })?
            } else {
                lanczos_matvec(dim, steps, EIG_TOL * frob, seed, warm.as_deref(), |xin, yout| {
                    matvec(bd, &sre, &sim, xin, yout);
                    Ok(())
                })?
            };
            e.method = if dense { "lanczos-dense" } else { "lanczos" };
            let per = if dense { 2 * (dim * dim) as u64 } else if herm { 8 * nnz } else { 2 * nnz };
            prof.calls[Kernel::Eig as usize] += 1;
            prof.nanos[Kernel::Eig as usize] += t0.elapsed().as_nanos() as u64;
            prof.flops[Kernel::Eig as usize] += (e.iters as u64 + 1) * (per + 4 * (e.iters as u64) * dim as u64);
            if let Ok(mut g) = op.eig_warm.lock() {
                g[b.get()] = Some(e.vector.clone());
            }
            Ok(e)
        }
    }
}

fn matvec(bd: &crate::operator::BlockData, sre: &[f64], sim: &[f64], x: &[f64], y: &mut [f64]) {
    let herm = bd.kind == BlockKind::Herm;
    for i in 0..bd.n {
        let (mut yr, mut yi) = (0.0, 0.0);
        for k in bd.adj_ptr[i]..bd.adj_ptr[i + 1] {
            let c = bd.adj_col[k] as usize;
            let p = bd.adj_pat[k] as usize;
            if herm {
                let sr = sre[p];
                let si = if bd.adj_conj[k] { -sim[p] } else { sim[p] };
                let (xr, xi) = (x[2 * c], x[2 * c + 1]);
                yr += sr * xr - si * xi;
                yi += sr * xi + si * xr;
            } else {
                yr += sre[p] * x[c];
            }
        }
        if herm {
            y[2 * i] = yr;
            y[2 * i + 1] = yi;
        } else {
            y[i] = yr;
        }
    }
}

fn residual_of(bd: &crate::operator::BlockData, sre: &[f64], sim: &[f64], x: &[f64], lam: f64) -> f64 {
    let mut y = vec![0.0; x.len()];
    matvec(bd, sre, sim, x, &mut y);
    y.iter().zip(x).map(|(a, b)| (a - lam * b).powi(2)).sum::<f64>().sqrt()
}

fn lanczos(
    bd: &crate::operator::BlockData,
    sre: &[f64],
    sim: &[f64],
    dim: usize,
    steps: usize,
    b: BlockIdx,
) -> Result<EigPair, SolverError> {
    let mut rng = Rng::new(0x5eed_0000 + b.get() as u64);
    let mut q: Vec<Vec<f64>> = Vec::with_capacity(steps);
    let mut v: Vec<f64> = (0..dim).map(|_| rng.normal()).collect();
    let nv = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    v.iter_mut().for_each(|x| *x /= nv);
    let (mut alpha, mut beta) = (Vec::with_capacity(steps), Vec::with_capacity(steps));
    let mut w = vec![0.0; dim];
    for _ in 0..steps {
        matvec(bd, sre, sim, &v, &mut w);
        let a = dot(&w, &v);
        alpha.push(a);
        q.push(v.clone());
        for qj in &q {
            let c = dot(&w, qj);
            w.iter_mut().zip(qj).for_each(|(wi, qi)| *wi -= c * qi);
        }
        let bn = dot(&w, &w).sqrt();
        if bn < 1e-13 * (1.0 + a.abs()) {
            break;
        }
        beta.push(bn);
        v = w.iter().map(|x| x / bn).collect();
    }
    let k = alpha.len();
    let mut t = Mat::<f64>::zeros(k, k);
    for i in 0..k {
        t[(i, i)] = alpha[i];
        if i + 1 < k {
            t[(i, i + 1)] = beta[i];
            t[(i + 1, i)] = beta[i];
        }
    }
    let e = t
        .self_adjoint_eigen(Side::Lower)
        .map_err(|e| SolverError::Eig { block: b.get() + 1, msg: format!("{e:?}") })?;
    let value = e.S().column_vector()[0];
    let s = e.U().col(0);
    let mut x = vec![0.0; dim];
    for (j, qj) in q.iter().enumerate() {
        let c = s[j];
        x.iter_mut().zip(qj).for_each(|(xi, qi)| *xi += c * qi);
    }
    let nx = dot(&x, &x).sqrt();
    if nx > 0.0 {
        x.iter_mut().for_each(|xi| *xi /= nx);
    }
    let residual = residual_of(bd, sre, sim, &x, value);
    Ok(EigPair { value, vector: x, residual, method: "lanczos", iters: 0 })
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Lanczos on block b regardless of its size.
pub fn min_eig_lanczos<T: Real>(op: &SparseOperator<T>, w: &[f64], b: BlockIdx) -> Result<EigPair, SolverError> {
    let bd = &op.blocks[b.get()];
    let (sre, sim) = op.block_s_f64(w, b);
    let dim = if bd.kind == BlockKind::Herm { 2 * bd.n } else { bd.n };
    lanczos(bd, &sre, &sim, dim, LANCZOS_STEPS.min(dim), b)
}

/// The k eigenvectors of a dense-eligible SDP block of S(w) with the
/// smallest eigenvalues, ascending. None for LP blocks and blocks above
/// `DENSE_MAX`.
pub(crate) fn smallest_eigvecs<T: Real>(
    op: &SparseOperator<T>,
    w: &[f64],
    b: BlockIdx,
    k: usize,
    prof: &mut Profile,
) -> Result<Option<Vec<Vec<f64>>>, SolverError> {
    let bd = &op.blocks[b.get()];
    let n = bd.n;
    if bd.kind == BlockKind::Lp || n > DENSE_MAX {
        return Ok(None);
    }
    let (sre, sim) = op.block_s_f64(w, b);
    let k = k.min(n);
    match bd.kind {
        BlockKind::Herm => prof.run(Kernel::Eig, 36 * (n as u64).pow(3), || {
            let mut m = Mat::<c64>::zeros(n, n);
            for (p, (&r, &c)) in bd.pat_rows.iter().zip(&bd.pat_cols).enumerate() {
                m[(r as usize, c as usize)] = c64::new(sre[p], sim[p]);
                m[(c as usize, r as usize)] = c64::new(sre[p], -sim[p]);
            }
            let e = m
                .self_adjoint_eigen(Side::Lower)
                .map_err(|e| SolverError::Eig { block: b.get() + 1, msg: format!("{e:?}") })?;
            Ok(Some(
                (0..k)
                    .map(|j| e.U().col(j).iter().flat_map(|z| [z.re, z.im]).collect())
                    .collect(),
            ))
        }),
        _ => prof.run(Kernel::Eig, 9 * (n as u64).pow(3), || {
            let mut m = Mat::<f64>::zeros(n, n);
            for (p, (&r, &c)) in bd.pat_rows.iter().zip(&bd.pat_cols).enumerate() {
                m[(r as usize, c as usize)] = sre[p];
                m[(c as usize, r as usize)] = sre[p];
            }
            let e = m
                .self_adjoint_eigen(Side::Lower)
                .map_err(|e| SolverError::Eig { block: b.get() + 1, msg: format!("{e:?}") })?;
            Ok(Some((0..k).map(|j| e.U().col(j).iter().copied().collect()).collect()))
        }),
    }
}

/// Smallest eigenpair of a symmetric operator given only y = A x, by Lanczos
/// with full reorthogonalization from a fixed-seed start vector. Stops early
/// when the Ritz residual falls below `tol`·(1 + |θ|).
pub fn lanczos_matvec(
    dim: usize,
    steps: usize,
    tol: f64,
    seed: u64,
    start: Option<&[f64]>,
    mut matvec: impl FnMut(&[f64], &mut [f64]) -> Result<(), SolverError>,
) -> Result<EigPair, SolverError> {
    let steps = steps.min(dim).max(1);
    let mut rng = Rng::new(seed);
    // A warm start keeps a small random component so the Krylov space is
    // never confined to an invariant subspace.
    let mut v: Vec<f64> = match start {
        Some(s) if s.len() == dim && dot(s, s) > 0.0 => {
            let ns = dot(s, s).sqrt();
            s.iter().map(|x| x / ns + 1e-6 * rng.normal() / (dim as f64).sqrt()).collect()
        }
        _ => (0..dim).map(|_| rng.normal()).collect(),
    };
    let nv = dot(&v, &v).sqrt();
    v.iter_mut().for_each(|x| *x /= nv);
    let mut q: Vec<Vec<f64>> = Vec::with_capacity(steps);
    let (mut alpha, mut beta) = (Vec::with_capacity(steps), Vec::with_capacity(steps));
    let mut w = vec![0.0; dim];
    let mut ritz: Option<(f64, Vec<f64>)> = None;
    for step in 0..steps {
        matvec(&v, &mut w)?;
        let a = dot(&w, &v);
        alpha.push(a);
        q.push(v.clone());
        for qj in &q {
            let c = dot(&w, qj);
            w.iter_mut().zip(qj).for_each(|(wi, qi)| *wi -= c * qi);
        }
        let bn = dot(&w, &w).sqrt();
        // Ritz pair of the current tridiagonal every 10 steps and at the end.
        let last = step + 1 == steps || bn < 1e-13 * (1.0 + a.abs());
        if last || (step + 1) % 10 == 0 {
            let k = alpha.len();
            let mut t = Mat::<f64>::zeros(k, k);
            for i in 0..k {
                t[(i, i)] = alpha[i];
                if i + 1 < k {
                    t[(i, i + 1)] = beta[i];
                    t[(i + 1, i)] = beta[i];
                }
            }
            let e = t.self_adjoint_eigen(Side::Lower).map_err(|e| SolverError::Eig { block: 1, msg: format!("{e:?}") })?;
            let theta = e.S().column_vector()[0];
            let s_last = e.U()[(k - 1, 0)];
            let res = (bn * s_last).abs();
            let s: Vec<f64> = e.U().col(0).iter().copied().collect();
            ritz = Some((theta, s));
            if last || res <= tol * (1.0 + theta.abs()) {
                break;
            }
        }
        beta.push(bn);
        v = w.iter().map(|x| x / bn).collect();
    }
    let (value, s) = ritz.ok_or_else(|| SolverError::Eig { block: 1, msg: "no Lanczos step ran".into() })?;
    let mut x = vec![0.0; dim];
    for (j, qj) in q.iter().enumerate().take(s.len()) {
        x.iter_mut().zip(qj).for_each(|(xi, qi)| *xi += s[j] * qi);
    }
    let nx = dot(&x, &x).sqrt();
    if nx > 0.0 {
        x.iter_mut().for_each(|xi| *xi /= nx);
    }
    matvec(&x, &mut w)?;
    let residual = w.iter().zip(&x).map(|(a, b)| (a - value * b).powi(2)).sum::<f64>().sqrt();
    Ok(EigPair { value, vector: x, residual, method: "lanczos-matvec", iters: alpha.len() })
}

/// Row-tile width of the threaded dense products. Fixed, so results do not
/// depend on the thread count.
const ROW_TILE: usize = 256;

/// Y = S·X for a dense symmetric S, row tiles spread across `threads`.
pub fn dense_apply(s: &Mat<f64>, x: &Mat<f64>, threads: usize) -> Mat<f64> {
    let n = s.nrows();
    let starts: Vec<usize> = (0..n).step_by(ROW_TILE).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let parts: Vec<(usize, Mat<f64>)> = std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads.clamp(1, starts.len().max(1)))
            .map(|_| {
                let (starts, next) = (&starts, &next);
                sc.spawn(move || {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&r0) = starts.get(i) else { break };
                        let h = ROW_TILE.min(n - r0);
                        let mut o = Mat::<f64>::zeros(h, x.ncols());
                        faer::linalg::matmul::matmul(o.as_mut(), faer::Accum::Replace, s.as_ref().subrows(r0, h), x.as_ref(), 1.0, faer::Par::Seq);
                        mine.push((r0, o));
                    }
                    mine
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap_or_default()).collect()
    });
    let mut y = Mat::<f64>::zeros(n, x.ncols());
    for (r0, o) in parts {
        y.as_mut().subrows_mut(r0, o.nrows()).copy_from(o.as_ref());
    }
    y
}

/// Block b of S as a dense real matrix: Sym as is, Herm as the real-linear
/// map on interleaved (re, im) coordinates.
fn dense_real(bd: &crate::operator::BlockData, sre: &[f64], sim: &[f64], dim: usize) -> Mat<f64> {
    let mut m = Mat::<f64>::zeros(dim, dim);
    let herm = bd.kind == BlockKind::Herm;
    for (p, (&r, &c)) in bd.pat_rows.iter().zip(&bd.pat_cols).enumerate() {
        let (r, c) = (r as usize, c as usize);
        if herm {
            let (sr, si) = (sre[p], sim[p]);
            m[(2 * r, 2 * c)] = sr;
            m[(2 * r, 2 * c + 1)] = -si;
            m[(2 * r + 1, 2 * c)] = si;
            m[(2 * r + 1, 2 * c + 1)] = sr;
            m[(2 * c, 2 * r)] = sr;
            m[(2 * c, 2 * r + 1)] = si;
            m[(2 * c + 1, 2 * r)] = -si;
            m[(2 * c + 1, 2 * r + 1)] = sr;
        } else {
            m[(r, c)] = sre[p];
            m[(c, r)] = sre[p];
        }
    }
    m
}

/// Smallest eigenvalue of block b of S(w) from a full dense eigendecomposition,
/// at any size (reference for tests and benchmarks).
pub fn min_eig_dense<T: Real>(op: &SparseOperator<T>, w: &[f64], b: BlockIdx) -> Result<f64, SolverError> {
    Ok(dense_smallest(op, w, b)?)
}

fn dense_smallest<T: Real>(op: &SparseOperator<T>, w: &[f64], b: BlockIdx) -> Result<f64, SolverError> {
    let bd = &op.blocks[b.get()];
    let dim = if bd.kind == BlockKind::Herm { 2 * bd.n } else { bd.n };
    let (sre, sim) = op.block_s_f64(w, b);
    let m = dense_real(bd, &sre, &sim, dim);
    let e = m.self_adjoint_eigen(Side::Lower).map_err(|e| SolverError::Eig { block: b.get() + 1, msg: format!("{e:?}") })?;
    Ok(e.S().column_vector()[0])
}
