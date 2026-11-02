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
            Ok(EigPair { value: diag[best], vector, residual: 0.0, method: "lp-diagonal" })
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
            Ok(EigPair { value, vector, residual, method: "dense-faer" })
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
            Ok(EigPair { value, vector, residual, method: "dense-faer" })
        }),
        _ => {
            let dim = if bd.kind == BlockKind::Herm { 2 * n } else { n };
            let steps = LANCZOS_STEPS.min(dim);
            let per = if bd.kind == BlockKind::Herm { 8 } else { 2 };
            let flops = steps as u64 * (per * nnz + 4 * (steps as u64) * dim as u64);
            prof.run(Kernel::Eig, flops, || lanczos(bd, &sre, &sim, dim, steps, b))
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
    Ok(EigPair { value, vector: x, residual, method: "lanczos" })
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
    mut matvec: impl FnMut(&[f64], &mut [f64]) -> Result<(), SolverError>,
) -> Result<EigPair, SolverError> {
    let steps = steps.min(dim).max(1);
    let mut rng = Rng::new(seed);
    let mut v: Vec<f64> = (0..dim).map(|_| rng.normal()).collect();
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
    Ok(EigPair { value, vector: x, residual, method: "lanczos-matvec" })
}
