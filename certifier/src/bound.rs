//! Rigorous lower bounds on the smallest eigenvalue of one assembled block.
//!
//! The certificate never trusts a factorization routine. A Cholesky factor
//! L (from faer, dense or sparse supernodal) is only a witness: we recompute
//! the residual D = L L^T - P H~ P^T ourselves with a fixed summation order
//! and a componentwise rounding-error bound, and use
//!
//!   lambda_min(H~) >= lambda_min(L L^T) - ||D||_2 >= -||D||_2.
//!
//! Any real L and any permutation P are valid witnesses, so a wrong or
//! regularized factor can only weaken the bound, never falsify it.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::LltRegularization;
use faer::sparse::linalg::SupernodalThreshold;
use faer::sparse::linalg::cholesky::supernodal::SupernodalLltRef;
use faer::sparse::linalg::cholesky::{
    CholeskySymbolicParams, SymbolicCholesky, SymbolicCholeskyRaw, SymmetricOrdering,
    factorize_symbolic_cholesky,
};
use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::{Mat, Par, Side};
use num_rational::BigRational;

use crate::assemble::{Assembled, LowerCsc};
use crate::error::CertError;
use crate::exact::{SymNormAcc, TINY, U, gamma_bound, rat, round_down};
use crate::sdpa::BlockKind;

/// Blocks up to this size use the dense path.
pub const DENSE_MAX: usize = 1000;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    DiagonalExact,
    DenseCholesky,
    SparseCholesky,
}

impl Method {
    pub fn as_str(self) -> &'static str {
        match self {
            Method::DiagonalExact => "diagonal: min_i (a_ii - err_i)",
            Method::DenseCholesky => {
                "dense: faer eigvalsh estimate + faer LLT witness + verified residual"
            }
            Method::SparseCholesky => {
                "sparse: faer AMD + supernodal LLT bisection + verified residual"
            }
        }
    }
}

/// Result for one block.
#[derive(Clone, Debug)]
pub struct BlockBound {
    /// Proven: lambda_min(A) >= lower, with A the exact block.
    pub lower: f64,
    /// Numerical estimate of lambda_min(A~); not part of the proof.
    pub estimate: f64,
    /// estimate - lower: everything the proof gave away (shift gap, assembly,
    /// shift rounding and residual bounds).
    pub slack: f64,
    /// max |A~_ij|, used to size margins.
    pub scale: f64,
    pub method: Method,
}

pub fn lambda_min_lower(a: &Assembled) -> Result<BlockBound, CertError> {
    match a.kind {
        BlockKind::Diagonal => diagonal(a),
        BlockKind::Matrix if a.lower.n <= DENSE_MAX => dense(a),
        BlockKind::Matrix => sparse(a),
    }
}

fn max_abs(a: &Assembled) -> f64 {
    a.lower.val.iter().fold(0.0f64, |m, &x| m.max(x.abs()))
}

fn finish(
    lower: BigRational,
    estimate: f64,
    scale: f64,
    method: Method,
) -> Result<BlockBound, CertError> {
    let lower = round_down(&lower)?;
    Ok(BlockBound {
        lower,
        estimate,
        slack: estimate - lower,
        scale,
        method,
    })
}

fn diagonal(a: &Assembled) -> Result<BlockBound, CertError> {
    let l = &a.lower;
    let mut best: Option<BigRational> = None;
    let mut est = f64::INFINITY;
    for j in 0..l.n {
        let p = l.diag_pos(j);
        let v = rat(l.val[p])? - rat(a.entry_err[p])?;
        est = est.min(l.val[p]);
        best = Some(match best {
            Some(b) if b <= v => b,
            _ => v,
        });
    }
    let best = best.ok_or_else(|| CertError::Numerical("empty block".into()))?;
    finish(best, est, max_abs(a), Method::DiagonalExact)
}

/// Lower bound proven from a Cholesky witness of H~ = fl(A~ - s I):
/// lambda_min(A) >= s - err_norm(assembly) - shift rounding - ||D||_2.
fn bound_from_witness(
    a: &Assembled,
    s: f64,
    h: &LowerCsc,
    inv_perm: Option<&[usize]>,
    l: &LowerCsc,
) -> Result<BigRational, CertError> {
    let e_res = residual_bound(h, inv_perm, l)?;
    let max_hdiag = (0..h.n).fold(0.0f64, |m, j| m.max(h.val[h.diag_pos(j)].abs()));
    // |fl(a_jj - s) - (a_jj - s)| <= u |a_jj - s| <= u |fl(.)| / (1 - u), plus
    // nothing for underflow (subtraction is exact on underflow).
    let e_shift = 2.0 * U * max_hdiag + TINY;
    if !e_shift.is_finite() {
        return Err(CertError::Numerical("non-finite shift error".into()));
    }
    Ok(rat(s)? - rat(a.err_norm)? - rat(e_shift)? - rat(e_res)?)
}

fn shifted(a: &Assembled, s: f64) -> Result<LowerCsc, CertError> {
    let mut h = a.lower.clone();
    for j in 0..h.n {
        let p = h.diag_pos(j);
        h.val[p] -= s;
        if !h.val[p].is_finite() {
            return Err(CertError::Numerical("overflow in diagonal shift".into()));
        }
    }
    Ok(h)
}

fn gershgorin_low(l: &LowerCsc) -> f64 {
    let mut radius = vec![0.0f64; l.n];
    for j in 0..l.n {
        for (r, v) in l.col(j) {
            if r != j {
                radius[r] += v.abs();
                radius[j] += v.abs();
            }
        }
    }
    (0..l.n).fold(f64::INFINITY, |m, j| {
        m.min(l.val[l.diag_pos(j)] - radius[j])
    })
}

fn dense(a: &Assembled) -> Result<BlockBound, CertError> {
    let l = &a.lower;
    let n = l.n;
    let mut m = Mat::<f64>::zeros(n, n);
    for j in 0..n {
        for (r, v) in l.col(j) {
            m[(r, j)] = v;
            m[(j, r)] = v;
        }
    }
    let scale = max_abs(a);
    let est = match m.self_adjoint_eigenvalues(Side::Lower) {
        Ok(ev) if !ev.is_empty() && ev.iter().all(|x| x.is_finite()) => {
            ev.iter().fold(f64::INFINITY, |acc, &x| acc.min(x))
        }
        _ => gershgorin_low(l),
    };
    let mut gap = scale.max(est.abs()).max(f64::MIN_POSITIVE * 1e10) * (2.0f64).powi(-40);
    for _ in 0..80 {
        let s = est - gap;
        let h = shifted(a, s)?;
        let mut hm = Mat::<f64>::zeros(n, n);
        for j in 0..n {
            for (r, v) in h.col(j) {
                hm[(r, j)] = v;
                hm[(j, r)] = v;
            }
        }
        if let Ok(llt) = hm.llt(Side::Lower) {
            let lf = llt.L();
            let mut col_ptr = Vec::with_capacity(n + 1);
            let mut row = Vec::with_capacity(n * (n + 1) / 2);
            let mut val = Vec::with_capacity(n * (n + 1) / 2);
            col_ptr.push(0);
            for j in 0..n {
                for i in j..n {
                    row.push(i);
                    val.push(lf[(i, j)]);
                }
                col_ptr.push(row.len());
            }
            let lc = LowerCsc {
                n,
                col_ptr,
                row,
                val,
            };
            if let Ok(lb) = bound_from_witness(a, s, &h, None, &lc) {
                return finish(lb, est, scale, Method::DenseCholesky);
            }
        }
        gap *= 4.0;
        if !gap.is_finite() {
            break;
        }
    }
    Err(CertError::Numerical(
        "dense block: no Cholesky witness found".into(),
    ))
}

struct SparseFactorizer {
    symbolic: SymbolicCholesky<usize>,
    col_ptr: Vec<usize>,
    row: Vec<usize>,
}

impl SparseFactorizer {
    fn new(l: &LowerCsc) -> Result<Self, CertError> {
        let sym = SymbolicSparseColMatRef::new_checked(l.n, l.n, &l.col_ptr, None, &l.row);
        let params = CholeskySymbolicParams {
            supernodal_flop_ratio_threshold: SupernodalThreshold::FORCE_SUPERNODAL,
            ..Default::default()
        };
        let symbolic =
            factorize_symbolic_cholesky(sym, Side::Lower, SymmetricOrdering::Amd, params).map_err(
                |e| CertError::Numerical(format!("sparse symbolic analysis failed: {e:?}")),
            )?;
        Ok(Self {
            symbolic,
            col_ptr: l.col_ptr.clone(),
            row: l.row.clone(),
        })
    }

    /// Numeric LLT of the matrix with this pattern and values `val`.
    /// Returns the factor values, or None when faer reports failure.
    fn factor(&self, val: &[f64]) -> Option<Vec<f64>> {
        let n = self.col_ptr.len() - 1;
        let sym = SymbolicSparseColMatRef::new_checked(n, n, &self.col_ptr, None, &self.row);
        let a = SparseColMatRef::new(sym, val);
        let mut lval = vec![0.0f64; self.symbolic.len_val()];
        let req = self
            .symbolic
            .factorize_numeric_llt_scratch::<f64>(Par::Seq, Default::default());
        let mut mem = MemBuffer::try_new(req).ok()?;
        let stack = MemStack::new(&mut mem);
        self.symbolic
            .factorize_numeric_llt(
                &mut lval,
                a,
                Side::Lower,
                LltRegularization::default(),
                Par::Seq,
                stack,
                Default::default(),
            )
            .ok()?;
        lval.iter().all(|x| x.is_finite()).then_some(lval)
    }

    /// Converts supernodal factor values into a lower CSC matrix in the
    /// permuted ordering, and returns the inverse permutation
    /// (new index of each original index).
    fn extract(&self, lval: &[f64]) -> Result<(LowerCsc, Option<Vec<usize>>), CertError> {
        let n = self.col_ptr.len() - 1;
        let sn = match self.symbolic.raw() {
            SymbolicCholeskyRaw::Supernodal(sn) => sn,
            SymbolicCholeskyRaw::Simplicial(_) => {
                return Err(CertError::Numerical("expected a supernodal factor".into()));
            }
        };
        let fac = SupernodalLltRef::<usize, f64>::new(sn, lval);
        let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
        for s in 0..sn.n_supernodes() {
            let node = fac.supernode(s);
            let start = node.start();
            let pattern = node.pattern();
            let v = node.val();
            let ncols = v.ncols();
            if v.nrows() != ncols + pattern.len() || start + ncols > n {
                return Err(CertError::Numerical("unexpected supernode layout".into()));
            }
            for jj in 0..ncols {
                let j = start + jj;
                for ii in jj..ncols {
                    cols[j].push((start + ii, v[(ii, jj)]));
                }
                for (q, &r) in pattern.iter().enumerate() {
                    if r <= j || r >= n {
                        return Err(CertError::Numerical(
                            "supernode row outside lower triangle".into(),
                        ));
                    }
                    cols[j].push((r, v[(ncols + q, jj)]));
                }
            }
        }
        let mut col_ptr = Vec::with_capacity(n + 1);
        let mut row = Vec::new();
        let mut val = Vec::new();
        col_ptr.push(0);
        for c in cols.iter_mut() {
            c.sort_by_key(|&(r, _)| r);
            for w in c.windows(2) {
                if w[0].0 == w[1].0 {
                    return Err(CertError::Numerical(
                        "duplicate row in factor column".into(),
                    ));
                }
            }
            for &(r, x) in c.iter() {
                row.push(r);
                val.push(x);
            }
            col_ptr.push(row.len());
        }
        let inv = match self.symbolic.perm() {
            Some(p) => {
                let (fwd, _) = p.arrays();
                let mut inv = vec![usize::MAX; n];
                for (new, &old) in fwd.iter().enumerate() {
                    if old >= n || inv[old] != usize::MAX {
                        return Err(CertError::Numerical("invalid permutation".into()));
                    }
                    inv[old] = new;
                }
                Some(inv)
            }
            None => None,
        };
        Ok((
            LowerCsc {
                n,
                col_ptr,
                row,
                val,
            },
            inv,
        ))
    }
}

fn sparse(a: &Assembled) -> Result<BlockBound, CertError> {
    let l = &a.lower;
    let scale = max_abs(a).max(f64::MIN_POSITIVE * 1e10);
    let fz = SparseFactorizer::new(l)?;

    let try_shift = |s: f64| -> Result<Option<(LowerCsc, Vec<f64>)>, CertError> {
        let h = shifted(a, s)?;
        Ok(fz.factor(&h.val).map(|lv| (h, lv)))
    };

    // Bracket: hi >= lambda_min (min diagonal), lo from Gershgorin.
    let mut hi = (0..l.n).fold(f64::INFINITY, |m, j| m.min(l.val[l.diag_pos(j)]));
    let mut lo = gershgorin_low(l);
    lo -= lo.abs().max(scale) * (2.0f64).powi(-30);
    let mut ok = None;
    let mut step = scale;
    for _ in 0..80 {
        if let Some(f) = try_shift(lo)? {
            ok = Some((lo, f));
            break;
        }
        lo -= step;
        step *= 4.0;
        if !lo.is_finite() {
            break;
        }
    }
    let (mut best_s, mut best) =
        ok.ok_or_else(|| CertError::Numerical("sparse block: no Cholesky witness found".into()))?;

    let tol = scale * (2.0f64).powi(-34);
    if hi < best_s {
        hi = best_s;
    }
    for _ in 0..200 {
        if hi - best_s <= tol {
            break;
        }
        let mid = best_s + (hi - best_s) / 2.0;
        if mid <= best_s || mid >= hi {
            break;
        }
        match try_shift(mid)? {
            Some(f) => {
                best_s = mid;
                best = f;
            }
            None => hi = mid,
        }
    }
    let est = best_s + (hi - best_s) / 2.0;

    let (h, lv) = best;
    let (lc, inv) = fz.extract(&lv)?;
    let lb = bound_from_witness(a, best_s, &h, inv.as_deref(), &lc)?;
    finish(lb, est, scale, Method::SparseCholesky)
}

/// Refuses `p` unless it is a permutation of 0..n. A repeated index would
/// fold two rows of H into one residual entry and prove a false inequality.
pub fn validate_perm(p: &[usize], n: usize) -> Result<(), CertError> {
    if p.len() != n {
        return Err(CertError::Numerical("permutation has the wrong length".into()));
    }
    let mut seen = vec![false; n];
    for &v in p {
        if v >= n || seen[v] {
            return Err(CertError::Numerical("permutation repeats or leaves 0..n".into()));
        }
        seen[v] = true;
    }
    Ok(())
}

/// Rigorous upper bound on ||L L^T - P H P^T||_2, where H is given by its
/// lower triangle in the original ordering and `inv_perm[old] = new`.
///
/// Each lower entry D_ij (i >= j) is evaluated as
/// h_ij - sum_k l_ik l_jk with the products subtracted in increasing k.
/// With K products, |fl(D_ij) - D_ij| <= gamma_{K+1} (|h_ij| + sum |l_ik l_jk|)
/// plus K 2^-1074 (underflow in products). We charge gamma_bound(K + 2) on the
/// computed absolute sum. The result is ||fl(D)|| + ||error||, each bounded
/// by `SymNormAcc`.
pub fn residual_bound(
    h: &LowerCsc,
    inv_perm: Option<&[usize]>,
    l: &LowerCsc,
) -> Result<f64, CertError> {
    let n = h.n;
    if l.n != n {
        return Err(CertError::Numerical("factor dimension mismatch".into()));
    }
    if let Some(p) = inv_perm {
        validate_perm(p, n)?;
    }
    // Permuted H, lower triangle, as per-column lists.
    let mut hp: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for j in 0..n {
        for (r, v) in h.col(j) {
            let (pr, pc) = match inv_perm {
                Some(p) => (p[r], p[j]),
                None => (r, j),
            };
            hp[pr.min(pc)].push((pr.max(pc), v));
        }
    }
    // Rows of L: for each row i, the (k, l_ik) with k <= i, in increasing k.
    let mut row_cnt = vec![0usize; n + 1];
    for j in 0..n {
        let mut prev = None;
        for (r, v) in l.col(j) {
            if r < j || r >= n || prev.is_some_and(|p| p >= r) || !v.is_finite() {
                return Err(CertError::Numerical("malformed Cholesky factor".into()));
            }
            prev = Some(r);
            row_cnt[r + 1] += 1;
        }
    }
    for i in 0..n {
        row_cnt[i + 1] += row_cnt[i];
    }
    let row_ptr = row_cnt.clone();
    let mut fill = row_cnt;
    let mut row_k = vec![0usize; l.val.len()];
    let mut row_v = vec![0.0f64; l.val.len()];
    for j in 0..n {
        for (r, v) in l.col(j) {
            row_k[fill[r]] = j;
            row_v[fill[r]] = v;
            fill[r] += 1;
        }
    }

    let mut w = vec![0.0f64; n];
    let mut habs = vec![0.0f64; n];
    let mut pabs = vec![0.0f64; n];
    let mut cnt = vec![0usize; n];
    let mut mark = vec![false; n];
    let mut touched: Vec<usize> = Vec::new();
    let mut res = SymNormAcc::new(n);
    let mut errn = SymNormAcc::new(n);

    for j in 0..n {
        for &(i, v) in &hp[j] {
            if !mark[i] {
                mark[i] = true;
                touched.push(i);
            }
            w[i] += v;
            habs[i] += v.abs();
        }
        for q in row_ptr[j]..row_ptr[j + 1] {
            let k = row_k[q];
            let ljk = row_v[q];
            let (a, b) = (l.col_ptr[k], l.col_ptr[k + 1]);
            let rows = &l.row[a..b];
            let start = a + rows.partition_point(|&r| r < j);
            for p in start..b {
                let i = l.row[p];
                let prod = l.val[p] * ljk;
                if !mark[i] {
                    mark[i] = true;
                    touched.push(i);
                }
                w[i] -= prod;
                pabs[i] += prod.abs();
                cnt[i] += 1;
            }
        }
        for &i in &touched {
            let k = cnt[i];
            let e = gamma_bound(k + 2)? * (habs[i] + pabs[i]) + (k as f64 + 2.0) * TINY;
            if !w[i].is_finite() || !e.is_finite() {
                return Err(CertError::Numerical("non-finite residual".into()));
            }
            res.add(i, j, w[i].abs());
            errn.add(i, j, e);
            w[i] = 0.0;
            habs[i] = 0.0;
            pabs[i] = 0.0;
            cnt[i] = 0;
            mark[i] = false;
        }
        touched.clear();
    }
    Ok(res.bound()? + errn.bound()?)
}
