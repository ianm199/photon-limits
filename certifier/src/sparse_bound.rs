//! The sparse-ldos proof: F(y) is positive definite on null(L), proven from
//! the inertia of the saddle-point matrix
//!
//!   K = [[F(y) + beta (E^H L + L^H E), L^H], [L, 0]]
//!
//! with an LDL^H witness and a verified residual (README.md, "sparse-ldos
//! mode").
//!
//! with E the selection z -> u. K = T^H [[F(y), L^H], [L, 0]] T for
//! T = [[I, 0], [beta E, I]], and that matrix has In = In(Z^H F(y) Z) + (r, r, m_c - r) for Z a basis of
//! null(L), r = rank L, m_c the number of rows of L. So if K has at least n
//! positive eigenvalues (n = dimension of the field variable), Z^H F(y) Z is
//! positive definite.
//!
//! The witness: H~ = fl(K~ - sigma I) is factored as X D X^H, unpivoted
//! supernodal LDL^H in the node ordering of `Factorizer::new`, in
//! double-double (`dd_ldl`), so X and D are unevaluated sums of two binary64
//! numbers. faer's binary64 factorization of the same matrix only steers the
//! shift search. X D X^H has the
//! inertia of D by Sylvester's law, so at most m_c of its eigenvalues are
//! negative when D has at most m_c negative entries. Weyl gives
//! lambda_i(K) >= lambda_i(X D X^H) + sigma - ||K - sigma I - X D X^H||, and
//! the last norm is at most the assembly error plus the verified residual.
//! When that sum is below sigma, K has at least n positive eigenvalues.

use faer::c64;
use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::ldlt::factor::LdltRegularization;
use faer::sparse::linalg::SupernodalThreshold;
use faer::sparse::linalg::cholesky::supernodal::SupernodalLdltRef;
use faer::sparse::linalg::cholesky::{
    CholeskySymbolicParams, SymbolicCholesky, SymbolicCholeskyRaw, SymmetricOrdering,
    factorize_symbolic_cholesky,
};
use faer::sparse::{SparseColMatRef, SymbolicSparseColMatRef};
use faer::{Par, Side};

use crate::dense_assemble::Coefs;
use crate::error::CertError;
use crate::exact::{SymNormAcc, TINY, U, gamma_bound};
use crate::sparse_input::SparseSpec;

/// Lower triangle of a Hermitian matrix in CSC form, diagonal first in each
/// column, rows sorted.
#[derive(Clone, Debug)]
pub struct HermCsc {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row: Vec<usize>,
    pub val: Vec<c64>,
}

/// The assembled saddle-point matrix K~ (unshifted) and its error bounds.
pub struct Saddle {
    pub k: HermCsc,
    /// Rigorous bound on ||K~ - K||_2 (assembly only).
    pub err_norm: f64,
    /// max |entry|, for sizing shifts.
    pub scale: f64,
    /// Dimension n of the field variable z = (u, P, s).
    pub n_field: usize,
    /// Rows of L.
    pub m_c: usize,
    /// Row scaling of L (a power of two).
    pub ell: f64,
    pub beta: f64,
    pub ng: usize,
    pub nd: usize,
    /// Design pixel at each grid point, or usize::MAX.
    pub pix_of: Vec<usize>,
    /// Per-entry assembly error bounds, parallel to `k.val`.
    pub entry_err: Vec<f64>,
}

/// Layout: u = 0..Ng, P = Ng..Ng+Nd, s = Ng+Nd, lambda = Ng+Nd+1.. (Ng rows).
pub struct Layout {
    pub ng: usize,
    pub nd: usize,
}

impl Layout {
    pub fn u(&self, k: usize) -> usize {
        k
    }
    pub fn p(&self, j: usize) -> usize {
        self.ng + j
    }
    pub fn s(&self) -> usize {
        self.ng + self.nd
    }
    pub fn lam(&self, k: usize) -> usize {
        self.ng + self.nd + 1 + k
    }
    pub fn n_field(&self) -> usize {
        self.ng + self.nd + 1
    }
    pub fn total(&self) -> usize {
        2 * self.ng + self.nd + 1
    }
}

/// Largest power of two not above 1 / max_k sum_j |M_kj|_1.
fn row_scale(m: &[Vec<(usize, f64, f64)>]) -> f64 {
    let mut mx = 0.0f64;
    for row in m {
        let s: f64 = row.iter().map(|&(_, re, im)| re.abs() + im.abs()).sum();
        mx = mx.max(s);
    }
    let mut ell = 1.0f64;
    while ell * mx > 1.0 {
        ell *= 0.5;
    }
    while ell * mx * 2.0 <= 1.0 {
        ell *= 2.0;
    }
    ell
}

struct Acc {
    re: f64,
    im: f64,
    err: f64,
}

/// Assembles K~ = [[F(y) + beta (E^H L + L^H E), L^H], [L, 0]] from the spec, the
/// operator rows `m` (exact by definition) and the coefficients `co` of
/// F(y). L = ell [M, -omega^2 Pi, 0], ell a power of two, so L is exact.
///
/// Entry error bounds: the F(y) entries follow dense_assemble's model. The
/// beta terms are exact (beta and ell are powers of two), and an entry that
/// sums k terms carries gamma_bound(2k + 4) * sum |term| (moduli bounded by
/// |re| + |im|) plus 4k 2^-1074 for the summation.
pub fn assemble(
    spec: &SparseSpec,
    m: &[Vec<(usize, f64, f64)>],
    co: &Coefs,
    beta: f64,
) -> Result<Saddle, CertError> {
    let ng = spec.n_grid();
    let nd = spec.n_px();
    let lay = Layout { ng, nd };
    let ell = row_scale(m);
    let w2 = spec.omega_sq;
    let neg_lw2 = -(ell * w2);
    if !neg_lw2.is_finite() || neg_lw2.abs() < f64::MIN_POSITIVE {
        return Err(CertError::Numerical("L scaling out of range".into()));
    }
    // ell M is exact only while every scaled entry stays in the normal range.
    let normal = |x: f64, y: f64| x == 0.0 || (y.abs() >= f64::MIN_POSITIVE && y.is_finite());
    if m.iter()
        .flatten()
        .any(|&(_, re, im)| !normal(re, ell * re) || !normal(im, ell * im))
    {
        return Err(CertError::Numerical(
            "row scaling of L left the normal range".into(),
        ));
    }
    // pixel of each grid point, if any
    let mut pix_of = vec![usize::MAX; ng];
    for j in 0..nd {
        pix_of[spec.pix(j)] = j;
    }
    // Rows of L: (column in K, re, im), exact.
    let lrow = |r: usize| -> Vec<(usize, f64, f64)> {
        let mut v: Vec<(usize, f64, f64)> = m[r]
            .iter()
            .map(|&(c, re, im)| (lay.u(c), ell * re, ell * im))
            .collect();
        if pix_of[r] != usize::MAX {
            v.push((lay.p(pix_of[r]), neg_lw2, 0.0));
        }
        v
    };

    // Triplets (row >= col) of the lower triangle with per-term values.
    // Collected per column, then summed in a fixed order.
    let total = lay.total();
    // (row, re, im, error or magnitude, kind) per column.
    type Slot = (usize, f64, f64, f64, u32);
    let mut cols: Vec<Vec<Slot>> = vec![Vec::new(); total];
    let mut push = |r: usize, c: usize, re: f64, im: f64, err: f64, terms: u32| {
        cols[c].push((r, re, im, err, terms));
    };

    // beta (E^H L + L^H E): row r of L adds beta L[r, c] at Hermitian
    // position (u_r, c). beta is a power of two, so each term is exact.
    if beta != 0.0 {
        for r in 0..ng {
            let ur = lay.u(r);
            for (c, re, im) in lrow(r) {
                let (re, im) = (beta * re, beta * im);
                let mag = re.abs() + im.abs();
                if ur > c {
                    push(ur, c, re, im, mag, 1);
                } else if ur < c {
                    push(c, ur, re, -im, mag, 1);
                } else {
                    push(ur, ur, 2.0 * re, 0.0, 2.0 * re.abs(), 1);
                }
            }
        }
    }
    // L block: rows lambda_r, columns u / P.
    for r in 0..ng {
        for (c, re, im) in lrow(r) {
            push(lay.lam(r), c, re, im, 0.0, 0);
        }
    }
    // F(y) entries.
    let s = lay.s();
    for j in 0..nd {
        let (a, b, ea, eb) = (co.a[j], co.b[j], co.ea[j], co.eb[j]);
        // (P_j, P_j): a Re chi^-1 + b Im chi^-1
        let (cr, ci) = (co.ci_re, co.ci_im);
        let p1 = a * cr;
        let p2 = b * ci;
        let v = p1 + p2;
        let err = co.g2 * (p1.abs() + p2.abs())
            + a.abs() * co.eci_re
            + cr.abs() * ea
            + ea * co.eci_re
            + b.abs() * co.eci_im
            + ci.abs() * eb
            + eb * co.eci_im
            + 2.0 * TINY;
        push(lay.p(j), lay.p(j), v, 0.0, err, u32::MAX);
        // (P_j, u_pix): -gamma_j / 2 = (-a / 2, b / 2)
        push(
            lay.p(j),
            lay.u(spec.pix(j)),
            -0.5 * a,
            0.5 * b,
            0.5 * (ea + eb) + 2.0 * TINY,
            u32::MAX,
        );
        // (s, P_j): -conj(gamma_j E_j) / 2
        let (er, ei) = (spec.dense.incident.re[j], spec.dense.incident.im[j]);
        let p1 = a * er;
        let p2 = b * ei;
        let q1 = a * ei;
        let q2 = b * er;
        let re = -0.5 * (p1 + p2);
        let im = 0.5 * (q1 - q2);
        let err = 0.5
            * (co.g2 * (p1.abs() + p2.abs() + q1.abs() + q2.abs())
                + (ea + eb) * (er.abs() + ei.abs())
                + 4.0 * TINY)
            + 2.0 * TINY;
        push(s, lay.p(j), re, im, err, u32::MAX);
    }
    // (s, u_src): -phi; (s, s): y_m kappa.
    push(s, lay.u(spec.src), -co.phi, 0.0, co.ephi, u32::MAX);
    push(s, s, co.ss, 0.0, co.ess, u32::MAX);

    // Diagonal slots for every column.
    let mut col_ptr = Vec::with_capacity(total + 1);
    let mut row = Vec::new();
    let mut val = Vec::new();
    let mut norm = SymNormAcc::new(total);
    let mut errs: Vec<f64> = Vec::new();
    let mut scale = 0.0f64;
    col_ptr.push(0);
    for (c, list) in cols.iter_mut().enumerate() {
        list.sort_by_key(|t| t.0);
        let mut diag = Acc {
            re: 0.0,
            im: 0.0,
            err: 0.0,
        };
        let mut out: Vec<(usize, Acc)> = Vec::new();
        let mut p = 0;
        while p < list.len() {
            let r = list[p].0;
            let mut acc = Acc {
                re: 0.0,
                im: 0.0,
                err: 0.0,
            };
            let mut mag = 0.0f64;
            let mut k = 0u32;
            while p < list.len() && list[p].0 == r {
                let (_, re, im, e, terms) = list[p];
                acc.re += re;
                acc.im += im;
                if terms == u32::MAX {
                    acc.err += e;
                    mag += re.abs() + im.abs();
                    k += 1;
                } else if terms == 1 {
                    mag += e;
                    k += 1;
                }
                p += 1;
            }
            if k > 0 {
                // Summation of k terms.
                acc.err += gamma_bound(2 * k as usize + 4)? * mag + 4.0 * k as f64 * TINY;
            }
            if r < c {
                return Err(CertError::Numerical("entry above the diagonal".into()));
            }
            if r == c {
                diag = acc;
            } else {
                out.push((r, acc));
            }
        }
        let mut emit = |r: usize, a: &Acc| -> Result<(), CertError> {
            if !(a.re.is_finite() && a.im.is_finite() && a.err.is_finite()) {
                return Err(CertError::Numerical(
                    "overflow while assembling the saddle-point matrix".into(),
                ));
            }
            scale = scale.max(a.re.abs()).max(a.im.abs());
            norm.add(r, c, a.err);
            errs.push(a.err);
            row.push(r);
            val.push(c64::new(a.re, if r == c { 0.0 } else { a.im }));
            Ok(())
        };
        emit(c, &diag)?;
        for (r, a) in &out {
            emit(*r, a)?;
        }
        col_ptr.push(row.len());
    }
    Ok(Saddle {
        k: HermCsc {
            n: total,
            col_ptr,
            row,
            val,
        },
        err_norm: norm.bound()?,
        scale,
        n_field: lay.n_field(),
        m_c: ng,
        ell,
        beta,
        ng,
        nd,
        pix_of,
        entry_err: errs,
    })
}

/// Diagonal congruence by powers of two: S K S with s_i = 2^-e_i, e_i the
/// nearest integer to log2 sqrt(max_j |K_ij|). Entries and their error
/// bounds scale exactly (powers of two), and S K S has the inertia of K.
pub fn equilibrate(sad: &mut Saddle) -> Result<(), CertError> {
    let n = sad.k.n;
    let mut mx = vec![0.0f64; n];
    for c in 0..n {
        for q in sad.k.col_ptr[c]..sad.k.col_ptr[c + 1] {
            let r = sad.k.row[q];
            let a = sad.k.val[q].re.abs() + sad.k.val[q].im.abs();
            mx[r] = mx[r].max(a);
            mx[c] = mx[c].max(a);
        }
    }
    let s: Vec<f64> = mx
        .iter()
        .map(|&m| {
            if m > 0.0 && m.is_finite() {
                let e = (0.5 * m.log2()).round().clamp(-500.0, 500.0) as i32;
                (2.0f64).powi(-e)
            } else {
                1.0
            }
        })
        .collect();
    congruence(sad, &s)
}

/// Replaces K~ by S K~ S for a diagonal S of powers of two (s[i] in the
/// original ordering). Each entry and its error bound scale exactly, so
/// S K S has the inertia of K and the error bounds stay valid; a product
/// that would leave the normal range is refused.
pub fn congruence(sad: &mut Saddle, s: &[f64]) -> Result<(), CertError> {
    let n = sad.k.n;
    if s.len() != n
        || s.iter()
            .any(|&x| !(x > 0.0 && x.is_finite() && x == (2.0f64).powi(x.log2().round() as i32)))
    {
        return Err(CertError::Numerical(
            "scaling must be positive powers of two".into(),
        ));
    }
    let mut norm = SymNormAcc::new(n);
    let mut scale = 0.0f64;
    for c in 0..n {
        for q in sad.k.col_ptr[c]..sad.k.col_ptr[c + 1] {
            let r = sad.k.row[q];
            let f = s[r] * s[c];
            let v = sad.k.val[q] * f;
            let e = sad.entry_err[q] * f;
            // A power-of-two product is exact unless it leaves the normal
            // range; refuse that case.
            let ok = |x: f64, y: f64| x == 0.0 || (y.abs() >= f64::MIN_POSITIVE && y.is_finite());
            if !ok(sad.k.val[q].re, v.re) || !ok(sad.k.val[q].im, v.im) || !ok(sad.entry_err[q], e)
            {
                return Err(CertError::Numerical(
                    "equilibration left the normal range".into(),
                ));
            }
            sad.k.val[q] = v;
            sad.entry_err[q] = e;
            norm.add(r, c, e);
            scale = scale.max(v.re.abs()).max(v.im.abs());
        }
    }
    sad.err_norm = norm.bound()?;
    sad.scale = scale;
    Ok(())
}

/// A factorization witness in the permuted ordering: X unit lower (strict
/// part, CSC), D real, and inv_perm[old] = new.
pub struct Witness {
    pub x: HermCsc,
    pub d: Vec<f64>,
    pub inv_perm: Vec<usize>,
}

pub struct Factorizer {
    symbolic: SymbolicCholesky<usize>,
    pub threads: usize,
    col_ptr: Vec<usize>,
    row: Vec<usize>,
    par: Par,
}

impl Factorizer {
    /// Symbolic analysis with a node ordering: every grid point k is one
    /// node holding u_k, then P_j when k is design pixel j, then lambda_k; s
    /// is its own node, ordered last. AMD orders the node graph. Inside a
    /// node, u_k precedes lambda_k, so lambda_k's pivot has received u_k's
    /// update before it is used.
    pub fn new(
        k: &HermCsc,
        lay: &Layout,
        pix_of: &[usize],
        threads: usize,
    ) -> Result<Self, CertError> {
        let ng = lay.ng;
        let n = k.n;
        let node = |v: usize| -> usize {
            if v < ng {
                v
            } else if v < ng + lay.nd {
                usize::MAX - 1 // resolved below
            } else if v == lay.s() {
                ng
            } else {
                v - (ng + lay.nd + 1)
            }
        };
        let mut p_node = vec![0usize; lay.nd];
        for (g, &j) in pix_of.iter().enumerate() {
            if j != usize::MAX {
                p_node[j] = g;
            }
        }
        let node_of = |v: usize| -> usize {
            let x = node(v);
            if x == usize::MAX - 1 {
                p_node[v - ng]
            } else {
                x
            }
        };
        // Node graph without s (lower pattern with diagonal), for AMD.
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); ng];
        for c in 0..n {
            let nc = node_of(c);
            for q in k.col_ptr[c]..k.col_ptr[c + 1] {
                let nr = node_of(k.row[q]);
                if nr == ng || nc == ng {
                    continue;
                }
                let (a, b) = (nr.max(nc), nr.min(nc));
                adj[b].push(a);
            }
        }
        let mut cp = vec![0usize];
        let mut rows = Vec::new();
        for (b, list) in adj.iter_mut().enumerate() {
            list.push(b);
            list.sort_unstable();
            list.dedup();
            rows.extend_from_slice(list);
            cp.push(rows.len());
        }
        let gsym = SymbolicSparseColMatRef::new_checked(ng, ng, &cp, None, &rows);
        let mut gperm = vec![0usize; ng];
        let mut gperm_inv = vec![0usize; ng];
        let mut mem = MemBuffer::try_new(faer::sparse::linalg::amd::order_scratch::<usize>(
            ng,
            rows.len(),
        ))
        .map_err(|_| CertError::Numerical("cannot allocate AMD workspace".into()))?;
        faer::sparse::linalg::amd::order(
            &mut gperm,
            &mut gperm_inv,
            gsym,
            Default::default(),
            MemStack::new(&mut mem),
        )
        .map_err(|e| CertError::Numerical(format!("AMD failed: {e:?}")))?;
        let mut fwd = Vec::with_capacity(n);
        for &g in &gperm {
            fwd.push(lay.u(g));
            if pix_of[g] != usize::MAX {
                fwd.push(lay.p(pix_of[g]));
            }
            fwd.push(lay.lam(g));
        }
        fwd.push(lay.s());
        if fwd.len() != n {
            return Err(CertError::Numerical(
                "node ordering does not cover the matrix".into(),
            ));
        }
        let mut inv = vec![usize::MAX; n];
        for (new, &old) in fwd.iter().enumerate() {
            if inv[old] != usize::MAX {
                return Err(CertError::Numerical(
                    "node ordering repeats a variable".into(),
                ));
            }
            inv[old] = new;
        }
        let perm = faer::perm::PermRef::new_checked(&fwd, &inv, n);
        let sym = SymbolicSparseColMatRef::new_checked(n, n, &k.col_ptr, None, &k.row);
        let params = CholeskySymbolicParams {
            supernodal_flop_ratio_threshold: SupernodalThreshold::FORCE_SUPERNODAL,
            ..Default::default()
        };
        let symbolic =
            factorize_symbolic_cholesky(sym, Side::Lower, SymmetricOrdering::Custom(perm), params)
                .map_err(|e| {
                    CertError::Numerical(format!("sparse symbolic analysis failed: {e:?}"))
                })?;
        // The numeric factorization runs single-threaded: faer's parallel
        // supernodal LDL^H was slower at every measured size, and Seq makes
        // the witness independent of the thread count. Threads go to the
        // residual, whose result is independent of them by construction.
        let par = Par::Seq;
        Ok(Self {
            symbolic,
            threads: threads.max(1),
            col_ptr: k.col_ptr.clone(),
            row: k.row.clone(),
            par,
        })
    }

    pub fn factor_nnz(&self) -> usize {
        self.symbolic.len_val()
    }

    /// LDL^H of the matrix with this pattern and values `val`; None when
    /// faer fails or produces non-finite values.
    pub fn factor(&self, val: &[c64]) -> Option<Vec<c64>> {
        let n = self.col_ptr.len() - 1;
        let sym = SymbolicSparseColMatRef::new_checked(n, n, &self.col_ptr, None, &self.row);
        let a = SparseColMatRef::new(sym, val);
        let mut lval = vec![c64::new(0.0, 0.0); self.symbolic.len_val()];
        let req = self
            .symbolic
            .factorize_numeric_ldlt_scratch::<c64>(self.par, Default::default());
        let mut mem = MemBuffer::try_new(req).ok()?;
        let stack = MemStack::new(&mut mem);
        self.symbolic
            .factorize_numeric_ldlt(
                &mut lval,
                a,
                Side::Lower,
                LdltRegularization::default(),
                self.par,
                stack,
                Default::default(),
            )
            .ok()?;
        lval.iter()
            .all(|x| x.re.is_finite() && x.im.is_finite())
            .then_some(lval)
    }

    /// The witness in plain form. D is the real part of faer's diagonal.
    pub fn extract(&self, lval: &[c64]) -> Result<Witness, CertError> {
        let n = self.col_ptr.len() - 1;
        let sn = match self.symbolic.raw() {
            SymbolicCholeskyRaw::Supernodal(sn) => sn,
            SymbolicCholeskyRaw::Simplicial(_) => {
                return Err(CertError::Numerical("expected a supernodal factor".into()));
            }
        };
        let fac = SupernodalLdltRef::<usize, c64>::new(sn, lval);
        let mut d = vec![0.0f64; n];
        let mut cols: Vec<Vec<(usize, c64)>> = vec![Vec::new(); n];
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
                d[j] = v[(jj, jj)].re;
                for ii in jj + 1..ncols {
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
                if !(x.re.is_finite() && x.im.is_finite()) {
                    return Err(CertError::Numerical("non-finite factor entry".into()));
                }
                row.push(r);
                val.push(x);
            }
            col_ptr.push(row.len());
        }
        let mut inv = vec![usize::MAX; n];
        match self.symbolic.perm() {
            Some(p) => {
                let (fwd, _) = p.arrays();
                for (new, &old) in fwd.iter().enumerate() {
                    if old >= n || inv[old] != usize::MAX {
                        return Err(CertError::Numerical("invalid permutation".into()));
                    }
                    inv[old] = new;
                }
            }
            None => {
                for (i, x) in inv.iter_mut().enumerate() {
                    *x = i;
                }
            }
        }
        Ok(Witness {
            x: HermCsc {
                n,
                col_ptr,
                row,
                val,
            },
            d,
            inv_perm: inv,
        })
    }
}

/// Veltkamp split a = hi + lo, hi with at most 26 significant bits. Exact
/// for |a| below 2^996.
#[inline]
fn split(a: f64) -> (f64, f64) {
    const SPLIT: f64 = 134_217_729.0; // 2^27 + 1
    let c = SPLIT * a;
    let hi = c - (c - a);
    (hi, a - hi)
}

/// Error-free product a b = p + e (Dekker) from pre-split factors. Exact
/// unless e underflows.
#[inline]
fn two_prod_split(a: f64, (ah, al): (f64, f64), b: f64, (bh, bl): (f64, f64)) -> (f64, f64) {
    let p = a * b;
    let e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    (p, e)
}

/// Error-free sum a + b = s + e (Knuth).
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    (s, e)
}

/// Per-row accumulators for one column of the residual: each real
/// quantity is s (the running TwoSum of the leading parts) plus low (the
/// plain sum of every error term and second-order product).
struct RowAcc {
    s_re: Vec<f64>,
    lo_re: Vec<f64>,
    s_im: Vec<f64>,
    lo_im: Vec<f64>,
    mag: Vec<f64>,
    cnt: Vec<u32>,
    mark: Vec<bool>,
    touched: Vec<usize>,
}

impl RowAcc {
    fn new(n: usize) -> Self {
        Self {
            s_re: vec![0.0; n],
            lo_re: vec![0.0; n],
            s_im: vec![0.0; n],
            lo_im: vec![0.0; n],
            mag: vec![0.0; n],
            cnt: vec![0; n],
            mark: vec![false; n],
            touched: Vec::new(),
        }
    }
    #[inline]
    fn touch(&mut self, i: usize) {
        if !self.mark[i] {
            self.mark[i] = true;
            self.touched.push(i);
        }
    }
    #[inline]
    fn add_re(&mut self, i: usize, t: f64) {
        let (s, e) = two_sum(self.s_re[i], t);
        self.s_re[i] = s;
        self.lo_re[i] += e;
    }
    #[inline]
    fn add_im(&mut self, i: usize, t: f64) {
        let (s, e) = two_sum(self.s_im[i], t);
        self.s_im[i] = s;
        self.lo_im[i] += e;
    }
}

/// A factor entry with its parts pre-split.
#[derive(Clone, Copy)]
struct Split {
    re: f64,
    im: f64,
    re_s: (f64, f64),
    im_s: (f64, f64),
    m1: f64,
}

impl Split {
    fn new(z: c64) -> Self {
        Self {
            re: z.re,
            im: z.im,
            re_s: split(z.re),
            im_s: split(z.im),
            m1: z.re.abs() + z.im.abs(),
        }
    }
}

/// q = d conj(x) exactly, as (re_hi, re_lo, im_hi, im_lo).
struct Q {
    rh: f64,
    rl: f64,
    ih: f64,
    il: f64,
    rh_s: (f64, f64),
    ih_s: (f64, f64),
    m1: f64,
}

impl Q {
    fn new(d: f64, x: &Split) -> Self {
        let ds = split(d);
        let (rh, rl) = two_prod_split(d, ds, x.re, x.re_s);
        let (ih, il) = two_prod_split(d, ds, -x.im, (-x.im_s.0, -x.im_s.1));
        Self {
            rh,
            rl,
            ih,
            il,
            rh_s: split(rh),
            ih_s: split(ih),
            m1: d.abs() * x.m1,
        }
    }
}

/// Adds x q to row i: re = x.re q.re - x.im q.im, im = x.re q.im + x.im q.re.
/// Leading products are error-free; products with the low parts of q are
/// rounded once and go to `lo` with the TwoProduct errors.
#[inline]
fn add_term(acc: &mut RowAcc, i: usize, x: &Split, q: &Q) {
    let (p1, e1) = two_prod_split(x.re, x.re_s, q.rh, q.rh_s);
    let (p2, e2) = two_prod_split(x.im, x.im_s, q.ih, q.ih_s);
    acc.add_re(i, p1);
    acc.add_re(i, -p2);
    acc.lo_re[i] += (e1 - e2) + (x.re * q.rl - x.im * q.il);
    let (p3, e3) = two_prod_split(x.re, x.re_s, q.ih, q.ih_s);
    let (p4, e4) = two_prod_split(x.im, x.im_s, q.rh, q.rh_s);
    acc.add_im(i, p3);
    acc.add_im(i, p4);
    acc.lo_im[i] += (e3 + e4) + (x.re * q.il + x.im * q.rl);
    acc.mag[i] += x.m1 * q.m1;
    acc.cnt[i] += 1;
}

/// Rigorous upper bound on ||X D X^H - P H P^T||_2 for a double-double
/// witness (`residual_entries_dd`): the smaller of `SymNormAcc` on |R~| plus
/// the entry errors, and the Collatz-Wielandt bound on rho(|R~| + error).
pub fn residual_bound_dd(h: &HermCsc, w: &WitnessDd, threads: usize) -> Result<f64, CertError> {
    let n = h.n;
    let entries = residual_entries_dd(h, w, threads)?;
    let mut res = SymNormAcc::new(n);
    let mut errn = SymNormAcc::new(n);
    let mut trip: Vec<(usize, usize, f64)> = Vec::with_capacity(entries.len());
    for e in &entries {
        let r = e.re.abs() + e.im.abs();
        res.add(e.i, e.j, r);
        errn.add(e.i, e.j, e.err);
        trip.push((e.i, e.j, r + e.err));
    }
    let rho = spectral_bound(n, &trip)?;
    let plain = res.bound()? + errn.bound()?;
    Ok(plain.min(rho))
}

/// One lower entry (i >= j, permuted ordering) of the computed residual
/// R~ = fl(X D X^H - P H P^T), with `err` bounding |R_ij - R~_ij| where R~_ij
/// = re + i im and R_ij is the exact residual entry.
#[derive(Clone, Copy, Debug)]
pub struct ResEntry {
    pub i: usize,
    pub j: usize,
    pub re: f64,
    pub im: f64,
    pub err: f64,
}

/// q = d conj(x_j) for a double-double pair d = dh + dl, x_j = xh + xl:
/// `q` holds dh conj(xh) exactly as hi + lo, `b` = fl(dh conj(xl) +
/// dl conj(xh)), and `rest` bounds |q_exact - (q + b)|_1.
struct QDd {
    q: Q,
    b: c64,
    rest: f64,
}

impl QDd {
    fn new(dh: f64, dl: f64, xh: &Split, xl: c64) -> Self {
        let q = Q::new(dh, xh);
        let b = c64::new(dh * xl.re + dl * xh.re, -(dh * xl.im) - dl * xh.im);
        let xl1 = xl.re.abs() + xl.im.abs();
        // Each part of b is two products and one sum: error at most
        // gamma_2 of their moduli. The omitted dl conj(xl) adds |dl| |xl|_1.
        // Underflow: when dh conj(xh) leaves the normal range its TwoProduct
        // is inexact by at most 2 * 2^-1074 per part (four partial products,
        // each rounded by at most 2^-1075), and each product in b may lose up
        // to 2^-1075: about 6.5 * 2^-1074 in all. That error reaches the
        // residual multiplied by x_i, and `add_term_dd` scales `rest` by
        // |x_i|_1.
        let rest = 2.0 * 2.0 * U * (dh.abs() * xl1 + dl.abs() * xh.m1)
            + dl.abs() * xl1
            + 16.0 * TINY;
        Self { q, b, rest }
    }
}

/// Adds x_i q for x_i = xh + xl and q from `QDd`: the hi-hi part as
/// `add_term`, the products xh b and xl q_hi rounded once into the low
/// parts, their magnitudes into `pm` and the omitted terms
/// xh (q - q_hi - q_lo - b) + xl (q - q_hi) into `er`.
#[inline]
fn add_term_dd(
    acc: &mut RowAcc,
    pm: &mut [f64],
    er: &mut [f64],
    i: usize,
    xh: &Split,
    xl: c64,
    qd: &QDd,
) {
    add_term(acc, i, xh, &qd.q);
    let (b, q) = (qd.b, &qd.q);
    acc.lo_re[i] += (xh.re * b.re - xh.im * b.im) + (xl.re * q.rh - xl.im * q.ih);
    acc.lo_im[i] += (xh.re * b.im + xh.im * b.re) + (xl.re * q.ih + xl.im * q.rh);
    let xl1 = xl.re.abs() + xl.im.abs();
    let b1 = b.re.abs() + b.im.abs();
    let qh1 = q.rh.abs() + q.ih.abs();
    let ql1 = q.rl.abs() + q.il.abs();
    pm[i] += xh.m1 * b1 + xl1 * qh1;
    er[i] += xh.m1 * qd.rest + xl1 * (ql1 + b1 + qd.rest);
}

/// The lower entries of R = X D X^H - P H P^T for a double-double witness
/// X = X_hi + X_lo, D = D_hi + D_lo, H given by its lower triangle in the
/// original ordering, each with a rigorous bound on its rounding.
///
/// Each R_ij (i >= j) is -h_ij + sum_k x_ik d_k conj(x_jk), x_jj = 1. Per
/// term, q = d_k conj(x_jk) splits as d_hi conj(x_hi) (exact as hi + lo by
/// TwoProduct), b = fl(d_hi conj(x_lo) + d_lo conj(x_hi)), and a remainder
/// bounded by `QDd::rest`. x_hi times q's hi parts is exact by TwoProduct,
/// its leading parts summed by TwoSum into s; every error term, x_hi times
/// q's lo parts, x_hi b and x_lo q_hi (each rounded once) go plainly into
/// low; x_hi times the remainder and x_lo times (q_lo + b + remainder) are
/// omitted and bounded.
///
/// Error per entry, with N terms, M = sum |x_hi|_1 |d_hi conj(x_hi)|_1 +
/// |h_ij|_1, PM the moduli of the once-rounded dd products and ER the
/// omitted terms: the final fl(s + low) costs u |v| per part; the products,
/// u PM; the plain sum of low, whose items total at most (2N + 8) u M + PM
/// (1 + u) and each pass through at most 4N + 7 additions, gamma_{6N + 16}
/// of that; and ER. We charge 2 u |v| + 2 (gamma_bound(6N + 16) ((2N + 8)
/// u M + 2 PM) + 2 u PM + 2 ER) plus 64 (N + 1) 2^-1074 for underflow in the
/// products and sums of the entry itself. Underflow inside a factor q, which
/// x_i then multiplies, is charged per term inside ER as 16 * 2^-1074 |x_i|_1
/// (`QDd::new`); the summation error of the items it enlarges, about
/// gamma |x_i| 2^-1074, fits in that charge's slack.
/// docs/certifier-sharpening.md has the derivation. Columns are processed
/// independently and in parallel; each entry's value depends only on its
/// own fixed summation order.
#[allow(clippy::needless_range_loop)]
pub fn residual_entries_dd(
    h: &HermCsc,
    w: &WitnessDd,
    threads: usize,
) -> Result<Vec<ResEntry>, CertError> {
    let n = h.n;
    let x = &w.x;
    if x.n != n || w.d.len() != n {
        return Err(CertError::Numerical("factor dimension mismatch".into()));
    }
    const BIG: f64 = 1e280;
    let big = |v: f64| v.abs() >= BIG || !v.is_finite();
    if w.d.iter().chain(&w.d_lo).any(|&v| big(v))
        || w.d_lo.len() != n
        || w.x_lo.len() != x.val.len()
        || x.val.iter().chain(&w.x_lo).any(|v| big(v.re) || big(v.im))
        || h.val.iter().any(|v| big(v.re) || big(v.im))
    {
        return Err(CertError::Numerical(
            "witness entries out of range for the residual".into(),
        ));
    }
    let p = &w.inv_perm;
    crate::bound::validate_perm(p, n)?;
    let mut hp: Vec<Vec<(usize, c64)>> = vec![Vec::new(); n];
    for j in 0..n {
        for q in h.col_ptr[j]..h.col_ptr[j + 1] {
            let r = h.row[q];
            let v = h.val[q];
            let (pr, pc) = (p[r], p[j]);
            if pr >= pc {
                hp[pc].push((pr, v));
            } else {
                hp[pr].push((pc, v.conj()));
            }
        }
    }
    let xs: Vec<Split> = x.val.iter().map(|&z| Split::new(z)).collect();
    let mut row_cnt = vec![0usize; n + 1];
    for j in 0..n {
        let mut prev = None;
        for q in x.col_ptr[j]..x.col_ptr[j + 1] {
            let r = x.row[q];
            if r <= j || r >= n || prev.is_some_and(|pv| pv >= r) {
                return Err(CertError::Numerical("malformed factor".into()));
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
    // For row j: (k, position of x_jk in column k).
    let mut row_k = vec![(0usize, 0usize); x.val.len()];
    for j in 0..n {
        for q in x.col_ptr[j]..x.col_ptr[j + 1] {
            let r = x.row[q];
            row_k[fill[r]] = (j, q);
            fill[r] += 1;
        }
    }
    // Balanced column ranges by estimated work.
    let work: Vec<f64> = (0..n)
        .map(|j| {
            let r = (row_ptr[j + 1] - row_ptr[j]) as f64;
            let c = (x.col_ptr[j + 1] - x.col_ptr[j]) as f64;
            1.0 + r * (c + 1.0) + c
        })
        .collect();
    let total: f64 = work.iter().sum();
    let n_tasks = (threads.max(1) * 4).min(n.max(1));
    let mut bounds = vec![0usize];
    let mut accw = 0.0;
    for (j, wj) in work.iter().enumerate() {
        accw += wj;
        if accw >= total * bounds.len() as f64 / n_tasks as f64 && bounds.len() < n_tasks {
            bounds.push(j + 1);
        }
    }
    if *bounds.last().unwrap_or(&0) != n {
        bounds.push(n);
    }
    let parts = crate::par::par_map(
        bounds.len() - 1,
        threads,
        |t| -> Result<Vec<ResEntry>, CertError> {
            let mut acc = RowAcc::new(n);
            let mut pm = vec![0.0f64; n];
            let mut er = vec![0.0f64; n];
            let mut out = Vec::new();
            for j in bounds[t]..bounds[t + 1] {
                for &(i, v) in &hp[j] {
                    acc.touch(i);
                    acc.add_re(i, -v.re);
                    acc.add_im(i, -v.im);
                    acc.mag[i] += v.re.abs() + v.im.abs();
                }
                // k = j: d_j on the diagonal and d_j x_ij below it.
                let dj = w.d[j];
                acc.touch(j);
                acc.add_re(j, dj);
                acc.lo_re[j] += w.d_lo[j];
                pm[j] += w.d_lo[j].abs();
                acc.mag[j] += dj.abs();
                acc.cnt[j] += 1;
                let one = Split::new(c64::new(1.0, 0.0));
                let qj = QDd::new(dj, w.d_lo[j], &one, c64::new(0.0, 0.0));
                for q in x.col_ptr[j]..x.col_ptr[j + 1] {
                    let i = x.row[q];
                    acc.touch(i);
                    add_term_dd(&mut acc, &mut pm, &mut er, i, &xs[q], w.x_lo[q], &qj);
                }
                for &(k, pos) in &row_k[row_ptr[j]..row_ptr[j + 1]] {
                    let qv = QDd::new(w.d[k], w.d_lo[k], &xs[pos], w.x_lo[pos]);
                    // rows i >= j of column k start at pos (x_jk itself).
                    for pq in pos..x.col_ptr[k + 1] {
                        let i = x.row[pq];
                        acc.touch(i);
                        add_term_dd(&mut acc, &mut pm, &mut er, i, &xs[pq], w.x_lo[pq], &qv);
                    }
                }
                let touched = std::mem::take(&mut acc.touched);
                for &i in &touched {
                    let nterm = acc.cnt[i] as usize + 1;
                    let g = gamma_bound(6 * nterm + 16)?;
                    let low_err = g * ((2 * nterm + 8) as f64 * U * acc.mag[i] + 2.0 * pm[i])
                        + 2.0 * U * pm[i]
                        + 2.0 * er[i];
                    let under = 32.0 * (nterm as f64 + 1.0) * TINY;
                    let vr = acc.s_re[i] + acc.lo_re[i];
                    let vi = acc.s_im[i] + acc.lo_im[i];
                    let r = vr.abs() + vi.abs();
                    let e = 2.0 * U * r + 2.0 * (low_err + under);
                    if !r.is_finite() || !e.is_finite() {
                        return Err(CertError::Numerical("non-finite residual".into()));
                    }
                    out.push(ResEntry {
                        i,
                        j,
                        re: vr,
                        im: vi,
                        err: e,
                    });
                    acc.s_re[i] = 0.0;
                    acc.lo_re[i] = 0.0;
                    acc.s_im[i] = 0.0;
                    acc.lo_im[i] = 0.0;
                    acc.mag[i] = 0.0;
                    pm[i] = 0.0;
                    er[i] = 0.0;
                    acc.cnt[i] = 0;
                    acc.mark[i] = false;
                }
                acc.touched = touched;
                acc.touched.clear();
            }
            Ok(out)
        },
    );
    let mut all = Vec::new();
    for part in parts {
        all.extend(part?);
    }
    Ok(all)
}

/// fl(K~ - sigma I) values and the bound on the diagonal rounding.
pub fn shifted(k: &HermCsc, sigma: f64) -> Result<(Vec<c64>, f64), CertError> {
    let mut v = k.val.clone();
    let mut mx = 0.0f64;
    for j in 0..k.n {
        let p = k.col_ptr[j];
        if k.row[p] != j {
            return Err(CertError::Numerical("missing diagonal slot".into()));
        }
        v[p].re -= sigma;
        if !v[p].re.is_finite() {
            return Err(CertError::Numerical("overflow in diagonal shift".into()));
        }
        mx = mx.max(v[p].re.abs());
    }
    Ok((v, 2.0 * U * mx + TINY))
}

/// Result of one attempt at shift sigma.
pub struct Attempt {
    pub sigma: f64,
    pub negatives: usize,
    pub residual: f64,
    /// Entry error of the assembled K~ (`Saddle::err_norm`) for this beta.
    pub assembly_error: f64,
    /// Rounding bound of fl(K~ - sigma I).
    pub shift_rounding: f64,
    /// (assembly_error + shift_rounding + residual)(1 + 4u); proven when below sigma.
    pub total_err: f64,
    pub proven: bool,
}

/// Factors fl(K~ - sigma I). Without `with_residual`: binary64 LDL^H, whose
/// negative pivots only steer the shift search. With it: the double-double
/// witness of `Factorizer::factor_dd`, its negative pivots and its verified
/// residual, which is the proof. Returns None when a factorization fails.
pub fn attempt(
    sad: &Saddle,
    fz: &Factorizer,
    sigma: f64,
    with_residual: bool,
) -> Result<Option<Attempt>, CertError> {
    let (val, e_shift) = shifted(&sad.k, sigma)?;
    if !with_residual {
        let Some(lv) = fz.factor(&val) else {
            return Ok(None);
        };
        let w = fz.extract(&lv)?;
        let negatives =
            w.d.iter()
                .filter(|x| {
                    !matches!(
                        (**x).partial_cmp(&0.0),
                        Some(std::cmp::Ordering::Greater | std::cmp::Ordering::Equal)
                    )
                })
                .count();
        return Ok(Some(Attempt {
            sigma,
            negatives,
            residual: f64::NAN,
            assembly_error: sad.err_norm,
            shift_rounding: e_shift,
            total_err: f64::NAN,
            proven: false,
        }));
    }
    let Ok(w) = fz.factor_dd(&val) else {
        return Ok(None);
    };
    let negatives = w.negatives();
    if negatives > sad.m_c {
        return Ok(Some(Attempt {
            sigma,
            negatives,
            residual: f64::NAN,
            assembly_error: sad.err_norm,
            shift_rounding: e_shift,
            total_err: f64::NAN,
            proven: false,
        }));
    }
    let h = HermCsc {
        n: sad.k.n,
        col_ptr: sad.k.col_ptr.clone(),
        row: sad.k.row.clone(),
        val,
    };
    let residual = residual_bound_dd(&h, &w, fz.threads)?;
    // Rounded-up sum of the three error terms (each nonnegative): the
    // floating sum times (1 + 4u) exceeds the exact sum.
    let total_err = (sad.err_norm + e_shift + residual) * (1.0 + 4.0 * U);
    Ok(Some(Attempt {
        sigma,
        negatives,
        residual,
        assembly_error: sad.err_norm,
        shift_rounding: e_shift,
        total_err,
        proven: total_err < sigma && total_err.is_finite(),
    }))
}

/// Negative pivots of the double-double LDL^H of fl(K~ - sigma I), with no
/// residual. Steers the shift search only. None when the factorization fails.
pub fn negatives_dd(sad: &Saddle, fz: &Factorizer, sigma: f64) -> Result<Option<usize>, CertError> {
    let (val, _) = shifted(&sad.k, sigma)?;
    Ok(fz.factor_dd(&val).ok().map(|w| w.negatives()))
}

/// Rigorous upper bound on the spectral radius of a symmetric nonnegative
/// matrix A given by lower-triangle triplets (i, j, a_ij), i >= j: by
/// Collatz-Wielandt, rho(A) <= max_i (A w)_i / w_i for any w > 0. w comes
/// from a few power iterations in floating point and is not trusted; each
/// (A w)_i is a sum of k nonnegative products, rounded up by the factor
/// 1 + gamma_bound(k + 2), and each quotient by 1 + 4u.
pub fn spectral_bound(n: usize, trip: &[(usize, usize, f64)]) -> Result<f64, CertError> {
    if n == 0 {
        return Ok(0.0);
    }
    let apply = |w: &[f64], cnt: &mut Vec<usize>| -> Vec<f64> {
        let mut y = vec![0.0f64; n];
        for c in cnt.iter_mut() {
            *c = 0;
        }
        for &(i, j, a) in trip {
            y[i] += a * w[j];
            cnt[i] += 1;
            if i != j {
                y[j] += a * w[i];
                cnt[j] += 1;
            }
        }
        y
    };
    let mut cnt = vec![0usize; n];
    let mut w = vec![1.0f64; n];
    for _ in 0..30 {
        let y = apply(&w, &mut cnt);
        let mx = y.iter().fold(0.0f64, |m, &v| m.max(v));
        if mx.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) || !mx.is_finite() {
            return Ok(0.0f64.max(mx));
        }
        // Keep every weight positive and bounded away from zero.
        for (wi, yi) in w.iter_mut().zip(&y) {
            *wi = (yi / mx).max(1e-6);
        }
    }
    let y = apply(&w, &mut cnt);
    let mut b = 0.0f64;
    for i in 0..n {
        let up = y[i] * (1.0 + gamma_bound(cnt[i] + 2)?);
        b = b.max(up / w[i] * (1.0 + 4.0 * U));
    }
    if b.is_finite() {
        Ok(b)
    } else {
        Err(CertError::Numerical("non-finite norm bound".into()))
    }
}

/// A double-double witness in the permuted ordering: X = X_hi + X_lo unit
/// lower (strict parts in `x` and `x_lo`, same pattern), D = d + d_lo, and
/// inv_perm[old] = new.
pub struct WitnessDd {
    pub x: HermCsc,
    pub x_lo: Vec<c64>,
    pub d: Vec<f64>,
    pub d_lo: Vec<f64>,
    pub inv_perm: Vec<usize>,
}

impl WitnessDd {
    /// Negative pivots: d + d_lo < 0 exactly. fl(d + d_lo) has the sign of
    /// the exact sum, and is zero only when the sum is.
    pub fn negatives(&self) -> usize {
        self.d
            .iter()
            .zip(&self.d_lo)
            .filter(|&(&h, &l)| {
                !matches!(
                    (h + l).partial_cmp(&0.0),
                    Some(std::cmp::Ordering::Greater | std::cmp::Ordering::Equal)
                )
            })
            .count()
    }
}

impl Factorizer {
    fn supernodal(
        &self,
    ) -> Result<
        &faer::sparse::linalg::cholesky::supernodal::SymbolicSupernodalCholesky<usize>,
        CertError,
    > {
        match self.symbolic.raw() {
            SymbolicCholeskyRaw::Supernodal(sn) => Ok(sn),
            SymbolicCholeskyRaw::Simplicial(_) => {
                Err(CertError::Numerical("expected a supernodal factor".into()))
            }
        }
    }

    /// The forward permutation (new -> old) and its inverse.
    fn perms(&self, n: usize) -> Result<(Vec<usize>, Vec<usize>), CertError> {
        let mut fwd: Vec<usize> = (0..n).collect();
        if let Some(p) = self.symbolic.perm() {
            fwd = p.arrays().0.to_vec();
        }
        let mut inv = vec![usize::MAX; n];
        for (new, &old) in fwd.iter().enumerate() {
            if old >= n || inv[old] != usize::MAX {
                return Err(CertError::Numerical("invalid permutation".into()));
            }
            inv[old] = new;
        }
        Ok((fwd, inv))
    }

    /// LDL^H of the matrix with this pattern and values `val`, computed in
    /// double-double by `dd_ldl` on this symbolic structure, as a witness.
    pub fn factor_dd(&self, val: &[c64]) -> Result<WitnessDd, CertError> {
        let n = self.col_ptr.len() - 1;
        let sn = self.supernodal()?;
        let (_, inv) = self.perms(n)?;
        let mut a: crate::dd_ldl::PermLower = vec![Vec::new(); n];
        for j in 0..n {
            for q in self.col_ptr[j]..self.col_ptr[j + 1] {
                let (pr, pc) = (inv[self.row[q]], inv[j]);
                let v = val[q];
                if pr >= pc {
                    a[pc].push((pr, v));
                } else {
                    a[pr].push((pc, v.conj()));
                }
            }
        }
        let ns = sn.n_supernodes();
        let mut begin = Vec::with_capacity(ns + 1);
        let mut pat_ptr = vec![0usize];
        let mut pat = Vec::new();
        for s in 0..ns {
            let node = sn.supernode(s);
            begin.push(node.start());
            pat.extend_from_slice(node.pattern());
            pat_ptr.push(pat.len());
        }
        begin.push(n);
        let st = crate::dd_ldl::Structure {
            n,
            begin,
            pat_ptr,
            pat,
        };
        let fac = crate::dd_ldl::factor(&st, &a, self.threads)?;
        let mut d = vec![0.0f64; n];
        let mut d_lo = vec![0.0f64; n];
        let mut col_ptr = Vec::with_capacity(n + 1);
        let mut row = Vec::new();
        let mut xv = Vec::new();
        let mut xl = Vec::new();
        col_ptr.push(0);
        for s in 0..ns {
            let (b, e) = (st.begin[s], st.begin[s + 1]);
            let nc = e - b;
            let p = &st.pat[st.pat_ptr[s]..st.pat_ptr[s + 1]];
            let nr = nc + p.len();
            let blk = &fac.blocks[s];
            if blk.len() != nr * nc {
                return Err(CertError::Numerical("unexpected supernode layout".into()));
            }
            for jj in 0..nc {
                let z = blk[jj * nr + jj];
                d[b + jj] = z.re.h;
                d_lo[b + jj] = z.re.l;
                let mut push = |r: usize, z: crate::dd_ldl::Zd| -> Result<(), CertError> {
                    if !(z.re.finite() && z.im.finite()) {
                        return Err(CertError::Numerical("non-finite factor entry".into()));
                    }
                    row.push(r);
                    xv.push(c64::new(z.re.h, z.im.h));
                    xl.push(c64::new(z.re.l, z.im.l));
                    Ok(())
                };
                for ii in jj + 1..nc {
                    push(b + ii, blk[jj * nr + ii])?;
                }
                for (q, &r) in p.iter().enumerate() {
                    if r < e || r >= n {
                        return Err(CertError::Numerical(
                            "supernode row outside lower triangle".into(),
                        ));
                    }
                    push(r, blk[jj * nr + nc + q])?;
                }
                col_ptr.push(row.len());
            }
        }
        if col_ptr.len() != n + 1 {
            return Err(CertError::Numerical(
                "factor does not cover the matrix".into(),
            ));
        }
        Ok(WitnessDd {
            x: HermCsc {
                n,
                col_ptr,
                row,
                val: xv,
            },
            x_lo: xl,
            d,
            d_lo,
            inv_perm: inv,
        })
    }
}
