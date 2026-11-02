//! The operator interface and its sparse SDPA implementation.
//!
//! The sparse operator stores data the way cuLoRADS does: one union
//! sparsity pattern per block, and one CSR matrix 𝒜 of size (m+1) × P
//! over the pattern with row 0 holding C. A(UVᴴ) is the compressed outer
//! product followed by an SpMV; S(w)·V is a transposed SpMV followed by an
//! SpMM. Real (Sym, Lp) and Hermitian pattern entries live in separate
//! spaces so the real path does no complex arithmetic.

use std::cell::RefCell;

use crate::eig::{self, EigPair};
use crate::error::SolverError;
use crate::factors::Factors;
use crate::layout::{BlockKind, Layout};
use crate::model::Model;
use crate::profile::{Kernel, Profile};
use crate::scalar::Real;
use crate::types::BlockIdx;

/// Row and objective scales. Solver units relate to file units by
/// A'ᵢ = Aᵢ/rowᵢ, b'ᵢ = bᵢ/rowᵢ, C' = C/obj, so λᵢ = obj·λ'ᵢ/rowᵢ.
#[derive(Clone, Debug, PartialEq)]
pub struct Scaling {
    pub row: Vec<f64>,
    pub obj: f64,
    /// ‖b‖₂ and ‖C‖_F in file units.
    pub b_norm: f64,
    pub c_norm: f64,
}

/// Everything the algorithm does to the problem data.
pub trait SdpOperator<T: Real> {
    fn layout(&self) -> &Layout;
    /// b in solver units.
    fn rhs(&self) -> &[f64];
    fn scaling(&self) -> &Scaling;
    /// Number of constraints whose matrix touches block b.
    fn touching(&self, b: BlockIdx) -> usize;
    /// out[0] = ⟨C, sym(UVᴴ)⟩, out[i] = ⟨Aᵢ, sym(UVᴴ)⟩; v = None means V = U.
    fn apply_a(&self, u: &Factors<T>, v: Option<&Factors<T>>, out: &mut [T], prof: &mut Profile);
    /// out = S(w)·V with S(w) = w₀C + Σ wᵢAᵢ (block mult included).
    fn apply_s(&self, w: &[T], v: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile);
    /// Smallest eigenpair of block b of S(w), in f64 and solver units.
    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError>;
    /// The k eigenvectors of block b of S(w) with the smallest eigenvalues,
    /// or None when the operator cannot form them.
    fn smallest_eigvecs(
        &self,
        _w: &[f64],
        _b: BlockIdx,
        _k: usize,
        _prof: &mut Profile,
    ) -> Result<Option<Vec<Vec<f64>>>, SolverError> {
        Ok(None)
    }
    /// The diagonal of an LP block of S(w), or None.
    fn lp_diagonal(&self, _w: &[f64], _b: BlockIdx) -> Option<Vec<f64>> {
        None
    }
    /// Bytes held by the operator data.
    fn bytes(&self) -> usize;
}

#[derive(Clone, Debug)]
pub(crate) struct Csr<T> {
    pub(crate) ptr: Vec<usize>,
    pub(crate) idx: Vec<u32>,
    pub(crate) re: Vec<T>,
    /// Empty for the real space.
    pub(crate) im: Vec<T>,
}

impl<T> Csr<T> {
    fn nnz(&self) -> usize {
        self.idx.len()
    }
    fn bytes(&self) -> usize {
        self.ptr.len() * 8 + self.idx.len() * 4 + (self.re.len() + self.im.len()) * std::mem::size_of::<T>()
    }
}

#[derive(Clone, Debug)]
pub(crate) struct BlockData {
    pub kind: BlockKind,
    pub n: usize,
    /// First pattern index of this block in its space.
    pub pat_off: usize,
    pub pat_rows: Vec<u32>,
    pub pat_cols: Vec<u32>,
    /// Full-row adjacency for S·V: row r holds (col, local pattern, conj).
    pub adj_ptr: Vec<usize>,
    pub adj_col: Vec<u32>,
    pub adj_pat: Vec<u32>,
    pub adj_conj: Vec<bool>,
    /// Sym block whose pattern covers at least a quarter of the upper
    /// triangle: outer product and S·V run as dense GEMMs.
    pub dense: bool,
}

impl BlockData {
    fn bytes(&self) -> usize {
        (self.pat_rows.len() + self.pat_cols.len() + self.adj_col.len() + self.adj_pat.len()) * 4
            + self.adj_ptr.len() * 8
            + self.adj_conj.len()
    }
}

struct Scratch<T> {
    /// n×n buffer per dense block, empty otherwise.
    dense: Vec<Vec<T>>,
    xr: Vec<T>,
    xh_re: Vec<T>,
    xh_im: Vec<T>,
    sr: Vec<T>,
    sh_re: Vec<T>,
    sh_im: Vec<T>,
}

/// Smallest Sym block that takes the dense GEMM path.
pub const DENSE_MIN_N: usize = 64;

pub struct SparseOperator<T> {
    layout: Layout,
    rhs: Vec<f64>,
    scaling: Scaling,
    touching: Vec<usize>,
    pub(crate) blocks: Vec<BlockData>,
    pub(crate) a_real: Csr<T>,
    pub(crate) a_herm: Csr<T>,
    pub(crate) at_real: Csr<T>,
    pub(crate) at_herm: Csr<T>,
    pub(crate) at_real64: Csr64,
    pub(crate) at_herm64: Csr64,
    scratch: RefCell<Scratch<T>>,
    /// Lanczos start vector per block: the previous λ_min call's Ritz vector.
    pub(crate) eig_warm: std::sync::Mutex<Vec<Option<Vec<f64>>>>,
    /// Threads for the λ_min products; results do not depend on it.
    pub eig_threads: usize,
}

#[derive(Clone, Debug)]
pub(crate) struct Csr64 {
    pub ptr: Vec<usize>,
    pub idx: Vec<u32>,
    pub re: Vec<f64>,
    pub im: Vec<f64>,
}

impl<T: Real> SparseOperator<T> {
    /// (rows, nnz, longest row length, its index) of 𝒜 and of 𝒜ᵀ, real parts.
    pub fn csr_shape(&self) -> [(usize, usize, usize, usize); 2] {
        let shape = |c: &Csr<T>| {
            let (mut len, mut at) = (0, 0);
            for i in 0..c.ptr.len() - 1 {
                if c.ptr[i + 1] - c.ptr[i] > len {
                    (len, at) = (c.ptr[i + 1] - c.ptr[i], i);
                }
            }
            (c.ptr.len() - 1, c.idx.len(), len, at)
        };
        [shape(&self.a_real), shape(&self.at_real)]
    }

    /// Builds the operator. With `row_scaling`, each row is divided by its
    /// Frobenius norm and C by its own. An all-zero constraint row with
    /// bᵢ ≠ 0 is infeasible and refused.
    /// Forgets the λ_min warm starts.
    pub fn reset_eig_warm(&self) {
        if let Ok(mut g) = self.eig_warm.lock() {
            g.iter_mut().for_each(|v| *v = None);
        }
    }

    pub fn new(model: &Model, row_scaling: bool) -> Result<Self, SolverError> {
        Self::with_dense_min_n(model, row_scaling, DENSE_MIN_N)
    }

    /// As `new`, with the smallest block size that may take the dense path.
    pub fn with_dense_min_n(model: &Model, row_scaling: bool, dense_min_n: usize) -> Result<Self, SolverError> {
        let m = model.layout.m;
        let nb = model.layout.blocks.len();

        // Row norms in file units (offdiagonal entries count twice).
        let mut norm2 = vec![0.0f64; m + 1];
        for e in &model.entries {
            let mult = model.layout.blocks[e.block as usize].mult;
            let w = if e.i == e.j { 1.0 } else { 2.0 };
            norm2[e.row as usize] += mult * w * (e.re * e.re + e.im * e.im);
        }
        for (i, &n2) in norm2.iter().enumerate().skip(1) {
            if n2 == 0.0 && model.b[i - 1] != 0.0 {
                return Err(SolverError::Infeasible(format!(
                    "constraint {i} has an all-zero matrix but b = {}",
                    model.b[i - 1]
                )));
            }
        }
        let c_norm = norm2[0].sqrt();
        let b_norm = model.b.iter().map(|x| x * x).sum::<f64>().sqrt();
        let (row, obj) = if row_scaling {
            let row: Vec<f64> = norm2[1..].iter().map(|&n2| if n2 > 0.0 { n2.sqrt() } else { 1.0 }).collect();
            (row, if c_norm > 0.0 { c_norm } else { 1.0 })
        } else {
            (vec![1.0; m], 1.0)
        };
        let row_div = |r: u32| if r == 0 { obj } else { row[r as usize - 1] };
        let rhs: Vec<f64> = model.b.iter().zip(&row).map(|(b, s)| b / s).collect();

        // Union patterns, in (block, i, j) order.
        let mut blocks = Vec::with_capacity(nb);
        let mut pat_of_entry = Vec::with_capacity(model.entries.len());
        let (mut p_real, mut p_herm) = (0usize, 0usize);
        let mut touching_sets = vec![std::collections::BTreeSet::new(); nb];
        let mut cursor = 0;
        for (b, spec) in model.layout.blocks.iter().enumerate() {
            let pat_off = if spec.kind == BlockKind::Herm { p_herm } else { p_real };
            let (mut rows, mut cols) = (Vec::new(), Vec::new());
            while cursor < model.entries.len() && model.entries[cursor].block as usize == b {
                let e = &model.entries[cursor];
                if rows.last() != Some(&e.i) || cols.last() != Some(&e.j) {
                    rows.push(e.i);
                    cols.push(e.j);
                }
                pat_of_entry.push(pat_off + rows.len() - 1);
                if e.row > 0 {
                    touching_sets[b].insert(e.row);
                }
                cursor += 1;
            }
            let n = spec.n;
            let mut deg = vec![0usize; n + 1];
            for (&r, &c) in rows.iter().zip(&cols) {
                deg[r as usize + 1] += 1;
                if r != c {
                    deg[c as usize + 1] += 1;
                }
            }
            for i in 0..n {
                deg[i + 1] += deg[i];
            }
            let full = deg[n];
            let mut fill = deg.clone();
            let mut adj_col = vec![0u32; full];
            let mut adj_pat = vec![0u32; full];
            let mut adj_conj = vec![false; full];
            for (p, (&r, &c)) in rows.iter().zip(&cols).enumerate() {
                let k = fill[r as usize];
                adj_col[k] = c;
                adj_pat[k] = p as u32;
                fill[r as usize] += 1;
                if r != c {
                    let k = fill[c as usize];
                    adj_col[k] = r;
                    adj_pat[k] = p as u32;
                    adj_conj[k] = true;
                    fill[c as usize] += 1;
                }
            }
            if spec.kind == BlockKind::Herm {
                p_herm += rows.len();
            } else {
                p_real += rows.len();
            }
            let dense = spec.kind == BlockKind::Sym
                && n >= dense_min_n
                && 4 * rows.len() >= n * (n + 1) / 2;
            blocks.push(BlockData {
                kind: spec.kind,
                n,
                dense,
                pat_off,
                pat_rows: rows,
                pat_cols: cols,
                adj_ptr: deg,
                adj_col,
                adj_pat,
                adj_conj,
            });
        }

        // 𝒜 by rows (weighted for the outer-product dot) and 𝒜ᵀ by pattern
        // (true matrix entries for S).
        let mut a_rows_real: Vec<Vec<(u32, f64)>> = vec![Vec::new(); m + 1];
        let mut a_rows_herm: Vec<Vec<(u32, f64, f64)>> = vec![Vec::new(); m + 1];
        let mut at_real: Vec<Vec<(u32, f64)>> = vec![Vec::new(); p_real];
        let mut at_herm: Vec<Vec<(u32, f64, f64)>> = vec![Vec::new(); p_herm];
        for (e, &p) in model.entries.iter().zip(&pat_of_entry) {
            let spec = &model.layout.blocks[e.block as usize];
            let s = row_div(e.row);
            let (re, im) = (spec.mult * e.re / s, spec.mult * e.im / s);
            let w = if e.i == e.j { 1.0 } else { 2.0 };
            if spec.kind == BlockKind::Herm {
                a_rows_herm[e.row as usize].push((p as u32, w * re, w * im));
                at_herm[p].push((e.row, re, im));
            } else {
                a_rows_real[e.row as usize].push((p as u32, w * re));
                at_real[p].push((e.row, re));
            }
        }
        let a_real = csr_real(&a_rows_real);
        let a_herm = csr_herm(&a_rows_herm);
        let at_r = csr_real(&at_real);
        let at_h = csr_herm(&at_herm);
        let at_real64 = to64(&at_r);
        let at_herm64 = to64(&at_h);

        let scratch = Scratch {
            dense: blocks.iter().map(|b| if b.dense { vec![T::ZERO; b.n * b.n] } else { Vec::new() }).collect(),
            xr: vec![T::ZERO; p_real],
            xh_re: vec![T::ZERO; p_herm],
            xh_im: vec![T::ZERO; p_herm],
            sr: vec![T::ZERO; p_real],
            sh_re: vec![T::ZERO; p_herm],
            sh_im: vec![T::ZERO; p_herm],
        };
        Ok(SparseOperator {
            layout: model.layout.clone(),
            rhs,
            scaling: Scaling { row, obj, b_norm, c_norm },
            touching: touching_sets.iter().map(|s| s.len()).collect(),
            blocks,
            a_real: conv(&a_real),
            a_herm: conv(&a_herm),
            at_real: conv(&at_r),
            at_herm: conv(&at_h),
            at_real64,
            at_herm64,
            scratch: RefCell::new(scratch),
            eig_warm: std::sync::Mutex::new(vec![None; nb]),
            eig_threads: std::thread::available_parallelism().map_or(1, |n| n.get()).min(16),
        })
    }

    /// S(w) on block b's pattern in f64: (re, im) per pattern entry.
    pub(crate) fn block_s_f64(&self, w: &[f64], b: BlockIdx) -> (Vec<f64>, Vec<f64>) {
        let bd = &self.blocks[b.get()];
        let np = bd.pat_rows.len();
        let (at, herm) = match bd.kind {
            BlockKind::Herm => (&self.at_herm64, true),
            _ => (&self.at_real64, false),
        };
        let mut re = vec![0.0; np];
        let mut im = vec![0.0; if herm { np } else { 0 }];
        for p in 0..np {
            let g = bd.pat_off + p;
            for k in at.ptr[g]..at.ptr[g + 1] {
                let wi = w[at.idx[k] as usize];
                re[p] += wi * at.re[k];
                if herm {
                    im[p] += wi * at.im[k];
                }
            }
        }
        (re, im)
    }
}

fn csr_real(rows: &[Vec<(u32, f64)>]) -> Csr<f64> {
    let mut ptr = Vec::with_capacity(rows.len() + 1);
    let (mut idx, mut re) = (Vec::new(), Vec::new());
    ptr.push(0);
    for r in rows {
        for &(j, v) in r {
            idx.push(j);
            re.push(v);
        }
        ptr.push(idx.len());
    }
    Csr { ptr, idx, re, im: Vec::new() }
}

fn csr_herm(rows: &[Vec<(u32, f64, f64)>]) -> Csr<f64> {
    let mut ptr = Vec::with_capacity(rows.len() + 1);
    let (mut idx, mut re, mut im) = (Vec::new(), Vec::new(), Vec::new());
    ptr.push(0);
    for r in rows {
        for &(j, a, b) in r {
            idx.push(j);
            re.push(a);
            im.push(b);
        }
        ptr.push(idx.len());
    }
    Csr { ptr, idx, re, im }
}

fn conv<T: Real>(c: &Csr<f64>) -> Csr<T> {
    Csr {
        ptr: c.ptr.clone(),
        idx: c.idx.clone(),
        re: c.re.iter().map(|&x| T::from_f64(x)).collect(),
        im: c.im.iter().map(|&x| T::from_f64(x)).collect(),
    }
}

fn to64(c: &Csr<f64>) -> Csr64 {
    Csr64 { ptr: c.ptr.clone(), idx: c.idx.clone(), re: c.re.clone(), im: c.im.clone() }
}

impl<T: Real> SdpOperator<T> for SparseOperator<T> {
    fn layout(&self) -> &Layout {
        &self.layout
    }

    fn rhs(&self) -> &[f64] {
        &self.rhs
    }

    fn scaling(&self) -> &Scaling {
        &self.scaling
    }

    fn touching(&self, b: BlockIdx) -> usize {
        self.touching[b.get()]
    }

    fn apply_a(&self, u: &Factors<T>, v: Option<&Factors<T>>, out: &mut [T], prof: &mut Profile) {
        let mut guard = self.scratch.borrow_mut();
        let sc = &mut *guard;
        let mut flops = 0u64;
        for (b, bd) in self.blocks.iter().enumerate() {
            let r = u.rank(BlockIdx::new(b)) as u64;
            if bd.dense {
                let n = bd.n as u64;
                flops += 2 * n * n * r + if v.is_some() { 2 * bd.pat_rows.len() as u64 } else { 0 };
                continue;
            }
            let per = match (bd.kind, v.is_some()) {
                (BlockKind::Herm, false) => 8 * r,
                (BlockKind::Herm, true) => 16 * r,
                (_, false) => 2 * r,
                (_, true) => 4 * r,
            };
            flops += per * bd.pat_rows.len() as u64;
        }
        prof.run(Kernel::OuterProduct, flops, || {
            for (b, bd) in self.blocks.iter().enumerate() {
                let bi = BlockIdx::new(b);
                let r = u.rank(bi);
                let ub = u.block(bi);
                let vb = v.map(|v| v.block(bi));
                match bd.kind {
                    BlockKind::Sym if bd.dense => {
                        let n = bd.n;
                        let xd = &mut sc.dense[b];
                        T::gemm_nt(n, n, r, ub, vb.unwrap_or(ub), xd);
                        let x = &mut sc.xr[bd.pat_off..bd.pat_off + bd.pat_rows.len()];
                        for (p, xp) in x.iter_mut().enumerate() {
                            let (i, j) = (bd.pat_rows[p] as usize, bd.pat_cols[p] as usize);
                            *xp = match vb {
                                None => xd[i * n + j],
                                Some(_) => T::HALF * (xd[i * n + j] + xd[j * n + i]),
                            };
                        }
                    }
                    BlockKind::Sym | BlockKind::Lp => {
                        let x = &mut sc.xr[bd.pat_off..bd.pat_off + bd.pat_rows.len()];
                        outer_real(ub, vb, r, &bd.pat_rows, &bd.pat_cols, x);
                    }
                    BlockKind::Herm => {
                        let rng = bd.pat_off..bd.pat_off + bd.pat_rows.len();
                        outer_herm(
                            ub,
                            vb,
                            r,
                            &bd.pat_rows,
                            &bd.pat_cols,
                            &mut sc.xh_re[rng.clone()],
                            &mut sc.xh_im[rng],
                        );
                    }
                }
            }
        });
        let flops = 2 * self.a_real.nnz() as u64 + 4 * self.a_herm.nnz() as u64;
        prof.run(Kernel::SpmvA, flops, || {
            for (i, o) in out.iter_mut().enumerate() {
                let mut s = T::ZERO;
                let a = &self.a_real;
                for k in a.ptr[i]..a.ptr[i + 1] {
                    s += a.re[k] * sc.xr[a.idx[k] as usize];
                }
                let h = &self.a_herm;
                for k in h.ptr[i]..h.ptr[i + 1] {
                    let p = h.idx[k] as usize;
                    s += h.re[k] * sc.xh_re[p] - h.im[k] * sc.xh_im[p];
                }
                *o = s;
            }
        });
    }

    fn apply_s(&self, w: &[T], v: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile) {
        let mut guard = self.scratch.borrow_mut();
        let sc = &mut *guard;
        let flops = 2 * self.at_real.nnz() as u64 + 4 * self.at_herm.nnz() as u64;
        prof.run(Kernel::SpmvAt, flops, || {
            let a = &self.at_real;
            for (p, s) in sc.sr.iter_mut().enumerate() {
                let mut acc = T::ZERO;
                for k in a.ptr[p]..a.ptr[p + 1] {
                    acc += w[a.idx[k] as usize] * a.re[k];
                }
                *s = acc;
            }
            let h = &self.at_herm;
            for p in 0..sc.sh_re.len() {
                let (mut re, mut im) = (T::ZERO, T::ZERO);
                for k in h.ptr[p]..h.ptr[p + 1] {
                    let wi = w[h.idx[k] as usize];
                    re += wi * h.re[k];
                    im += wi * h.im[k];
                }
                sc.sh_re[p] = re;
                sc.sh_im[p] = im;
            }
        });
        let mut flops = 0u64;
        for (b, bd) in self.blocks.iter().enumerate() {
            let r = v.rank(BlockIdx::new(b)) as u64;
            if bd.dense {
                flops += 2 * (bd.n * bd.n) as u64 * r;
                continue;
            }
            let per = if bd.kind == BlockKind::Herm { 8 * r } else { 2 * r };
            flops += per * bd.adj_col.len() as u64;
        }
        prof.run(Kernel::SpmmS, flops, || {
            for (b, bd) in self.blocks.iter().enumerate() {
                let bi = BlockIdx::new(b);
                let r = v.rank(bi);
                let vb = v.block(bi);
                let ob = out.block_mut(bi);
                match bd.kind {
                    BlockKind::Sym if bd.dense => {
                        let n = bd.n;
                        let sd = &mut sc.dense[b];
                        sd.iter_mut().for_each(|x| *x = T::ZERO);
                        let s = &sc.sr[bd.pat_off..bd.pat_off + bd.pat_rows.len()];
                        for (p, &sp) in s.iter().enumerate() {
                            let (i, j) = (bd.pat_rows[p] as usize, bd.pat_cols[p] as usize);
                            sd[i * n + j] = sp;
                            sd[j * n + i] = sp;
                        }
                        T::gemm_nn(n, r, n, sd, vb, ob);
                    }
                    BlockKind::Sym | BlockKind::Lp => {
                        let s = &sc.sr[bd.pat_off..bd.pat_off + bd.pat_rows.len()];
                        spmm_real(bd, s, vb, r, ob);
                    }
                    BlockKind::Herm => {
                        let rng = bd.pat_off..bd.pat_off + bd.pat_rows.len();
                        spmm_herm(bd, &sc.sh_re[rng.clone()], &sc.sh_im[rng], vb, r, ob);
                    }
                }
            }
        });
    }

    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError> {
        eig::min_eig(self, w, b, prof)
    }

    fn smallest_eigvecs(
        &self,
        w: &[f64],
        b: BlockIdx,
        k: usize,
        prof: &mut Profile,
    ) -> Result<Option<Vec<Vec<f64>>>, SolverError> {
        eig::smallest_eigvecs(self, w, b, k, prof)
    }

    fn lp_diagonal(&self, w: &[f64], b: BlockIdx) -> Option<Vec<f64>> {
        let bd = &self.blocks[b.get()];
        if bd.kind != BlockKind::Lp {
            return None;
        }
        let (sre, _) = self.block_s_f64(w, b);
        let mut diag = vec![0.0; bd.n];
        for (p, &r) in bd.pat_rows.iter().enumerate() {
            diag[r as usize] = sre[p];
        }
        Some(diag)
    }

    fn bytes(&self) -> usize {
        self.a_real.bytes()
            + self.a_herm.bytes()
            + self.at_real.bytes()
            + self.at_herm.bytes()
            + (self.at_real64.re.len() + self.at_herm64.re.len() + self.at_herm64.im.len()) * 8
            + self.blocks.iter().map(BlockData::bytes).sum::<usize>()
    }
}

fn outer_real<T: Real>(u: &[T], v: Option<&[T]>, r: usize, rows: &[u32], cols: &[u32], x: &mut [T]) {
    for (p, xp) in x.iter_mut().enumerate() {
        let (i, j) = (rows[p] as usize, cols[p] as usize);
        let ui = &u[i * r..(i + 1) * r];
        let uj = &u[j * r..(j + 1) * r];
        let mut s = T::ZERO;
        match v {
            None => {
                for k in 0..r {
                    s += ui[k] * uj[k];
                }
            }
            Some(v) => {
                let vi = &v[i * r..(i + 1) * r];
                let vj = &v[j * r..(j + 1) * r];
                for k in 0..r {
                    s += ui[k] * vj[k] + vi[k] * uj[k];
                }
                s *= T::HALF;
            }
        }
        *xp = s;
    }
}

/// x̄ₚ = X_ji for pattern entry p = (i, j), X = sym(UVᴴ).
fn outer_herm<T: Real>(
    u: &[T],
    v: Option<&[T]>,
    r: usize,
    rows: &[u32],
    cols: &[u32],
    xre: &mut [T],
    xim: &mut [T],
) {
    for p in 0..rows.len() {
        let (i, j) = (rows[p] as usize, cols[p] as usize);
        let ui = &u[2 * i * r..2 * (i + 1) * r];
        let uj = &u[2 * j * r..2 * (j + 1) * r];
        let (mut re, mut im) = (T::ZERO, T::ZERO);
        // U_j conj(V_i) summed over columns.
        let mut acc = |a: &[T], b: &[T]| {
            for k in 0..r {
                let (ar, ai) = (a[2 * k], a[2 * k + 1]);
                let (br, bi) = (b[2 * k], b[2 * k + 1]);
                re += ar * br + ai * bi;
                im += ai * br - ar * bi;
            }
        };
        match v {
            None => acc(uj, ui),
            Some(v) => {
                let vi = &v[2 * i * r..2 * (i + 1) * r];
                let vj = &v[2 * j * r..2 * (j + 1) * r];
                acc(uj, vi);
                acc(vj, ui);
                re *= T::HALF;
                im *= T::HALF;
            }
        }
        xre[p] = re;
        xim[p] = im;
    }
}

fn spmm_real<T: Real>(bd: &BlockData, s: &[T], v: &[T], r: usize, out: &mut [T]) {
    for i in 0..bd.n {
        let o = &mut out[i * r..(i + 1) * r];
        o.iter_mut().for_each(|x| *x = T::ZERO);
        for k in bd.adj_ptr[i]..bd.adj_ptr[i + 1] {
            let c = bd.adj_col[k] as usize;
            let sv = s[bd.adj_pat[k] as usize];
            let vc = &v[c * r..(c + 1) * r];
            for q in 0..r {
                o[q] += sv * vc[q];
            }
        }
    }
}

fn spmm_herm<T: Real>(bd: &BlockData, sre: &[T], sim: &[T], v: &[T], r: usize, out: &mut [T]) {
    for i in 0..bd.n {
        let o = &mut out[2 * i * r..2 * (i + 1) * r];
        o.iter_mut().for_each(|x| *x = T::ZERO);
        for k in bd.adj_ptr[i]..bd.adj_ptr[i + 1] {
            let c = bd.adj_col[k] as usize;
            let p = bd.adj_pat[k] as usize;
            let sr = sre[p];
            let si = if bd.adj_conj[k] { -sim[p] } else { sim[p] };
            let vc = &v[2 * c * r..2 * (c + 1) * r];
            for q in 0..r {
                let (vr, vi) = (vc[2 * q], vc[2 * q + 1]);
                o[2 * q] += sr * vr - si * vi;
                o[2 * q + 1] += sr * vi + si * vr;
            }
        }
    }
}
