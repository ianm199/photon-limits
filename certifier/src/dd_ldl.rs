//! Unpivoted supernodal LDL^H in double-double arithmetic, on the symbolic
//! structure of `sparse_bound::Factorizer`. It only produces a witness: the
//! certificate counts the witness's negative pivots and bounds its residual
//! itself, so nothing here is trusted.
//!
//! Each value is an unevaluated sum hi + lo of two binary64 numbers. The
//! factor's backward error is then of order 2^-104 times the growth
//! |X||D||X^H|, where a binary64 factor's is of order 2^-53 times it.

use faer::c64;

use crate::error::CertError;

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

#[inline]
fn fast_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}

#[inline]
fn split(a: f64) -> (f64, f64) {
    let c = 134_217_729.0 * a;
    let hi = c - (c - a);
    (hi, a - hi)
}

#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    if cfg!(target_feature = "fma") {
        (p, a.mul_add(b, -p))
    } else {
        let (ah, al) = split(a);
        let (bh, bl) = split(b);
        (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
    }
}

/// A double-double number h + l with |l| <= ulp(h) / 2 after every operation.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Dd {
    pub h: f64,
    pub l: f64,
}

impl Dd {
    #[inline]
    pub fn from(x: f64) -> Self {
        Self { h: x, l: 0.0 }
    }
    #[inline]
    fn norm(s: f64, e: f64) -> Self {
        let (h, l) = two_sum(s, e);
        Self { h, l }
    }
    #[inline]
    pub fn finite(self) -> bool {
        self.h.is_finite() && self.l.is_finite()
    }
}

impl std::ops::Add for Dd {
    type Output = Self;
    #[inline]
    fn add(self, o: Self) -> Self {
        let (s, e) = two_sum(self.h, o.h);
        Self::norm(s, e + (self.l + o.l))
    }
}

impl std::ops::Neg for Dd {
    type Output = Self;
    #[inline]
    fn neg(self) -> Self {
        Self {
            h: -self.h,
            l: -self.l,
        }
    }
}

impl std::ops::Sub for Dd {
    type Output = Self;
    #[inline]
    fn sub(self, o: Self) -> Self {
        self + (-o)
    }
}

impl std::ops::Mul for Dd {
    type Output = Self;
    #[inline]
    fn mul(self, o: Self) -> Self {
        let (p, e) = two_prod(self.h, o.h);
        let (h, l) = fast_two_sum(p, e + (self.h * o.l + self.l * o.h));
        Self { h, l }
    }
}

impl std::ops::Div for Dd {
    type Output = Self;
    #[inline]
    fn div(self, o: Self) -> Self {
        let q1 = self.h / o.h;
        let r = self - o * Self::from(q1);
        let q2 = r.h / o.h;
        let r = r - o * Self::from(q2);
        let q3 = r.h / o.h;
        let (h, l) = fast_two_sum(q1, q2);
        Self { h, l } + Self::from(q3)
    }
}

/// Complex double-double.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Zd {
    pub re: Dd,
    pub im: Dd,
}

impl Zd {
    #[inline]
    pub fn from(z: c64) -> Self {
        Self {
            re: Dd::from(z.re),
            im: Dd::from(z.im),
        }
    }
    #[inline]
    fn conj(self) -> Self {
        Self {
            re: self.re,
            im: -self.im,
        }
    }
    #[inline]
    fn scale(self, d: Dd) -> Self {
        Self {
            re: self.re * d,
            im: self.im * d,
        }
    }
    #[inline]
    fn div_real(self, d: Dd) -> Self {
        Self {
            re: self.re / d,
            im: self.im / d,
        }
    }
    #[inline]
    fn sub(self, o: Self) -> Self {
        Self {
            re: self.re - o.re,
            im: self.im - o.im,
        }
    }
}

/// Compensated accumulator of complex products: leading parts summed by
/// TwoSum, every error term summed plainly (Ogita, Rump and Oishi's Dot2).
#[derive(Clone, Copy, Default)]
struct Acc {
    rh: f64,
    rl: f64,
    ih: f64,
    il: f64,
}

/// A multiplier t with its leading parts pre-split for TwoProduct.
#[derive(Clone, Copy)]
struct Mult {
    t: Zd,
}

impl Acc {
    /// self += x t.
    #[inline]
    fn mac(&mut self, x: Zd, m: &Mult) {
        let t = m.t;
        // re = xr tr - xi ti
        let (p1, e1) = two_prod(x.re.h, t.re.h);
        let (p2, e2) = two_prod(x.im.h, t.im.h);
        let c1 = x.re.h * t.re.l + x.re.l * t.re.h;
        let c2 = x.im.h * t.im.l + x.im.l * t.im.h;
        let (s, f1) = two_sum(self.rh, p1);
        let (s, f2) = two_sum(s, -p2);
        self.rh = s;
        self.rl += ((e1 - e2) + (c1 - c2)) + (f1 + f2);
        // im = xr ti + xi tr
        let (p3, e3) = two_prod(x.re.h, t.im.h);
        let (p4, e4) = two_prod(x.im.h, t.re.h);
        let c3 = x.re.h * t.im.l + x.re.l * t.im.h;
        let c4 = x.im.h * t.re.l + x.im.l * t.re.h;
        let (s, f3) = two_sum(self.ih, p3);
        let (s, f4) = two_sum(s, p4);
        self.ih = s;
        self.il += ((e3 + e4) + (c3 + c4)) + (f3 + f4);
    }
    #[inline]
    fn value(&self) -> Zd {
        Zd {
            re: Dd::norm(self.rh, self.rl),
            im: Dd::norm(self.ih, self.il),
        }
    }
}

/// The supernodal structure: supernode s holds columns begin[s]..begin[s+1]
/// and the rows `pattern(s)` below them; its values are a dense column-major
/// block of (ncols + pattern len) rows and ncols columns.
pub struct Structure {
    pub n: usize,
    pub begin: Vec<usize>,
    pub pat_ptr: Vec<usize>,
    pub pat: Vec<usize>,
}

impl Structure {
    fn ncols(&self, s: usize) -> usize {
        self.begin[s + 1] - self.begin[s]
    }
    fn pattern(&self, s: usize) -> &[usize] {
        &self.pat[self.pat_ptr[s]..self.pat_ptr[s + 1]]
    }
    fn nrows(&self, s: usize) -> usize {
        self.ncols(s) + self.pattern(s).len()
    }
    fn n_super(&self) -> usize {
        self.begin.len() - 1
    }
}

/// The double-double factor: one dense block per supernode, with D on the
/// diagonal of each top block and the unit lower factor below it.
pub struct DdFactor {
    pub blocks: Vec<Vec<Zd>>,
}

/// Lower triangle of the permuted matrix, by column: (row, value), row >= col.
pub type PermLower = Vec<Vec<(usize, c64)>>;

/// Panel width of the dense front factorization.
const PANEL: usize = 32;

fn supernode_of(st: &Structure) -> Vec<usize> {
    let mut of = vec![0usize; st.n];
    for s in 0..st.n_super() {
        of[st.begin[s]..st.begin[s + 1]].fill(s);
    }
    of
}

/// Local row of global row `r` in supernode s's block.
#[inline]
fn local_row(st: &Structure, s: usize, r: usize) -> Option<usize> {
    let (b, e) = (st.begin[s], st.begin[s + 1]);
    if r >= b && r < e {
        return Some(r - b);
    }
    st.pattern(s)
        .binary_search(&r)
        .ok()
        .map(|q| st.ncols(s) + q)
}

/// Applies the updates of every descendant in `upd` to the columns
/// [c0, c1) (local) of supernode s, given as a column-major buffer of nrows
/// rows starting at local column c0.
fn pull(
    st: &Structure,
    s: usize,
    upd: &[usize],
    blocks: &[Vec<Zd>],
    c0: usize,
    c1: usize,
    buf: &mut [Zd],
) -> Result<(), CertError> {
    let nr = st.nrows(s);
    let b_s = st.begin[s];
    let mut acc: Vec<Acc> = Vec::new();
    let mut lrow: Vec<usize> = Vec::new();
    let mut ts: Vec<Mult> = Vec::new();
    for &d in upd {
        let pd = st.pattern(d);
        let ncd = st.ncols(d);
        let nrd = st.nrows(d);
        let ld = &blocks[d];
        let q0 = pd.partition_point(|&r| r < b_s + c0);
        let q1 = pd.partition_point(|&r| r < b_s + c1);
        if q0 == q1 {
            continue;
        }
        // local rows in s of d's pattern rows from q0 on
        lrow.clear();
        for &r in &pd[q0..] {
            lrow.push(
                local_row(st, s, r).ok_or_else(|| {
                    CertError::Numerical("descendant row outside the front".into())
                })?,
            );
        }
        for q in q0..q1 {
            let jc = pd[q] - b_s - c0;
            ts.clear();
            for k in 0..ncd {
                let dk = ld[k * nrd + k].re;
                let x = ld[k * nrd + ncd + q];
                ts.push(Mult {
                    t: x.conj().scale(dk),
                });
            }
            let len = pd.len() - q;
            acc.clear();
            acc.resize(len, Acc::default());
            for (k, m) in ts.iter().enumerate() {
                let col = &ld[k * nrd + ncd + q..k * nrd + ncd + pd.len()];
                for (a, &x) in acc.iter_mut().zip(col) {
                    a.mac(x, m);
                }
            }
            for (ii, a) in acc.iter().enumerate() {
                let lr = lrow[q - q0 + ii];
                let p = jc * nr + lr;
                buf[p] = buf[p].sub(a.value());
            }
        }
    }
    Ok(())
}

/// Columns of a block, split into `parts` contiguous ranges of near-equal
/// lower-trapezoid work.
fn col_chunks(nr: usize, c0: usize, nc: usize, parts: usize) -> Vec<(usize, usize)> {
    let work = |c: usize| (nr - c) as f64;
    let total: f64 = (c0..nc).map(work).sum();
    let mut out = Vec::new();
    let mut start = c0;
    let mut acc = 0.0;
    for c in c0..nc {
        acc += work(c);
        if acc >= total * (out.len() + 1) as f64 / parts as f64 && out.len() + 1 < parts {
            out.push((start, c + 1));
            start = c + 1;
        }
    }
    if start < nc {
        out.push((start, nc));
    }
    out
}

/// Dense unpivoted LDL^H of a block (nr rows, nc columns), in place: D on
/// the diagonal, the unit lower factor below. Panels of PANEL columns; the
/// update of a panel by all earlier columns runs on `threads` threads over
/// row ranges.
fn dense_ldl(blk: &mut [Zd], nr: usize, nc: usize, threads: usize) -> Result<(), CertError> {
    let mut p0 = 0;
    while p0 < nc {
        let p1 = (p0 + PANEL).min(nc);
        if p0 > 0 {
            // W[k][j] = d_j conj(L[k, j]) for k in the panel, j < p0.
            let w: Vec<Vec<Mult>> = (p0..p1)
                .map(|k| {
                    (0..p0)
                        .map(|j| Mult {
                            t: blk[j * nr + k].conj().scale(blk[j * nr + j].re),
                        })
                        .collect()
                })
                .collect();
            let rows = nr - p0;
            let parts = if threads > 1 && rows * p0 > 20_000 {
                threads * 2
            } else {
                1
            };
            let chunk = rows.div_ceil(parts);
            let blk_ro: &[Zd] = blk;
            let res = crate::par::par_map(parts, threads, |t| {
                let r0 = p0 + t * chunk;
                let r1 = (r0 + chunk).min(nr);
                let mut out: Vec<(usize, usize, Zd)> = Vec::new();
                if r0 >= r1 {
                    return out;
                }
                for (kk, wk) in w.iter().enumerate() {
                    let k = p0 + kk;
                    let lo = r0.max(k);
                    if lo >= r1 {
                        continue;
                    }
                    let mut acc = vec![Acc::default(); r1 - lo];
                    for (j, m) in wk.iter().enumerate() {
                        let col = &blk_ro[j * nr + lo..j * nr + r1];
                        for (a, &x) in acc.iter_mut().zip(col) {
                            a.mac(x, m);
                        }
                    }
                    for (ii, a) in acc.iter().enumerate() {
                        out.push((lo + ii, k, a.value()));
                    }
                }
                out
            });
            for part in res {
                for (i, k, v) in part {
                    let p = k * nr + i;
                    blk[p] = blk[p].sub(v);
                }
            }
        }
        for k in p0..p1 {
            for j in p0..k {
                let m = Mult {
                    t: blk[j * nr + k].conj().scale(blk[j * nr + j].re),
                };
                let mut acc = vec![Acc::default(); nr - k];
                for (a, &x) in acc.iter_mut().zip(&blk[j * nr + k..j * nr + nr]) {
                    a.mac(x, &m);
                }
                for (ii, a) in acc.iter().enumerate() {
                    let p = k * nr + k + ii;
                    blk[p] = blk[p].sub(a.value());
                }
            }
            let dk = blk[k * nr + k].re;
            if !(dk.finite() && dk.h != 0.0) {
                return Err(CertError::Numerical("zero or non-finite pivot".into()));
            }
            blk[k * nr + k] = Zd {
                re: dk,
                im: Dd::default(),
            };
            for i in k + 1..nr {
                let p = k * nr + i;
                blk[p] = blk[p].div_real(dk);
                if !(blk[p].re.finite() && blk[p].im.finite()) {
                    return Err(CertError::Numerical("non-finite factor entry".into()));
                }
            }
        }
        p0 = p1;
    }
    Ok(())
}

/// Factors the permuted matrix `a` (lower triangle by column) on structure
/// `st` with `threads` threads. Supernodes are processed by height in the
/// assembly tree; a level with fewer supernodes than threads runs them one
/// at a time with threads inside each.
pub fn factor(st: &Structure, a: &PermLower, threads: usize) -> Result<DdFactor, CertError> {
    let ns = st.n_super();
    let sn_of = supernode_of(st);
    let mut upd: Vec<Vec<usize>> = vec![Vec::new(); ns];
    let mut height = vec![0usize; ns];
    for d in 0..ns {
        let mut last = usize::MAX;
        for &r in st.pattern(d) {
            let s = sn_of[r];
            if s <= d {
                return Err(CertError::Numerical("supernodes not in postorder".into()));
            }
            if s != last {
                upd[s].push(d);
                last = s;
            }
        }
        if let Some(&r) = st.pattern(d).first() {
            let p = sn_of[r];
            height[p] = height[p].max(height[d] + 1);
        }
    }
    let hmax = height.iter().copied().max().unwrap_or(0);
    let mut levels: Vec<Vec<usize>> = vec![Vec::new(); hmax + 1];
    for (s, &h) in height.iter().enumerate() {
        levels[h].push(s);
    }
    let mut blocks: Vec<Vec<Zd>> = vec![Vec::new(); ns];
    let assemble = |s: usize| -> Result<Vec<Zd>, CertError> {
        let nr = st.nrows(s);
        let nc = st.ncols(s);
        let mut blk = vec![Zd::default(); nr * nc];
        for jj in 0..nc {
            let j = st.begin[s] + jj;
            for &(i, v) in &a[j] {
                let lr = local_row(st, s, i).ok_or_else(|| {
                    CertError::Numerical("matrix entry outside the symbolic pattern".into())
                })?;
                blk[jj * nr + lr] = Zd::from(v);
            }
        }
        Ok(blk)
    };
    for level in &levels {
        if level.len() >= threads.max(1) * 2 || threads <= 1 {
            let res = crate::par::par_map(level.len(), threads, |t| {
                let s = level[t];
                let mut blk = assemble(s)?;
                let (nr, nc) = (st.nrows(s), st.ncols(s));
                pull(st, s, &upd[s], &blocks, 0, nc, &mut blk)?;
                dense_ldl(&mut blk, nr, nc, 1)?;
                Ok::<_, CertError>(blk)
            });
            for (t, r) in res.into_iter().enumerate() {
                blocks[level[t]] = r?;
            }
        } else {
            for &s in level {
                let mut blk = assemble(s)?;
                let (nr, nc) = (st.nrows(s), st.ncols(s));
                let chunks = col_chunks(nr, 0, nc, threads * 2);
                let blocks_ro = &blocks;
                let parts = crate::par::par_map(chunks.len(), threads, |t| {
                    let (c0, c1) = chunks[t];
                    let mut buf = blk[c0 * nr..c1 * nr].to_vec();
                    pull(st, s, &upd[s], blocks_ro, c0, c1, &mut buf)?;
                    Ok::<_, CertError>(buf)
                });
                for (t, p) in parts.into_iter().enumerate() {
                    let (c0, c1) = chunks[t];
                    blk[c0 * nr..c1 * nr].copy_from_slice(&p?);
                }
                dense_ldl(&mut blk, nr, nc, threads)?;
                blocks[s] = blk;
            }
        }
    }
    Ok(DdFactor { blocks })
}
