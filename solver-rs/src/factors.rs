//! Low-rank factors for all blocks in one flat vector.
//!
//! Block b is row-major n×r. A Hermitian block stores each entry as
//! (re, im). The flat real dot product is Re⟨U, V⟩ for every kind, so
//! L-BFGS and line searches treat the factors as one real vector.

use crate::layout::{BlockKind, Layout};
use crate::rng::Rng;
use crate::scalar::Real;
use crate::types::BlockIdx;

#[derive(Clone, Debug, PartialEq)]
pub struct Factors<T> {
    kinds: Vec<BlockKind>,
    n: Vec<usize>,
    r: Vec<usize>,
    off: Vec<usize>,
    data: Vec<T>,
}

fn width(kind: BlockKind) -> usize {
    match kind {
        BlockKind::Herm => 2,
        BlockKind::Sym | BlockKind::Lp => 1,
    }
}

impl<T: Real> Factors<T> {
    pub fn zeros(layout: &Layout, ranks: &[usize]) -> Self {
        let mut kinds = Vec::with_capacity(layout.blocks.len());
        let mut n = Vec::with_capacity(layout.blocks.len());
        let mut r = Vec::with_capacity(layout.blocks.len());
        let mut off = Vec::with_capacity(layout.blocks.len() + 1);
        let mut total = 0;
        for (b, spec) in layout.blocks.iter().enumerate() {
            let rank = match spec.kind {
                BlockKind::Lp => 1,
                _ => ranks.get(b).copied().unwrap_or(1).max(1),
            };
            kinds.push(spec.kind);
            n.push(spec.n);
            r.push(rank);
            off.push(total);
            total += spec.n * rank * width(spec.kind);
        }
        off.push(total);
        Factors { kinds, n, r, off, data: vec![T::ZERO; total] }
    }

    /// Gaussian entries with variance 1/r per real component pair, so each
    /// row of X = VVᴴ starts with a diagonal near 1.
    pub fn random(layout: &Layout, ranks: &[usize], rng: &mut Rng) -> Self {
        let mut f = Self::zeros(layout, ranks);
        for b in 0..f.kinds.len() {
            let scale = match f.kinds[b] {
                BlockKind::Lp => 1.0,
                BlockKind::Sym => 1.0 / (f.r[b] as f64).sqrt(),
                BlockKind::Herm => 1.0 / (2.0 * f.r[b] as f64).sqrt(),
            };
            let (lo, hi) = (f.off[b], f.off[b + 1]);
            for x in &mut f.data[lo..hi] {
                *x = T::from_f64(scale * rng.normal());
            }
        }
        f
    }

    pub fn zeros_like(&self) -> Self {
        Factors {
            kinds: self.kinds.clone(),
            n: self.n.clone(),
            r: self.r.clone(),
            off: self.off.clone(),
            data: vec![T::ZERO; self.data.len()],
        }
    }

    /// The same factors in f64.
    pub fn to_f64(&self) -> Factors<f64> {
        Factors {
            kinds: self.kinds.clone(),
            n: self.n.clone(),
            r: self.r.clone(),
            off: self.off.clone(),
            data: self.data.iter().map(|x| x.to_f64()).collect(),
        }
    }

    /// Factors of the given ranks holding `data`, or None when its length
    /// does not match the shape.
    pub fn from_data(layout: &Layout, ranks: &[usize], data: Vec<T>) -> Option<Self> {
        let mut f = Self::zeros(layout, ranks);
        if f.data.len() != data.len() {
            return None;
        }
        f.data = data;
        Some(f)
    }

    pub fn same_shape(&self, other: &Self) -> bool {
        self.r == other.r && self.n == other.n && self.kinds == other.kinds
    }

    pub fn n_blocks(&self) -> usize {
        self.kinds.len()
    }
    pub fn kind(&self, b: BlockIdx) -> BlockKind {
        self.kinds[b.get()]
    }
    pub fn n(&self, b: BlockIdx) -> usize {
        self.n[b.get()]
    }
    pub fn rank(&self, b: BlockIdx) -> usize {
        self.r[b.get()]
    }
    pub fn ranks(&self) -> Vec<usize> {
        self.r.clone()
    }
    pub fn block(&self, b: BlockIdx) -> &[T] {
        &self.data[self.off[b.get()]..self.off[b.get() + 1]]
    }
    pub fn block_mut(&mut self, b: BlockIdx) -> &mut [T] {
        let (lo, hi) = (self.off[b.get()], self.off[b.get() + 1]);
        &mut self.data[lo..hi]
    }
    pub fn data(&self) -> &[T] {
        &self.data
    }
    pub fn data_mut(&mut self) -> &mut [T] {
        &mut self.data
    }
    pub fn len(&self) -> usize {
        self.data.len()
    }
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }
    pub fn bytes(&self) -> usize {
        self.data.len() * std::mem::size_of::<T>()
    }

    pub fn dot(&self, other: &Self) -> T {
        let mut s = T::ZERO;
        for (a, b) in self.data.iter().zip(&other.data) {
            s += *a * *b;
        }
        s
    }

    pub fn norm(&self) -> f64 {
        self.dot(self).to_f64().max(0.0).sqrt()
    }

    pub fn axpy(&mut self, a: T, x: &Self) {
        for (y, x) in self.data.iter_mut().zip(&x.data) {
            *y += a * *x;
        }
    }

    pub fn scale(&mut self, a: T) {
        for y in &mut self.data {
            *y *= a;
        }
    }

    pub fn copy_from(&mut self, x: &Self) {
        self.data.copy_from_slice(&x.data);
    }

    pub fn fill_zero(&mut self) {
        self.data.iter_mut().for_each(|x| *x = T::ZERO);
    }

    /// The same factors with one zero column appended to block b.
    pub fn with_new_column(&self, b: BlockIdx) -> Self {
        let bi = b.get();
        let mut r = self.r.clone();
        if self.kinds[bi] != BlockKind::Lp {
            r[bi] += 1;
        }
        let mut off = Vec::with_capacity(self.off.len());
        let mut total = 0;
        for i in 0..self.kinds.len() {
            off.push(total);
            total += self.n[i] * r[i] * width(self.kinds[i]);
        }
        off.push(total);
        let mut data = vec![T::ZERO; total];
        for i in 0..self.kinds.len() {
            let w = width(self.kinds[i]);
            let (ro, rn) = (self.r[i], r[i]);
            for row in 0..self.n[i] {
                let src = self.off[i] + row * ro * w;
                let dst = off[i] + row * rn * w;
                data[dst..dst + ro * w].copy_from_slice(&self.data[src..src + ro * w]);
            }
        }
        Factors { kinds: self.kinds.clone(), n: self.n.clone(), r, off, data }
    }

    /// Writes the vector u (length n, or 2n interleaved for Hermitian)
    /// into the last column of block b. For an LP block u is the whole block.
    pub fn set_last_column(&mut self, b: BlockIdx, u: &[f64]) {
        let bi = b.get();
        let w = width(self.kinds[bi]);
        let r = self.r[bi];
        let off = self.off[bi];
        for row in 0..self.n[bi] {
            for c in 0..w {
                if let Some(&x) = u.get(row * w + c) {
                    self.data[off + (row * r + r - 1) * w + c] = T::from_f64(x);
                }
            }
        }
    }
}
