//! L-BFGS two-loop recursion over the flat factor vector.

use std::collections::VecDeque;

use crate::factors::Factors;
use crate::profile::{Kernel, Profile};
use crate::scalar::Real;

pub struct Lbfgs<T> {
    mem: usize,
    pairs: VecDeque<(Factors<T>, Factors<T>, T)>,
}

impl<T: Real> Lbfgs<T> {
    pub fn new(mem: usize) -> Self {
        Lbfgs { mem, pairs: VecDeque::with_capacity(mem) }
    }

    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }

    pub fn clear(&mut self) {
        self.pairs.clear();
    }

    pub fn bytes(&self) -> usize {
        self.pairs.iter().map(|(s, y, _)| s.bytes() + y.bytes()).sum()
    }

    /// Stores (s, y) when sᵀy is positive; returns whether it did.
    pub fn push(&mut self, s: Factors<T>, y: Factors<T>, prof: &mut Profile) -> bool {
        let n = s.len() as u64;
        let sy = prof.run(Kernel::Lbfgs, 2 * n, || s.dot(&y));
        if !(sy.to_f64() > 0.0) || !sy.to_f64().is_finite() {
            return false;
        }
        if self.pairs.len() == self.mem {
            self.pairs.pop_front();
        }
        self.pairs.push_back((s, y, sy));
        true
    }

    /// out = −H·g.
    pub fn direction(&self, g: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile) {
        self.direction_h0(g, out, prof, None);
    }

    /// As `direction`, with `h0` as the initial inverse Hessian in place of the
    /// scalar sᵀy/yᵀy, scaled by sᵀy/yᵀ·h0·y (the PrecGD preconditioner when given).
    pub fn direction_h0(&self, g: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile, h0: Option<&dyn Fn(&mut Factors<T>)>) {
        let k = self.pairs.len() as u64;
        let n = g.len() as u64;
        prof.run(Kernel::Lbfgs, (8 * k + 3) * n, || {
            out.copy_from(g);
            let mut alpha = Vec::with_capacity(self.pairs.len());
            for (s, y, sy) in self.pairs.iter().rev() {
                let a = s.dot(out) / *sy;
                out.axpy(-a, y);
                alpha.push(a);
            }
            if let Some(h) = h0 {
                h(out);
                if let Some((_, y, sy)) = self.pairs.back() {
                    let mut py = y.clone();
                    h(&mut py);
                    let ypy = y.dot(&py);
                    if ypy.to_f64() > 0.0 {
                        out.scale(*sy / ypy);
                    }
                }
            } else if let Some((_, y, sy)) = self.pairs.back() {
                let yy = y.dot(y);
                if yy.to_f64() > 0.0 {
                    out.scale(*sy / yy);
                }
            }
            for ((s, y, sy), a) in self.pairs.iter().zip(alpha.iter().rev()) {
                let bta = y.dot(out) / *sy;
                out.axpy(*a - bta, s);
            }
            out.scale(-T::from_f64(1.0));
        });
    }
}
