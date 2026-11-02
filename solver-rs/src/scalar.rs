//! Iteration precision. Factors, operator data and the hot kernels run in a
//! `Real`; the m-sized vectors and the dual stay in f64.

use std::fmt::Debug;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

pub trait Real:
    Copy
    + Debug
    + Default
    + PartialOrd
    + Send
    + Sync
    + 'static
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + MulAssign
    + Gemm
{
    const NAME: &'static str;
    const ZERO: Self;
    const HALF: Self;
    fn from_f64(x: f64) -> Self;
    fn to_f64(self) -> f64;
}

impl Real for f32 {
    const NAME: &'static str = "f32";
    const ZERO: Self = 0.0;
    const HALF: Self = 0.5;
    fn from_f64(x: f64) -> Self {
        x as f32
    }
    fn to_f64(self) -> f64 {
        self as f64
    }
}

impl Real for f64 {
    const NAME: &'static str = "f64";
    const ZERO: Self = 0.0;
    const HALF: Self = 0.5;
    fn from_f64(x: f64) -> Self {
        x
    }
    fn to_f64(self) -> f64 {
        self
    }
}

/// Dense products for blocks whose union pattern is mostly full. All
/// matrices are row-major; faer runs them single-threaded, so the result
/// does not depend on the machine's thread count.
pub trait Gemm: Sized {
    /// c (m×n) = a (m×k) · bᵀ with b stored n×k.
    fn gemm_nt(m: usize, n: usize, k: usize, a: &[Self], b: &[Self], c: &mut [Self]);
    /// c (m×n) = a (m×k) · b (k×n).
    fn gemm_nn(m: usize, n: usize, k: usize, a: &[Self], b: &[Self], c: &mut [Self]);
}

macro_rules! impl_gemm {
    ($t:ty) => {
        impl Gemm for $t {
            fn gemm_nt(m: usize, n: usize, k: usize, a: &[Self], b: &[Self], c: &mut [Self]) {
                use faer::{Accum, MatMut, MatRef, Par};
                let a = MatRef::from_row_major_slice(a, m, k);
                let b = MatRef::from_row_major_slice(b, n, k);
                let c = MatMut::from_row_major_slice_mut(c, m, n);
                faer::linalg::matmul::matmul(c, Accum::Replace, a, b.transpose(), 1.0, Par::Seq);
            }
            fn gemm_nn(m: usize, n: usize, k: usize, a: &[Self], b: &[Self], c: &mut [Self]) {
                use faer::{Accum, MatMut, MatRef, Par};
                let a = MatRef::from_row_major_slice(a, m, k);
                let b = MatRef::from_row_major_slice(b, k, n);
                let c = MatMut::from_row_major_slice_mut(c, m, n);
                faer::linalg::matmul::matmul(c, Accum::Replace, a, b, 1.0, Par::Seq);
            }
        }
    };
}
impl_gemm!(f32);
impl_gemm!(f64);
