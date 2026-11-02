//! Per-kernel call counts, flop counts and wall time. Every kernel call
//! also runs inside a `tracing` span named after the kernel.

use std::time::Instant;

use serde::Serialize;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kernel {
    /// x̄ₚ = (U Vᴴ)_{cr} on the union pattern.
    OuterProduct,
    /// 𝒜 x̄.
    SpmvA,
    /// 𝒜ᵀ w.
    SpmvAt,
    /// S·V.
    SpmmS,
    /// L-BFGS two-loop recursion.
    Lbfgs,
    /// Factor axpy, dot, copy.
    Vector,
    /// Quartic line search and other O(m) host work.
    LineSearch,
    /// λ_min of S.
    Eig,
    /// Matrix-free Green's-function applies (FFT convolutions and background solves).
    Green,
    /// Host-device copies.
    Transfer,
}

pub const N_KERNELS: usize = 10;

impl Kernel {
    pub const ALL: [Kernel; N_KERNELS] = [
        Kernel::OuterProduct,
        Kernel::SpmvA,
        Kernel::SpmvAt,
        Kernel::SpmmS,
        Kernel::Lbfgs,
        Kernel::Vector,
        Kernel::LineSearch,
        Kernel::Eig,
        Kernel::Green,
        Kernel::Transfer,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Kernel::OuterProduct => "outer_product",
            Kernel::SpmvA => "spmv_a",
            Kernel::SpmvAt => "spmv_at",
            Kernel::SpmmS => "spmm_s",
            Kernel::Lbfgs => "lbfgs",
            Kernel::Vector => "vector",
            Kernel::LineSearch => "line_search",
            Kernel::Eig => "eig",
            Kernel::Green => "green",
            Kernel::Transfer => "transfer",
        }
    }

    fn idx(self) -> usize {
        self as usize
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Profile {
    pub calls: [u64; N_KERNELS],
    pub flops: [u64; N_KERNELS],
    pub nanos: [u64; N_KERNELS],
}

impl Profile {
    pub fn run<R>(&mut self, k: Kernel, flops: u64, f: impl FnOnce() -> R) -> R {
        let span = tracing::trace_span!("kernel", name = k.name());
        let _entered = span.enter();
        let t = Instant::now();
        let r = f();
        let dt = t.elapsed().as_nanos() as u64;
        let i = k.idx();
        self.calls[i] += 1;
        self.flops[i] += flops;
        self.nanos[i] += dt;
        r
    }

    pub fn since(&self, earlier: &Profile) -> Profile {
        let mut d = Profile::default();
        for i in 0..N_KERNELS {
            d.calls[i] = self.calls[i] - earlier.calls[i];
            d.flops[i] = self.flops[i] - earlier.flops[i];
            d.nanos[i] = self.nanos[i] - earlier.nanos[i];
        }
        d
    }

    pub fn counts(&self) -> Vec<KernelCount> {
        Kernel::ALL
            .iter()
            .map(|k| KernelCount { kernel: k.name(), calls: self.calls[k.idx()], flops: self.flops[k.idx()] })
            .collect()
    }

    pub fn times(&self) -> Vec<KernelTime> {
        Kernel::ALL.iter().map(|k| KernelTime { kernel: k.name(), ns: self.nanos[k.idx()] }).collect()
    }

    pub fn total_nanos(&self) -> u64 {
        self.nanos.iter().sum()
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct KernelCount {
    pub kernel: &'static str,
    pub calls: u64,
    pub flops: u64,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct KernelTime {
    pub kernel: &'static str,
    pub ns: u64,
}
