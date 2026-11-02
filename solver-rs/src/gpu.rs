//! f32 device operator for SDPA instances, behind the `gpu` feature.
//!
//! The data layout is the sparse operator's (union patterns, 𝒜 by rows and
//! by pattern). The four data kernels run on the device:
//! - compressed outer product: one thread per pattern entry (NVRTC);
//! - 𝒜x̄ and 𝒜ᵀw: CSR SpMV, one thread per row (NVRTC);
//! - S·V: one thread per (row, column) over the full-row adjacency (NVRTC);
//! - dense blocks: X = UVᵀ and S·V as cuBLAS sgemm, with gather/scatter kernels.
//! Each thread sums in a fixed order, so results do not depend on scheduling.
//! The ALM loop, L-BFGS and the f64 dual stay on the host; factors cross
//! the bus once per operator call and the trace counts that as `transfer`.
//! λ_min uses the host f64 copy of the data.
//!
//! Hermitian blocks are not ported; construction refuses them.

#![allow(unsafe_code)]

use std::sync::Arc;

use cudarc::cublas::sys::cublasOperation_t;
use cudarc::cublas::{CudaBlas, Gemm, GemmConfig};
use cudarc::cufft::{CudaFft, FftDirection, sys as fftsys};
use cudarc::driver::{CudaContext, CudaFunction, CudaModule, CudaSlice, CudaStream, LaunchConfig, PushKernelArg};
use cudarc::nvrtc::compile_ptx;

use crate::eig::EigPair;
use crate::error::SolverError;
use crate::factors::Factors;
use crate::layout::{BlockKind, Layout};
use crate::model::Model;
use crate::operator::{Scaling, SdpOperator, SparseOperator};
use crate::profile::{Kernel, Profile};
use crate::types::BlockIdx;

const KERNELS: &str = r#"
extern "C" __global__ void outer_same(const float* u, int off, int r, const int* rows, const int* cols, int np, float* x) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    const float* ui = u + off + rows[p] * r;
    const float* uj = u + off + cols[p] * r;
    float s = 0.0f;
    for (int k = 0; k < r; k++) s += ui[k] * uj[k];
    x[p] = s;
}
extern "C" __global__ void outer_cross(const float* u, const float* v, int off, int r, const int* rows, const int* cols, int np, float* x) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    int i = off + rows[p] * r, j = off + cols[p] * r;
    float s = 0.0f;
    for (int k = 0; k < r; k++) s += u[i + k] * v[j + k] + v[i + k] * u[j + k];
    x[p] = 0.5f * s;
}
extern "C" __global__ void csr_spmv(const int* ptr, const int* idx, const float* val, const float* x, float* y, int nrows) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nrows) return;
    float s = 0.0f;
    for (int q = ptr[i]; q < ptr[i + 1]; q++) s += val[q] * x[idx[q]];
    y[i] = s;
}
extern "C" __global__ void csr_spmv_warp(const int* ptr, const int* idx, const float* val, const float* x, float* y, int nrows) {
    int warp = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    int lane = threadIdx.x % 32;
    if (warp >= nrows) return;
    float s = 0.0f;
    for (int q = ptr[warp] + lane; q < ptr[warp + 1]; q += 32) s += val[q] * x[idx[q]];
    for (int off = 16; off > 0; off /= 2) s += __shfl_down_sync(0xffffffff, s, off);
    if (lane == 0) y[warp] = s;
}
extern "C" __global__ void spmm_adj(const int* aptr, const int* acol, const int* apat, const float* s, const float* v, int off, int r, int n, float* out) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= n * r) return;
    int i = t / r, k = t % r;
    float acc = 0.0f;
    for (int q = aptr[i]; q < aptr[i + 1]; q++) acc += s[apat[q]] * v[off + acol[q] * r + k];
    out[off + i * r + k] = acc;
}
extern "C" __global__ void gather_pat(const float* X, int n, const int* rows, const int* cols, int np, int cross, float* x) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    int i = rows[p], j = cols[p];
    x[p] = cross ? 0.5f * (X[i * n + j] + X[j * n + i]) : X[i * n + j];
}
extern "C" __global__ void scatter_pat(const float* s, int n, const int* rows, const int* cols, int np, float* S) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    int i = rows[p], j = cols[p];
    S[i * n + j] = s[p];
    S[j * n + i] = s[p];
}
extern "C" __global__ void cmul(float2* a, const float2* k, int nk, int total) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= total) return;
    float2 x = a[t], y = k[t % nk];
    a[t] = make_float2(x.x * y.x - x.y * y.y, x.x * y.y + x.y * y.x);
}
"#;

fn gerr(what: &str, e: impl std::fmt::Debug) -> SolverError {
    SolverError::Numerical(format!("gpu {what}: {e:?}"))
}

fn cfg(n: usize) -> LaunchConfig {
    let threads = 256u32;
    LaunchConfig { grid_dim: ((n as u32).div_ceil(threads).max(1), 1, 1), block_dim: (threads, 1, 1), shared_mem_bytes: 0 }
}

struct Funcs {
    outer_same: CudaFunction,
    outer_cross: CudaFunction,
    csr_spmv: CudaFunction,
    csr_spmv_warp: CudaFunction,
    spmm_adj: CudaFunction,
    gather_pat: CudaFunction,
    scatter_pat: CudaFunction,
    cmul: CudaFunction,
}

/// A device context with the solver's kernels compiled.
pub struct Device {
    pub stream: Arc<CudaStream>,
    blas: CudaBlas,
    f: Funcs,
    _module: Arc<CudaModule>,
    pub name: String,
}

impl Device {
    pub fn new(ordinal: usize) -> Result<Self, SolverError> {
        let ctx = CudaContext::new(ordinal).map_err(|e| gerr("context", e))?;
        let name = ctx.name().unwrap_or_else(|_| "unknown".into());
        let stream = ctx.default_stream();
        let ptx = compile_ptx(KERNELS).map_err(|e| gerr("nvrtc", e))?;
        let module = ctx.load_module(ptx).map_err(|e| gerr("module", e))?;
        let get = |n: &str| module.load_function(n).map_err(|e| gerr(n, e));
        let f = Funcs {
            outer_same: get("outer_same")?,
            outer_cross: get("outer_cross")?,
            csr_spmv: get("csr_spmv")?,
            csr_spmv_warp: get("csr_spmv_warp")?,
            spmm_adj: get("spmm_adj")?,
            gather_pat: get("gather_pat")?,
            scatter_pat: get("scatter_pat")?,
            cmul: get("cmul")?,
        };
        let blas = CudaBlas::new(stream.clone()).map_err(|e| gerr("cublas", e))?;
        Ok(Device { stream, blas, f, _module: module, name })
    }

    fn sync(&self) -> Result<(), SolverError> {
        self.stream.synchronize().map_err(|e| gerr("sync", e))
    }

    fn up<T: cudarc::driver::DeviceRepr>(&self, v: &[T]) -> Result<CudaSlice<T>, SolverError> {
        self.stream.clone_htod(v).map_err(|e| gerr("upload", e))
    }

    /// Times `reps` batched 2D convolutions (forward FFT, pointwise product,
    /// inverse FFT) of `batch` fields on an nr×nc grid. Returns seconds per
    /// single-field convolution.
    pub fn bench_conv(&self, nr: usize, nc: usize, batch: usize, reps: usize) -> Result<f64, SolverError> {
        let n = nr * nc;
        let plan = CudaFft::plan_many(
            &[nr as i32, nc as i32],
            None,
            1,
            n as i32,
            None,
            1,
            n as i32,
            fftsys::cufftType::CUFFT_C2C,
            batch as i32,
            self.stream.clone(),
        )
        .map_err(|e| gerr("cufft plan", e))?;
        let host: Vec<fftsys::float2> = (0..n * batch).map(|i| fftsys::float2 { x: (i % 7) as f32, y: 0.5 }).collect();
        let mut a = self.up(&host)?;
        let kern = self.up(&host[..n])?;
        let mut b = self.stream.alloc_zeros::<fftsys::float2>(n * batch).map_err(|e| gerr("alloc", e))?;
        let total = (n * batch) as i32;
        let nk = n as i32;
        let run = |a: &mut CudaSlice<fftsys::float2>, b: &mut CudaSlice<fftsys::float2>| -> Result<(), SolverError> {
            plan.exec_c2c(a, b, FftDirection::Forward).map_err(|e| gerr("fft", e))?;
            let mut l = self.stream.launch_builder(&self.f.cmul);
            l.arg(&mut *b).arg(&kern).arg(&nk).arg(&total);
            // SAFETY: cmul reads `kern` (nk elements) and updates `b` (total
            // elements); both buffers were allocated with exactly those sizes.
            unsafe { l.launch(cfg(n * batch)) }.map_err(|e| gerr("cmul", e))?;
            plan.exec_c2c(b, a, FftDirection::Inverse).map_err(|e| gerr("ifft", e))?;
            Ok(())
        };
        run(&mut a, &mut b)?;
        self.sync()?;
        let t = std::time::Instant::now();
        for _ in 0..reps {
            run(&mut a, &mut b)?;
        }
        self.sync()?;
        Ok(t.elapsed().as_secs_f64() / (reps * batch) as f64)
    }
}

struct DevBlock {
    n: usize,
    dense: bool,
    pat_off: usize,
    np: usize,
    rows: CudaSlice<i32>,
    cols: CudaSlice<i32>,
    adj_ptr: CudaSlice<i32>,
    adj_col: CudaSlice<i32>,
    adj_pat: CudaSlice<i32>,
    adj_len: usize,
    scratch: std::cell::RefCell<Option<CudaSlice<f32>>>,
}

struct DevCsr {
    ptr: CudaSlice<i32>,
    idx: CudaSlice<i32>,
    val: CudaSlice<f32>,
    rows: usize,
    nnz: usize,
}

impl DevCsr {
    /// y = A x. Rows averaging more than 16 entries get one warp each, summed
    /// by a fixed shuffle tree; short rows get one thread each.
    fn spmv(&self, d: &Device, x: &CudaSlice<f32>, y: &mut CudaSlice<f32>) -> Result<(), SolverError> {
        let rows = self.rows as i32;
        let warp = self.nnz > 16 * self.rows;
        let f = if warp { &d.f.csr_spmv_warp } else { &d.f.csr_spmv };
        let mut l = d.stream.launch_builder(f);
        l.arg(&self.ptr).arg(&self.idx).arg(&self.val).arg(x).arg(y).arg(&rows);
        let threads = if warp { 32 * self.rows } else { self.rows };
        // SAFETY: CSR arrays are consistent (built from the host operator); x has
        // as many entries as the column count and y has `rows` entries.
        unsafe { l.launch(cfg(threads)) }.map_err(|e| gerr("spmv", e))?;
        Ok(())
    }
}

pub struct GpuOperator {
    host: SparseOperator<f32>,
    dev: Device,
    a: DevCsr,
    at: DevCsr,
    blocks: Vec<DevBlock>,
    xbar: std::cell::RefCell<CudaSlice<f32>>,
    sbar: std::cell::RefCell<CudaSlice<f32>>,
}

fn to_i32(v: impl IntoIterator<Item = usize>) -> Result<Vec<i32>, SolverError> {
    v.into_iter()
        .map(|x| i32::try_from(x).map_err(|_| SolverError::Options(format!("index {x} exceeds i32 for the device"))))
        .collect()
}

impl GpuOperator {
    pub fn new(model: &Model, row_scaling: bool, dev: Device) -> Result<Self, SolverError> {
        if model.layout.blocks.iter().any(|b| b.kind == BlockKind::Herm) {
            return Err(SolverError::Options("the gpu operator has no Hermitian kernels; drop --complex-native".into()));
        }
        let host = SparseOperator::<f32>::new(model, row_scaling)?;
        let csr = |c: &crate::operator::Csr<f32>| -> Result<DevCsr, SolverError> {
            Ok(DevCsr {
                ptr: dev.up(&to_i32(c.ptr.iter().copied())?)?,
                idx: dev.up(&to_i32(c.idx.iter().map(|&x| x as usize))?)?,
                val: dev.up(&c.re)?,
                rows: c.ptr.len() - 1,
                nnz: c.idx.len(),
            })
        };
        let a = csr(&host.a_real)?;
        let at = csr(&host.at_real)?;
        let mut blocks = Vec::new();
        for bd in &host.blocks {
            let scratch = if bd.dense { Some(dev.stream.alloc_zeros::<f32>(bd.n * bd.n).map_err(|e| gerr("alloc", e))?) } else { None };
            blocks.push(DevBlock {
                n: bd.n,
                dense: bd.dense,
                pat_off: bd.pat_off,
                np: bd.pat_rows.len(),
                rows: dev.up(&to_i32(bd.pat_rows.iter().map(|&x| x as usize))?)?,
                cols: dev.up(&to_i32(bd.pat_cols.iter().map(|&x| x as usize))?)?,
                adj_ptr: dev.up(&to_i32(bd.adj_ptr.iter().copied())?)?,
                adj_col: dev.up(&to_i32(bd.adj_col.iter().map(|&x| x as usize))?)?,
                adj_pat: dev.up(&to_i32(bd.adj_pat.iter().map(|&x| x as usize))?)?,
                adj_len: bd.adj_col.len(),
                scratch: scratch.into(),
            });
        }
        let p = host.at_real.ptr.len() - 1;
        let xbar = dev.stream.alloc_zeros::<f32>(p.max(1)).map_err(|e| gerr("alloc", e))?;
        let sbar = dev.stream.alloc_zeros::<f32>(p.max(1)).map_err(|e| gerr("alloc", e))?;
        Ok(GpuOperator { host, dev, a, at, blocks, xbar: xbar.into(), sbar: sbar.into() })
    }

    pub fn device_name(&self) -> &str {
        &self.dev.name
    }

    fn offsets(f: &Factors<f32>) -> Vec<usize> {
        let mut off = Vec::with_capacity(f.n_blocks());
        let mut o = 0;
        for b in 0..f.n_blocks() {
            off.push(o);
            o += f.block(BlockIdx::new(b)).len();
        }
        off
    }

    fn try_apply_a(&self, u: &Factors<f32>, v: Option<&Factors<f32>>, out: &mut [f32], prof: &mut Profile) -> Result<(), SolverError> {
        let d = &self.dev;
        let bytes = (u.len() + v.map_or(0, |v| v.len())) * 4;
        let (du, dv) = prof.run(Kernel::Transfer, bytes as u64, || -> Result<_, SolverError> {
            let du = d.up(u.data())?;
            let dv = match v {
                Some(v) => Some(d.up(v.data())?),
                None => None,
            };
            Ok((du, dv))
        })?;
        let off = Self::offsets(u);
        let mut xbar = self.xbar.borrow_mut();
        let mut flops = 0u64;
        for (b, blk) in self.blocks.iter().enumerate() {
            let r = u.rank(BlockIdx::new(b)) as u64;
            flops += if blk.dense { 2 * (blk.n * blk.n) as u64 * r } else { 2 * r * blk.np as u64 };
        }
        prof.run(Kernel::OuterProduct, flops, || -> Result<(), SolverError> {
            for (b, blk) in self.blocks.iter().enumerate() {
                let r = u.rank(BlockIdx::new(b));
                let (o, r32, np) = (off[b] as i32, r as i32, blk.np as i32);
                let mut xv = xbar.slice_mut(blk.pat_off..blk.pat_off + blk.np);
                if blk.dense {
                    let n = blk.n;
                    let mut guard = blk.scratch.borrow_mut();
                    let x = guard.as_mut().ok_or_else(|| gerr("scratch", "missing"))?;
                    let uview = du.slice(off[b]..off[b] + n * r);
                    let vview = match &dv {
                        Some(dv) => dv.slice(off[b]..off[b] + n * r),
                        None => du.slice(off[b]..off[b] + n * r),
                    };
                    // Row-major U (n×r) is column-major Uᵗ (r×n); X = Uᵗᵀ Vᵗ.
                    let c = GemmConfig {
                        transa: cublasOperation_t::CUBLAS_OP_T,
                        transb: cublasOperation_t::CUBLAS_OP_N,
                        m: n as i32,
                        n: n as i32,
                        k: r as i32,
                        alpha: 1.0f32,
                        lda: r as i32,
                        ldb: r as i32,
                        beta: 0.0f32,
                        ldc: n as i32,
                    };
                    // SAFETY: U, V views hold n·r floats and X holds n·n, matching m, n, k and the leading dimensions.
                    unsafe { d.blas.gemm(c, &uview, &vview, x) }.map_err(|e| gerr("sgemm", e))?;
                    let cross = i32::from(dv.is_some());
                    let (n32, rows, cols) = (n as i32, &blk.rows, &blk.cols);
                    let mut l = d.stream.launch_builder(&d.f.gather_pat);
                    l.arg(&*x).arg(&n32).arg(rows).arg(cols).arg(&np).arg(&cross).arg(&mut xv);
                    // SAFETY: rows/cols hold np indices below n; X is n×n; xv has np entries.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("gather", e))?;
                } else if let Some(dv) = &dv {
                    let mut l = d.stream.launch_builder(&d.f.outer_cross);
                    l.arg(&du).arg(dv).arg(&o).arg(&r32).arg(&blk.rows).arg(&blk.cols).arg(&np).arg(&mut xv);
                    // SAFETY: rows/cols are below the block size; the factor slices cover off + n·r.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("outer", e))?;
                } else {
                    let mut l = d.stream.launch_builder(&d.f.outer_same);
                    l.arg(&du).arg(&o).arg(&r32).arg(&blk.rows).arg(&blk.cols).arg(&np).arg(&mut xv);
                    // SAFETY: as above.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("outer", e))?;
                }
            }
            d.sync()
        })?;
        let mut dout = d.stream.alloc_zeros::<f32>(self.a.rows).map_err(|e| gerr("alloc", e))?;
        prof.run(Kernel::SpmvA, 2 * self.a.nnz as u64, || -> Result<(), SolverError> {
            self.a.spmv(d, &xbar, &mut dout)?;
            d.sync()
        })?;
        prof.run(Kernel::Transfer, (out.len() * 4) as u64, || d.stream.memcpy_dtoh(&dout, out).map_err(|e| gerr("download", e)))?;
        Ok(())
    }

    fn try_apply_s(&self, w: &[f32], v: &Factors<f32>, out: &mut Factors<f32>, prof: &mut Profile) -> Result<(), SolverError> {
        let d = &self.dev;
        let (dw, dv) = prof.run(Kernel::Transfer, ((w.len() + v.len()) * 4) as u64, || -> Result<_, SolverError> {
            Ok((d.up(w)?, d.up(v.data())?))
        })?;
        let mut sbar = self.sbar.borrow_mut();
        prof.run(Kernel::SpmvAt, 2 * self.at.nnz as u64, || -> Result<(), SolverError> {
            self.at.spmv(d, &dw, &mut sbar)?;
            d.sync()
        })?;
        let off = Self::offsets(v);
        let mut dout = d.stream.alloc_zeros::<f32>(v.len().max(1)).map_err(|e| gerr("alloc", e))?;
        let mut flops = 0u64;
        for (b, blk) in self.blocks.iter().enumerate() {
            let r = v.rank(BlockIdx::new(b)) as u64;
            flops += if blk.dense { 2 * (blk.n * blk.n) as u64 * r } else { 2 * r * blk.adj_len as u64 };
        }
        prof.run(Kernel::SpmmS, flops, || -> Result<(), SolverError> {
            for (b, blk) in self.blocks.iter().enumerate() {
                let r = v.rank(BlockIdx::new(b));
                let (n, o, r32, n32, np) = (blk.n, off[b] as i32, r as i32, blk.n as i32, blk.np as i32);
                let sv = sbar.slice(blk.pat_off..blk.pat_off + blk.np);
                if blk.dense {
                    let mut guard = blk.scratch.borrow_mut();
                    let s = guard.as_mut().ok_or_else(|| gerr("scratch", "missing"))?;
                    d.stream.memset_zeros(s).map_err(|e| gerr("memset", e))?;
                    let mut l = d.stream.launch_builder(&d.f.scatter_pat);
                    l.arg(&sv).arg(&n32).arg(&blk.rows).arg(&blk.cols).arg(&np).arg(&mut *s);
                    // SAFETY: rows/cols below n; S is n×n; s̄ view has np entries.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("scatter", e))?;
                    let vview = dv.slice(off[b]..off[b] + n * r);
                    let mut oview = dout.slice_mut(off[b]..off[b] + n * r);
                    // Column-major Outᵗ (r×n) = Vᵗ (r×n) · S (S symmetric).
                    let c = GemmConfig {
                        transa: cublasOperation_t::CUBLAS_OP_N,
                        transb: cublasOperation_t::CUBLAS_OP_N,
                        m: r as i32,
                        n: n as i32,
                        k: n as i32,
                        alpha: 1.0f32,
                        lda: r as i32,
                        ldb: n as i32,
                        beta: 0.0f32,
                        ldc: r as i32,
                    };
                    // SAFETY: V and Out views hold n·r floats; S holds n·n.
                    unsafe { d.blas.gemm(c, &vview, &*s, &mut oview) }.map_err(|e| gerr("sgemm", e))?;
                } else {
                    let mut l = d.stream.launch_builder(&d.f.spmm_adj);
                    l.arg(&blk.adj_ptr).arg(&blk.adj_col).arg(&blk.adj_pat).arg(&sv).arg(&dv).arg(&o).arg(&r32).arg(&n32).arg(&mut dout);
                    // SAFETY: adjacency arrays index the block's rows and its s̄ view; offsets stay inside the factor buffers.
                    unsafe { l.launch(cfg(n * r)) }.map_err(|e| gerr("spmm", e))?;
                }
            }
            d.sync()
        })?;
        prof.run(Kernel::Transfer, (out.len() * 4) as u64, || {
            d.stream.memcpy_dtoh(&dout, out.data_mut()).map_err(|e| gerr("download", e))
        })?;
        Ok(())
    }
}

impl SdpOperator<f32> for GpuOperator {
    fn layout(&self) -> &Layout {
        SdpOperator::<f32>::layout(&self.host)
    }
    fn rhs(&self) -> &[f64] {
        SdpOperator::<f32>::rhs(&self.host)
    }
    fn scaling(&self) -> &Scaling {
        SdpOperator::<f32>::scaling(&self.host)
    }
    fn touching(&self, b: BlockIdx) -> usize {
        SdpOperator::<f32>::touching(&self.host, b)
    }
    fn apply_a(&self, u: &Factors<f32>, v: Option<&Factors<f32>>, out: &mut [f32], prof: &mut Profile) {
        if let Err(e) = self.try_apply_a(u, v, out, prof) {
            tracing::error!("gpu apply_a: {e}");
            out.iter_mut().for_each(|x| *x = f32::NAN);
        }
    }
    fn apply_s(&self, w: &[f32], v: &Factors<f32>, out: &mut Factors<f32>, prof: &mut Profile) {
        if let Err(e) = self.try_apply_s(w, v, out, prof) {
            tracing::error!("gpu apply_s: {e}");
            out.data_mut().iter_mut().for_each(|x| *x = f32::NAN);
        }
    }
    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError> {
        self.host.min_eig(w, b, prof)
    }
    fn smallest_eigvecs(&self, w: &[f64], b: BlockIdx, k: usize, prof: &mut Profile) -> Result<Option<Vec<Vec<f64>>>, SolverError> {
        self.host.smallest_eigvecs(w, b, k, prof)
    }
    fn lp_diagonal(&self, w: &[f64], b: BlockIdx) -> Option<Vec<f64>> {
        SdpOperator::<f32>::lp_diagonal(&self.host, w, b)
    }
    fn bytes(&self) -> usize {
        SdpOperator::<f32>::bytes(&self.host)
    }
}
