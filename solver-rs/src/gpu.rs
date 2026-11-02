//! Device operator for SDPA instances, in f32 or f64, behind the `gpu` feature.
//!
//! The data layout is the sparse operator's (union patterns, 𝒜 by rows and
//! by pattern). The four data kernels run on the device:
//! - compressed outer product: one thread per pattern entry (NVRTC);
//! - 𝒜x̄ and 𝒜ᵀw: CSR SpMV, one warp per row with a fixed shuffle-tree sum
//!   when rows average more than 16 entries, one thread per row otherwise;
//!   a matrix whose longest row exceeds SPLIT_MIN entries is cut into fixed
//!   segments of SEG entries, one warp per segment, then one thread per row
//!   sums its segments in order (`SOLVER_GPU_SPLIT=0` keeps one warp per row);
//! - S·V: one thread per (row, column) over the full-row adjacency (NVRTC);
//! - dense blocks: X = UVᵀ and S·V as cuBLAS gemm, with gather/scatter kernels.
//! Each sum runs in a fixed order, so results do not depend on scheduling.
//! The ALM loop, L-BFGS and the f64 dual stay on the host; factors cross
//! the bus once per operator call (`transfer` in the trace). λ_min uses the
//! host f64 copy of the data.
//!
//! With `SOLVER_GPU_SYNC=0` the stream is synchronized once per operator call
//! instead of after every kernel; per-kernel times then measure launch cost
//! only and the device time lands in the final `transfer`.
//!
//! Hermitian blocks are not ported; construction refuses them.

#![allow(unsafe_code)]

use std::cell::RefCell;
use std::sync::Arc;

use cudarc::cublas::sys::cublasOperation_t;
use cudarc::cublas::{CudaBlas, Gemm, GemmConfig};
use cudarc::cufft::{CudaFft, FftDirection, sys as fftsys};
use cudarc::driver::{
    CudaContext, CudaFunction, CudaModule, CudaSlice, CudaStream, DeviceRepr, LaunchConfig, PushKernelArg,
    ValidAsZeroBits,
};
use cudarc::nvrtc::compile_ptx;

use crate::eig::EigPair;
use crate::error::SolverError;
use crate::factors::Factors;
use crate::layout::{BlockKind, Layout};
use crate::model::Model;
use crate::operator::{Scaling, SdpOperator, SparseOperator};
use crate::profile::{Kernel, Profile};
use crate::scalar::Real;
use crate::types::BlockIdx;

/// The real-typed kernels; `REAL` and `SFX` are substituted per precision.
const REAL_KERNELS: &str = r#"
extern "C" __global__ void outer_same_SFX(const REAL* u, int off, int r, const int* rows, const int* cols, int np, REAL* x) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    const REAL* ui = u + off + rows[p] * r;
    const REAL* uj = u + off + cols[p] * r;
    REAL s = 0;
    for (int k = 0; k < r; k++) s += ui[k] * uj[k];
    x[p] = s;
}
extern "C" __global__ void outer_cross_SFX(const REAL* u, const REAL* v, int off, int r, const int* rows, const int* cols, int np, REAL* x) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    int i = off + rows[p] * r, j = off + cols[p] * r;
    REAL s = 0;
    for (int k = 0; k < r; k++) s += u[i + k] * v[j + k] + v[i + k] * u[j + k];
    x[p] = s / 2;
}
extern "C" __global__ void csr_spmv_SFX(const int* ptr, const int* idx, const REAL* val, const REAL* x, REAL* y, int nrows) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nrows) return;
    REAL s = 0;
    for (int q = ptr[i]; q < ptr[i + 1]; q++) s += val[q] * x[idx[q]];
    y[i] = s;
}
extern "C" __global__ void csr_spmv_warp_SFX(const int* ptr, const int* idx, const REAL* val, const REAL* x, REAL* y, int nrows) {
    int warp = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    int lane = threadIdx.x % 32;
    if (warp >= nrows) return;
    REAL s = 0;
    for (int q = ptr[warp] + lane; q < ptr[warp + 1]; q += 32) s += val[q] * x[idx[q]];
    for (int off = 16; off > 0; off /= 2) s += __shfl_down_sync(0xffffffff, s, off);
    if (lane == 0) y[warp] = s;
}
extern "C" __global__ void csr_seg_warp_SFX(const int* seg, const int* idx, const REAL* val, const REAL* x, REAL* part, int nseg) {
    int warp = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    int lane = threadIdx.x % 32;
    if (warp >= nseg) return;
    REAL s = 0;
    for (int q = seg[warp] + lane; q < seg[warp + 1]; q += 32) s += val[q] * x[idx[q]];
    for (int off = 16; off > 0; off /= 2) s += __shfl_down_sync(0xffffffff, s, off);
    if (lane == 0) part[warp] = s;
}
extern "C" __global__ void csr_seg_sum_SFX(const int* rowseg, const REAL* part, REAL* y, int nrows) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nrows) return;
    REAL s = 0;
    for (int k = rowseg[i]; k < rowseg[i + 1]; k++) s += part[k];
    y[i] = s;
}
extern "C" __global__ void spmm_adj_SFX(const int* aptr, const int* acol, const int* apat, const REAL* s, const REAL* v, int off, int r, int n, REAL* out) {
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= n * r) return;
    int i = t / r, k = t % r;
    REAL acc = 0;
    for (int q = aptr[i]; q < aptr[i + 1]; q++) acc += s[apat[q]] * v[off + acol[q] * r + k];
    out[off + i * r + k] = acc;
}
extern "C" __global__ void gather_pat_SFX(const REAL* X, int n, const int* rows, const int* cols, int np, int cross, REAL* x) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    int i = rows[p], j = cols[p];
    x[p] = cross ? (X[i * n + j] + X[j * n + i]) / 2 : X[i * n + j];
}
extern "C" __global__ void scatter_pat_SFX(const REAL* s, int n, const int* rows, const int* cols, int np, REAL* S) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= np) return;
    int i = rows[p], j = cols[p];
    S[i * n + j] = s[p];
    S[j * n + i] = s[p];
}
"#;

const CMUL: &str = r#"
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

pub struct FuncSet {
    outer_same: CudaFunction,
    outer_cross: CudaFunction,
    csr_spmv: CudaFunction,
    csr_spmv_warp: CudaFunction,
    csr_seg_warp: CudaFunction,
    csr_seg_sum: CudaFunction,
    spmm_adj: CudaFunction,
    gather_pat: CudaFunction,
    scatter_pat: CudaFunction,
}

/// A precision the device operator supports.
pub trait GpuReal: Real + DeviceRepr + ValidAsZeroBits {
    fn funcs(d: &Device) -> &FuncSet;
}

impl GpuReal for f32 {
    fn funcs(d: &Device) -> &FuncSet {
        &d.f32
    }
}

impl GpuReal for f64 {
    fn funcs(d: &Device) -> &FuncSet {
        &d.f64
    }
}

/// A device context with the solver's kernels compiled for f32 and f64.
pub struct Device {
    pub stream: Arc<CudaStream>,
    blas: CudaBlas,
    f32: FuncSet,
    f64: FuncSet,
    cmul: CudaFunction,
    _modules: Vec<Arc<CudaModule>>,
    pub name: String,
    /// Synchronize after every kernel (per-kernel device time in the trace).
    pub sync_each: bool,
}

impl Device {
    pub fn new(ordinal: usize) -> Result<Self, SolverError> {
        let ctx = CudaContext::new(ordinal).map_err(|e| gerr("context", e))?;
        let name = ctx.name().unwrap_or_else(|_| "unknown".into());
        let stream = ctx.default_stream();
        let mut modules = Vec::new();
        let mut set = |real: &str, sfx: &str| -> Result<FuncSet, SolverError> {
            let src = REAL_KERNELS.replace("REAL", real).replace("SFX", sfx);
            let ptx = compile_ptx(src).map_err(|e| gerr("nvrtc", e))?;
            let m = ctx.load_module(ptx).map_err(|e| gerr("module", e))?;
            let get = |n: &str| m.load_function(&format!("{n}_{sfx}")).map_err(|e| gerr(n, e));
            let f = FuncSet {
                outer_same: get("outer_same")?,
                outer_cross: get("outer_cross")?,
                csr_spmv: get("csr_spmv")?,
                csr_spmv_warp: get("csr_spmv_warp")?,
                csr_seg_warp: get("csr_seg_warp")?,
                csr_seg_sum: get("csr_seg_sum")?,
                spmm_adj: get("spmm_adj")?,
                gather_pat: get("gather_pat")?,
                scatter_pat: get("scatter_pat")?,
            };
            modules.push(m);
            Ok(f)
        };
        let f32 = set("float", "f32")?;
        let f64 = set("double", "f64")?;
        let cm = ctx.load_module(compile_ptx(CMUL).map_err(|e| gerr("nvrtc", e))?).map_err(|e| gerr("module", e))?;
        let cmul = cm.load_function("cmul").map_err(|e| gerr("cmul", e))?;
        modules.push(cm);
        let blas = CudaBlas::new(stream.clone()).map_err(|e| gerr("cublas", e))?;
        let sync_each = std::env::var("SOLVER_GPU_SYNC").map(|v| v != "0").unwrap_or(true);
        Ok(Device { stream, blas, f32, f64, cmul, _modules: modules, name, sync_each })
    }

    fn sync(&self) -> Result<(), SolverError> {
        self.stream.synchronize().map_err(|e| gerr("sync", e))
    }

    fn maybe_sync(&self) -> Result<(), SolverError> {
        if self.sync_each { self.sync() } else { Ok(()) }
    }

    fn up<T: DeviceRepr>(&self, v: &[T]) -> Result<CudaSlice<T>, SolverError> {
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
            let mut l = self.stream.launch_builder(&self.cmul);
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

struct DevBlock<T> {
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
    scratch: RefCell<Option<CudaSlice<T>>>,
}

/// Segment length and the longest-row threshold for the split SpMV.
const SEG: usize = 1024;
const SPLIT_MIN: usize = 8 * SEG;

/// A CSR matrix cut into segments of at most SEG entries that never cross a
/// row: `seg` holds nseg + 1 entry offsets, `rowseg` the first segment of
/// each row (rows + 1 entries).
struct Split<T> {
    seg: CudaSlice<i32>,
    rowseg: CudaSlice<i32>,
    nseg: usize,
    part: RefCell<CudaSlice<T>>,
}

struct DevCsr<T> {
    ptr: CudaSlice<i32>,
    idx: CudaSlice<i32>,
    val: CudaSlice<T>,
    rows: usize,
    nnz: usize,
    split: Option<Split<T>>,
}

/// Host-side segment plan for a CSR row pointer.
fn segments(ptr: &[usize]) -> (Vec<usize>, Vec<usize>) {
    let mut seg = vec![0];
    let mut rowseg = vec![0];
    for i in 0..ptr.len() - 1 {
        let mut q = ptr[i];
        while q < ptr[i + 1] {
            q = (q + SEG).min(ptr[i + 1]);
            seg.push(q);
        }
        rowseg.push(seg.len() - 1);
    }
    (seg, rowseg)
}

impl<T: GpuReal> DevCsr<T> {
    fn spmv(&self, d: &Device, x: &CudaSlice<T>, y: &mut CudaSlice<T>) -> Result<(), SolverError> {
        let rows = self.rows as i32;
        let fs = T::funcs(d);
        if let Some(sp) = &self.split {
            let nseg = sp.nseg as i32;
            let mut part = sp.part.borrow_mut();
            let mut l = d.stream.launch_builder(&fs.csr_seg_warp);
            l.arg(&sp.seg).arg(&self.idx).arg(&self.val).arg(x).arg(&mut *part).arg(&nseg);
            // SAFETY: seg holds nseg + 1 offsets into idx/val; part has nseg entries.
            unsafe { l.launch(cfg(32 * sp.nseg)) }.map_err(|e| gerr("spmv seg", e))?;
            let mut l = d.stream.launch_builder(&fs.csr_seg_sum);
            l.arg(&sp.rowseg).arg(&*part).arg(y).arg(&rows);
            // SAFETY: rowseg holds rows + 1 indices into part; y has `rows` entries.
            unsafe { l.launch(cfg(self.rows)) }.map_err(|e| gerr("spmv sum", e))?;
            return Ok(());
        }
        let warp = self.nnz > 16 * self.rows;
        let f = if warp { &fs.csr_spmv_warp } else { &fs.csr_spmv };
        let mut l = d.stream.launch_builder(f);
        l.arg(&self.ptr).arg(&self.idx).arg(&self.val).arg(x).arg(y).arg(&rows);
        let threads = if warp { 32 * self.rows } else { self.rows };
        // SAFETY: CSR arrays are consistent (built from the host operator); x has
        // as many entries as the column count and y has `rows` entries.
        unsafe { l.launch(cfg(threads)) }.map_err(|e| gerr("spmv", e))?;
        Ok(())
    }
}

/// Persistent device buffers, reallocated only when a length changes.
struct Bufs<T> {
    u: Option<CudaSlice<T>>,
    v: Option<CudaSlice<T>>,
    w: Option<CudaSlice<T>>,
    out_a: Option<CudaSlice<T>>,
    out_s: Option<CudaSlice<T>>,
    xbar: CudaSlice<T>,
    sbar: CudaSlice<T>,
}

fn fill<T: DeviceRepr + ValidAsZeroBits>(d: &Device, slot: &mut Option<CudaSlice<T>>, src: &[T]) -> Result<(), SolverError> {
    match slot {
        Some(s) if s.len() == src.len() => d.stream.memcpy_htod(src, s).map_err(|e| gerr("upload", e)),
        _ => {
            *slot = Some(d.up(src)?);
            Ok(())
        }
    }
}

fn ensure<T: DeviceRepr + ValidAsZeroBits>(d: &Device, slot: &mut Option<CudaSlice<T>>, n: usize) -> Result<(), SolverError> {
    if slot.as_ref().map(|s| s.len()) != Some(n) {
        *slot = Some(d.stream.alloc_zeros::<T>(n.max(1)).map_err(|e| gerr("alloc", e))?);
    }
    Ok(())
}

pub struct GpuOperator<T: GpuReal> {
    host: SparseOperator<T>,
    dev: Device,
    a: DevCsr<T>,
    at: DevCsr<T>,
    blocks: Vec<DevBlock<T>>,
    bufs: RefCell<Bufs<T>>,
}

fn to_i32(v: impl IntoIterator<Item = usize>) -> Result<Vec<i32>, SolverError> {
    v.into_iter()
        .map(|x| i32::try_from(x).map_err(|_| SolverError::Options(format!("index {x} exceeds i32 for the device"))))
        .collect()
}

fn gemm<T: GpuReal, B: cudarc::driver::DevicePtr<T>, C: cudarc::driver::DevicePtrMut<T>>(
    d: &Device,
    c: GemmConfig<T>,
    a: &cudarc::driver::CudaView<T>,
    b: &B,
    out: &mut C,
) -> Result<(), SolverError>
where
    CudaBlas: Gemm<T>,
{
    // SAFETY: callers pass views whose sizes match m, n, k and the leading dimensions in `c`.
    unsafe { d.blas.gemm(c, a, b, out) }.map_err(|e| gerr("gemm", e))
}

impl<T: GpuReal> GpuOperator<T>
where
    CudaBlas: Gemm<T>,
{
    pub fn new(model: &Model, row_scaling: bool, dev: Device) -> Result<Self, SolverError> {
        if model.layout.blocks.iter().any(|b| b.kind == BlockKind::Herm) {
            return Err(SolverError::Options("the gpu operator has no Hermitian kernels; drop --complex-native".into()));
        }
        let host = SparseOperator::<T>::new(model, row_scaling)?;
        let split_on = std::env::var("SOLVER_GPU_SPLIT").map(|v| v != "0").unwrap_or(true);
        let csr = |c: &crate::operator::Csr<T>| -> Result<DevCsr<T>, SolverError> {
            let longest = c.ptr.windows(2).map(|w| w[1] - w[0]).max().unwrap_or(0);
            let split = if split_on && longest > SPLIT_MIN {
                let (seg, rowseg) = segments(&c.ptr);
                let nseg = seg.len() - 1;
                Some(Split {
                    seg: dev.up(&to_i32(seg)?)?,
                    rowseg: dev.up(&to_i32(rowseg)?)?,
                    nseg,
                    part: dev.stream.alloc_zeros::<T>(nseg.max(1)).map_err(|e| gerr("alloc", e))?.into(),
                })
            } else {
                None
            };
            Ok(DevCsr {
                ptr: dev.up(&to_i32(c.ptr.iter().copied())?)?,
                idx: dev.up(&to_i32(c.idx.iter().map(|&x| x as usize))?)?,
                val: dev.up(&c.re)?,
                rows: c.ptr.len() - 1,
                nnz: c.idx.len(),
                split,
            })
        };
        let a = csr(&host.a_real)?;
        let at = csr(&host.at_real)?;
        let mut blocks = Vec::new();
        for bd in &host.blocks {
            let scratch = if bd.dense { Some(dev.stream.alloc_zeros::<T>(bd.n * bd.n).map_err(|e| gerr("alloc", e))?) } else { None };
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
        let p = (host.at_real.ptr.len() - 1).max(1);
        let bufs = Bufs {
            u: None,
            v: None,
            w: None,
            out_a: None,
            out_s: None,
            xbar: dev.stream.alloc_zeros::<T>(p).map_err(|e| gerr("alloc", e))?,
            sbar: dev.stream.alloc_zeros::<T>(p).map_err(|e| gerr("alloc", e))?,
        };
        Ok(GpuOperator { host, dev, a, at, blocks, bufs: bufs.into() })
    }

    pub fn device_name(&self) -> &str {
        &self.dev.name
    }

    /// Segment counts of the split SpMV for 𝒜 and 𝒜ᵀ (None: one warp or thread per row).
    pub fn split_segments(&self) -> [Option<usize>; 2] {
        [self.a.split.as_ref().map(|s| s.nseg), self.at.split.as_ref().map(|s| s.nseg)]
    }

    fn offsets(f: &Factors<T>) -> Vec<usize> {
        let mut off = Vec::with_capacity(f.n_blocks());
        let mut o = 0;
        for b in 0..f.n_blocks() {
            off.push(o);
            o += f.block(BlockIdx::new(b)).len();
        }
        off
    }

    fn try_apply_a(&self, u: &Factors<T>, v: Option<&Factors<T>>, out: &mut [T], prof: &mut Profile) -> Result<(), SolverError> {
        let d = &self.dev;
        let fs = T::funcs(d);
        let mut guard = self.bufs.borrow_mut();
        let bf = &mut *guard;
        let size = std::mem::size_of::<T>();
        let bytes = (u.len() + v.map_or(0, |v| v.len())) * size;
        prof.run(Kernel::Transfer, bytes as u64, || -> Result<(), SolverError> {
            fill(d, &mut bf.u, u.data())?;
            if let Some(v) = v {
                fill(d, &mut bf.v, v.data())?;
            }
            ensure(d, &mut bf.out_a, self.a.rows)
        })?;
        let du = bf.u.as_ref().ok_or_else(|| gerr("buffer", "u"))?;
        let dv = if v.is_some() { bf.v.as_ref() } else { None };
        let off = Self::offsets(u);
        let mut flops = 0u64;
        for (b, blk) in self.blocks.iter().enumerate() {
            let r = u.rank(BlockIdx::new(b)) as u64;
            flops += if blk.dense { 2 * (blk.n * blk.n) as u64 * r } else { 2 * r * blk.np as u64 };
        }
        let xbar = &mut bf.xbar;
        prof.run(Kernel::OuterProduct, flops, || -> Result<(), SolverError> {
            for (b, blk) in self.blocks.iter().enumerate() {
                let r = u.rank(BlockIdx::new(b));
                let (o, r32, np) = (off[b] as i32, r as i32, blk.np as i32);
                let mut xv = xbar.slice_mut(blk.pat_off..blk.pat_off + blk.np);
                if blk.dense {
                    let n = blk.n;
                    let mut sg = blk.scratch.borrow_mut();
                    let x = sg.as_mut().ok_or_else(|| gerr("scratch", "missing"))?;
                    let uview = du.slice(off[b]..off[b] + n * r);
                    let vview = match dv {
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
                        alpha: T::from_f64(1.0),
                        lda: r as i32,
                        ldb: r as i32,
                        beta: T::ZERO,
                        ldc: n as i32,
                    };
                    gemm(d, c, &uview, &vview, x)?;
                    let cross = i32::from(dv.is_some());
                    let n32 = n as i32;
                    let mut l = d.stream.launch_builder(&fs.gather_pat);
                    l.arg(&*x).arg(&n32).arg(&blk.rows).arg(&blk.cols).arg(&np).arg(&cross).arg(&mut xv);
                    // SAFETY: rows/cols hold np indices below n; X is n×n; xv has np entries.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("gather", e))?;
                } else if let Some(dv) = dv {
                    let mut l = d.stream.launch_builder(&fs.outer_cross);
                    l.arg(du).arg(dv).arg(&o).arg(&r32).arg(&blk.rows).arg(&blk.cols).arg(&np).arg(&mut xv);
                    // SAFETY: rows/cols are below the block size; the factor buffers cover off + n·r.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("outer", e))?;
                } else {
                    let mut l = d.stream.launch_builder(&fs.outer_same);
                    l.arg(du).arg(&o).arg(&r32).arg(&blk.rows).arg(&blk.cols).arg(&np).arg(&mut xv);
                    // SAFETY: as above.
                    unsafe { l.launch(cfg(blk.np)) }.map_err(|e| gerr("outer", e))?;
                }
            }
            d.maybe_sync()
        })?;
        let dout = bf.out_a.as_mut().ok_or_else(|| gerr("buffer", "out_a"))?;
        let xbar = &bf.xbar;
        prof.run(Kernel::SpmvA, 2 * self.a.nnz as u64, || -> Result<(), SolverError> {
            self.a.spmv(d, xbar, dout)?;
            d.maybe_sync()
        })?;
        prof.run(Kernel::Transfer, (out.len() * size) as u64, || d.stream.memcpy_dtoh(&*dout, out).map_err(|e| gerr("download", e)))?;
        Ok(())
    }

    fn try_apply_s(&self, w: &[T], v: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile) -> Result<(), SolverError> {
        let d = &self.dev;
        let fs = T::funcs(d);
        let mut guard = self.bufs.borrow_mut();
        let bf = &mut *guard;
        let size = std::mem::size_of::<T>();
        prof.run(Kernel::Transfer, ((w.len() + v.len()) * size) as u64, || -> Result<(), SolverError> {
            fill(d, &mut bf.w, w)?;
            fill(d, &mut bf.v, v.data())?;
            ensure(d, &mut bf.out_s, v.len())
        })?;
        let dw = bf.w.as_ref().ok_or_else(|| gerr("buffer", "w"))?;
        let dv = bf.v.as_ref().ok_or_else(|| gerr("buffer", "v"))?;
        let sbar = &mut bf.sbar;
        prof.run(Kernel::SpmvAt, 2 * self.at.nnz as u64, || -> Result<(), SolverError> {
            self.at.spmv(d, dw, sbar)?;
            d.maybe_sync()
        })?;
        let off = Self::offsets(v);
        let dout = bf.out_s.as_mut().ok_or_else(|| gerr("buffer", "out_s"))?;
        let sbar = &bf.sbar;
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
                    let mut sg = blk.scratch.borrow_mut();
                    let s = sg.as_mut().ok_or_else(|| gerr("scratch", "missing"))?;
                    d.stream.memset_zeros(s).map_err(|e| gerr("memset", e))?;
                    let mut l = d.stream.launch_builder(&fs.scatter_pat);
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
                        alpha: T::from_f64(1.0),
                        lda: r as i32,
                        ldb: n as i32,
                        beta: T::ZERO,
                        ldc: r as i32,
                    };
                    gemm(d, c, &vview, &*s, &mut oview)?;
                } else {
                    let mut l = d.stream.launch_builder(&fs.spmm_adj);
                    l.arg(&blk.adj_ptr).arg(&blk.adj_col).arg(&blk.adj_pat).arg(&sv).arg(dv).arg(&o).arg(&r32).arg(&n32).arg(&mut *dout);
                    // SAFETY: adjacency arrays index the block's rows and its s̄ view; offsets stay inside the factor buffers.
                    unsafe { l.launch(cfg(n * r)) }.map_err(|e| gerr("spmm", e))?;
                }
            }
            d.maybe_sync()
        })?;
        prof.run(Kernel::Transfer, (out.len() * size) as u64, || {
            d.stream.memcpy_dtoh(&*dout, out.data_mut()).map_err(|e| gerr("download", e))
        })?;
        Ok(())
    }
}

impl<T: GpuReal> SdpOperator<T> for GpuOperator<T>
where
    CudaBlas: Gemm<T>,
{
    fn layout(&self) -> &Layout {
        SdpOperator::<T>::layout(&self.host)
    }
    fn rhs(&self) -> &[f64] {
        SdpOperator::<T>::rhs(&self.host)
    }
    fn scaling(&self) -> &Scaling {
        SdpOperator::<T>::scaling(&self.host)
    }
    fn touching(&self, b: BlockIdx) -> usize {
        SdpOperator::<T>::touching(&self.host, b)
    }
    fn apply_a(&self, u: &Factors<T>, v: Option<&Factors<T>>, out: &mut [T], prof: &mut Profile) {
        if let Err(e) = self.try_apply_a(u, v, out, prof) {
            tracing::error!("gpu apply_a: {e}");
            out.iter_mut().for_each(|x| *x = T::from_f64(f64::NAN));
        }
    }
    fn apply_s(&self, w: &[T], v: &Factors<T>, out: &mut Factors<T>, prof: &mut Profile) {
        if let Err(e) = self.try_apply_s(w, v, out, prof) {
            tracing::error!("gpu apply_s: {e}");
            out.data_mut().iter_mut().for_each(|x| *x = T::from_f64(f64::NAN));
        }
    }
    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError> {
        self.host.min_eig(w, b, prof)
    }
    fn smallest_eigvecs(&self, w: &[f64], b: BlockIdx, k: usize, prof: &mut Profile) -> Result<Option<Vec<Vec<f64>>>, SolverError> {
        self.host.smallest_eigvecs(w, b, k, prof)
    }
    fn lp_diagonal(&self, w: &[f64], b: BlockIdx) -> Option<Vec<f64>> {
        SdpOperator::<T>::lp_diagonal(&self.host, w, b)
    }
    fn bytes(&self) -> usize {
        SdpOperator::<T>::bytes(&self.host)
    }
}
