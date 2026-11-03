//! 2D TM FDFD vacuum operator and the LDOS Green's data, matching
//! `builder/ldos.py` and `builder/ldos_g.py`.
//!
//! M = −(D_xb D_xf + D_yb D_yf) − ω² on an nx × ny grid with a stretched-
//! coordinate PML (polynomial order 3, R = 1e-8), flat index ix · ny + iy.
//! G0 = ω² M⁻¹. For a design region and a source cell:
//!   G[i, j] = ω² (M⁻¹)[design_i, design_j],
//!   g_src[j] = ω² (M⁻¹)[source, design_j],
//!   E_i = scale · i ω (M⁻¹)[design, source] / h², scale = 1 / max |E_raw|,
//!   ρ_vac = −½ Re(i ω (M⁻¹)[source, source] / h²) · scale².

use faer::linalg::matmul::matmul;
use faer::linalg::solvers::Solve;
use faer::sparse::linalg::solvers::Lu;
use faer::sparse::{SparseColMat, Triplet};
use faer::{Accum, Mat, MatRef, Par, c64};

use crate::error::SolverError;

pub const OMEGA: f64 = 2.0 * std::f64::consts::PI;

/// The builder's `LdosGeometry` defaults: λ/40, 20 margin and 20 PML cells,
/// source 8 cells from the nearest design pixel center, on design row L/2.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LdosGeometry {
    pub l_cells: usize,
    pub d_cells: usize,
    pub res: usize,
    pub margin_cells: usize,
    pub pml_cells: usize,
    pub src_row_offset: i64,
}

impl LdosGeometry {
    pub fn new(l_cells: usize) -> Self {
        Self::with_res(l_cells, 40)
    }
    /// The same physical layout at `res` cells per wavelength: source 0.2λ,
    /// margin and PML 0.5λ each.
    pub fn with_res(l_cells: usize, res: usize) -> Self {
        LdosGeometry { l_cells, d_cells: res / 5, res, margin_cells: res / 2, pml_cells: res / 2, src_row_offset: 0 }
    }
    pub fn h(&self) -> f64 {
        1.0 / self.res as f64
    }
    /// (nx, ny, source (ix, iy), design cells in builder order k = i·L + j).
    pub fn layout(&self) -> (usize, usize, (usize, usize), Vec<(usize, usize)>) {
        let (p, mg, lc, dc) = (self.pml_cells, self.margin_cells, self.l_cells, self.d_cells);
        let x0 = p + mg + dc;
        let nx = x0 + lc + mg + p;
        let ny = p + mg + lc + mg + p;
        let y0 = p + mg;
        let src = (x0 - dc, (y0 as i64 + (lc / 2) as i64 + self.src_row_offset) as usize);
        let design = (0..lc).flat_map(|i| (0..lc).map(move |j| (x0 + i, y0 + j))).collect();
        (nx, ny, src, design)
    }
}

fn stretch(n: usize, npml: usize, h: f64, at_half: bool) -> Vec<c64> {
    let m = 3.0;
    let sigma_max = -(m + 1.0) * (1e-8f64).ln() / (2.0 * npml as f64 * h);
    (0..n)
        .map(|i| {
            let x = i as f64 + if at_half { 0.5 } else { 0.0 };
            let np = npml as f64;
            let mut d = 0.0;
            if x < np {
                d = (np - x) / np;
            } else if x > (n - 1) as f64 - np {
                d = (x - ((n - 1) as f64 - np)) / np;
            }
            let d = d.clamp(0.0, 1.0);
            c64::new(1.0, 0.0) + c64::new(0.0, sigma_max * d.powf(m) / OMEGA)
        })
        .collect()
}

/// Entries (i, i−1, i+1 coefficients) of D_b D_f along one axis:
/// row i has a/s_f[i] at i+1, a/s_f[i−1] at i−1 and −a(1/s_f[i] + 1/s_f[i−1]) at i,
/// with a = 1 / (s_b[i] h²), the boundary terms dropped as in the builder.
fn second_diff(n: usize, npml: usize, h: f64) -> Vec<[(i64, c64); 3]> {
    let sf = stretch(n, npml, h, true);
    let sb = stretch(n, npml, h, false);
    let one = c64::new(1.0, 0.0);
    (0..n)
        .map(|i| {
            let a = one / (sb[i] * h * h);
            let mut diag = -(a / sf[i]);
            let up = if i + 1 < n { a / sf[i] } else { c64::new(0.0, 0.0) };
            let down = if i >= 1 {
                diag -= a / sf[i - 1];
                a / sf[i - 1]
            } else {
                c64::new(0.0, 0.0)
            };
            [(i as i64 - 1, down), (i as i64, diag), (i as i64 + 1, up)]
        })
        .collect()
}

/// M = −lap_h − ω² as a CSC matrix, index ix · ny + iy.
pub fn vacuum_operator(nx: usize, ny: usize, h: f64, npml: usize) -> Result<SparseColMat<usize, c64>, SolverError> {
    let dx = second_diff(nx, npml, h);
    let dy = second_diff(ny, npml, h);
    let w2 = c64::new(OMEGA * OMEGA, 0.0);
    let mut t = Vec::with_capacity(5 * nx * ny);
    for ix in 0..nx {
        for iy in 0..ny {
            let row = ix * ny + iy;
            let mut diag = c64::new(0.0, 0.0);
            for &(jx, v) in &dx[ix] {
                if jx as usize == ix {
                    diag += v;
                } else if jx >= 0 && (jx as usize) < nx && v != c64::new(0.0, 0.0) {
                    t.push(Triplet::new(row, jx as usize * ny + iy, -v));
                }
            }
            for &(jy, v) in &dy[iy] {
                if jy as usize == iy {
                    diag += v;
                } else if jy >= 0 && (jy as usize) < ny && v != c64::new(0.0, 0.0) {
                    t.push(Triplet::new(row, ix * ny + jy as usize, -v));
                }
            }
            t.push(Triplet::new(row, row, -diag - w2));
        }
    }
    SparseColMat::try_new_from_triplets(nx * ny, nx * ny, &t)
        .map_err(|e| SolverError::Numerical(format!("fdfd operator assembly: {e:?}")))
}

/// LDOS Green's data for one geometry: the sparse LU of M, and the dense G
/// when built with `dense`.
pub struct LdosGreen {
    pub geom: LdosGeometry,
    pub n: usize,
    /// Row-major N × N, G[i, j] = ω² (M⁻¹)[design_i, design_j]; empty without `dense`.
    pub g: Vec<c64>,
    lu: Lu<usize, c64>,
    /// Flat grid index of each design pixel.
    rows: Vec<usize>,
    grid_n: usize,
    pub g_src: Vec<c64>,
    pub e_i: Vec<c64>,
    pub scale: f64,
    pub rho_vac: f64,
}

impl LdosGreen {
    /// Factors M once; with `dense`, also forms G column tile by column tile.
    pub fn build(geom: LdosGeometry, tile: usize, dense: bool) -> Result<Self, SolverError> {
        let h = geom.h();
        let (nx, ny, src, design) = geom.layout();
        let m = vacuum_operator(nx, ny, h, geom.pml_cells)?;
        let lu = m.sp_lu().map_err(|e| SolverError::Numerical(format!("fdfd lu: {e:?}")))?;
        let rows: Vec<usize> = design.iter().map(|&(ix, iy)| ix * ny + iy).collect();
        let n = rows.len();
        let s_idx = src.0 * ny + src.1;
        let w2 = OMEGA * OMEGA;
        let mut g = vec![c64::new(0.0, 0.0); if dense { n * n } else { 0 }];
        let tile = tile.max(1);
        for j0 in (0..if dense { n } else { 0 }).step_by(tile) {
            let j1 = (j0 + tile).min(n);
            let mut rhs = Mat::<c64>::zeros(nx * ny, j1 - j0);
            for (c, j) in (j0..j1).enumerate() {
                rhs[(rows[j], c)] = c64::new(1.0, 0.0);
            }
            let sol = lu.solve(&rhs);
            for (c, j) in (j0..j1).enumerate() {
                for (i, &ri) in rows.iter().enumerate() {
                    g[i * n + j] = sol[(ri, c)] * w2;
                }
            }
        }
        let mut e = Mat::<c64>::zeros(nx * ny, 1);
        e[(s_idx, 0)] = c64::new(1.0, 0.0);
        let col_s = lu.solve(&e);
        let row_s = lu.solve_transpose(&e);
        let iw = c64::new(0.0, OMEGA / (h * h));
        let e_raw: Vec<c64> = rows.iter().map(|&r| col_s[(r, 0)] * iw).collect();
        let max = e_raw.iter().map(|z| z.norm()).fold(0.0, f64::max);
        if !(max > 0.0) {
            return Err(SolverError::Numerical("incident field vanishes on the design".into()));
        }
        let scale = 1.0 / max;
        let e_i = e_raw.iter().map(|z| z * scale).collect();
        let rho_vac = -0.5 * (col_s[(s_idx, 0)] * iw).re * scale * scale;
        let g_src = rows.iter().map(|&r| row_s[(r, 0)] * w2).collect();
        Ok(LdosGreen { geom, n, g, lu, rows, grid_n: nx * ny, g_src, e_i, scale, rho_vac })
    }
}

/// Column chunk width for the threaded G products. Fixed, so results do not
/// depend on the thread count.
const CHUNK: usize = 4;

/// Assembles an nrows × r matrix from fixed CHUNK-column pieces f(c0, width),
/// computed across `threads`.
fn chunked<F: Fn(usize, usize) -> Mat<c64> + Sync>(nrows: usize, r: usize, threads: usize, f: F) -> Mat<c64> {
    let starts: Vec<usize> = (0..r).step_by(CHUNK).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let parts: Vec<(usize, Mat<c64>)> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..threads.clamp(1, starts.len().max(1)))
            .map(|_| {
                let (starts, next, f) = (&starts, &next, &f);
                s.spawn(move || {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&c0) = starts.get(i) else { break };
                        mine.push((c0, f(c0, CHUNK.min(r - c0))));
                    }
                    mine
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap_or_default()).collect()
    });
    let mut out = Mat::<c64>::zeros(nrows, r);
    for (c0, o) in parts {
        out.as_mut().subcols_mut(c0, o.ncols()).copy_from(o.as_ref());
    }
    out
}

/// Output-row tile height of the dense products; each entry's reduction is the
/// same at any tiling, so results do not depend on the thread count.
const ROW_TILE: usize = 128;

/// Assembles an nrows × ncols matrix from fixed ROW_TILE-row pieces f(r0, height).
fn row_tiled<F: Fn(usize, usize) -> Mat<c64> + Sync>(nrows: usize, ncols: usize, threads: usize, f: F) -> Mat<c64> {
    let starts: Vec<usize> = (0..nrows).step_by(ROW_TILE).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let parts: Vec<(usize, Mat<c64>)> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..threads.clamp(1, starts.len().max(1)))
            .map(|_| {
                let (starts, next, f) = (&starts, &next, &f);
                s.spawn(move || {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&r0) = starts.get(i) else { break };
                        mine.push((r0, f(r0, ROW_TILE.min(nrows - r0))));
                    }
                    mine
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap_or_default()).collect()
    });
    let mut out = Mat::<c64>::zeros(nrows, ncols);
    for (r0, o) in parts {
        out.as_mut().subrows_mut(r0, o.nrows()).copy_from(o.as_ref());
    }
    out
}

impl LdosGreen {
    pub fn is_dense(&self) -> bool {
        !self.g.is_empty()
    }

    /// ω² R M⁻¹ Rᵀ Z (or with M⁻ᵀ when `transpose`), R the design restriction.
    fn lu_apply(&self, z: MatRef<'_, c64>, transpose: bool, threads: usize) -> Mat<c64> {
        let w2 = OMEGA * OMEGA;
        chunked(self.n, z.ncols(), threads, |c0, w| {
            let mut rhs = Mat::<c64>::zeros(self.grid_n, w);
            for c in 0..w {
                for (j, &rj) in self.rows.iter().enumerate() {
                    rhs[(rj, c)] = z[(j, c0 + c)];
                }
            }
            let sol = if transpose { self.lu.solve_transpose(&rhs) } else { self.lu.solve(&rhs) };
            Mat::<c64>::from_fn(self.n, w, |j, c| sol[(self.rows[j], c)] * w2)
        })
    }

    /// G·Z.
    pub fn apply(&self, z: MatRef<'_, c64>, threads: usize) -> Mat<c64> {
        if !self.is_dense() {
            return self.lu_apply(z, false, threads);
        }
        let g = MatRef::from_row_major_slice(&self.g, self.n, self.n);
        row_tiled(self.n, z.ncols(), threads, |r0, h| {
            let mut o = Mat::<c64>::zeros(h, z.ncols());
            matmul(o.as_mut(), Accum::Replace, g.subrows(r0, h), z, c64::new(1.0, 0.0), Par::Seq);
            o
        })
    }

    /// Gᴴ·Y; through the LU as conj(Gᵀ conj(Y)).
    pub fn apply_adjoint(&self, y: MatRef<'_, c64>, threads: usize) -> Mat<c64> {
        if !self.is_dense() {
            let yc = Mat::<c64>::from_fn(y.nrows(), y.ncols(), |i, j| y[(i, j)].conj());
            let o = self.lu_apply(yc.as_ref(), true, threads);
            return Mat::<c64>::from_fn(o.nrows(), o.ncols(), |i, j| o[(i, j)].conj());
        }
        let g = MatRef::from_row_major_slice(&self.g, self.n, self.n);
        row_tiled(self.n, y.ncols(), threads, |r0, h| {
            let mut o = Mat::<c64>::zeros(h, y.ncols());
            matmul(o.as_mut(), Accum::Replace, g.adjoint().subrows(r0, h), y, c64::new(1.0, 0.0), Par::Seq);
            o
        })
    }

    /// Rows j0..j1 of G as the columns of an N × (j1 − j0) matrix.
    pub fn rows_t(&self, j0: usize, j1: usize, threads: usize) -> Mat<c64> {
        if self.is_dense() {
            return Mat::<c64>::from_fn(self.n, j1 - j0, |l, c| self.g[(j0 + c) * self.n + l]);
        }
        let e = Mat::<c64>::from_fn(self.n, j1 - j0, |l, c| if l == j0 + c { c64::new(1.0, 0.0) } else { c64::new(0.0, 0.0) });
        self.lu_apply(e.as_ref(), true, threads)
    }
}
