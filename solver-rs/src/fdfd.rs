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

use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use faer::{Mat, c64};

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
        LdosGeometry { l_cells, d_cells: 8, res: 40, margin_cells: 20, pml_cells: 20, src_row_offset: 0 }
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

/// Dense LDOS Green's data for one geometry.
pub struct LdosGreen {
    pub geom: LdosGeometry,
    pub n: usize,
    /// Row-major N × N, G[i, j] = ω² (M⁻¹)[design_i, design_j].
    pub g: Vec<c64>,
    pub g_src: Vec<c64>,
    pub e_i: Vec<c64>,
    pub scale: f64,
    pub rho_vac: f64,
}

impl LdosGreen {
    /// Forms G column tile by column tile from one sparse LU of M.
    pub fn build(geom: LdosGeometry, tile: usize) -> Result<Self, SolverError> {
        let h = geom.h();
        let (nx, ny, src, design) = geom.layout();
        let m = vacuum_operator(nx, ny, h, geom.pml_cells)?;
        let lu = m.sp_lu().map_err(|e| SolverError::Numerical(format!("fdfd lu: {e:?}")))?;
        let rows: Vec<usize> = design.iter().map(|&(ix, iy)| ix * ny + iy).collect();
        let n = rows.len();
        let s_idx = src.0 * ny + src.1;
        let w2 = OMEGA * OMEGA;
        let mut g = vec![c64::new(0.0, 0.0); n * n];
        let tile = tile.max(1);
        for j0 in (0..n).step_by(tile) {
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
        Ok(LdosGreen { geom, n, g, g_src, e_i, scale, rho_vac })
    }
}
