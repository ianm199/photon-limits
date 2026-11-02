//! The g1 bound SDP on top of the matrix-free Green's operator.
//!
//! Same X-problem as the builder's SDPA file (`builder/build.py`, g1_modeconv),
//! with x = (y_re, y_im, α), N_d design pixels, nd = 2 N_d:
//! - rows 1..nd: tr(Aᵢ X) + sᵢ = 0 with
//!   Aᵢ = eᵢeᵢᵀ + ½(eᵢgᵢᵀ + gᵢeᵢᵀ) − ½ b_f b_dᵢ (eᵢe_αᵀ + e_αeᵢᵀ),
//!   gᵢ row i of the real embedding of G_design, sᵢ the LP slack;
//! - row nd+1: tr(Q X) = 1 with Q = LᵀL, L = [G_t | b_t] (real embedding);
//! - row nd+2: tr X + Σ s = R;
//! - objective: minimize ⟨−P, X⟩ with P = Lᵀ C L, C = a aᵀ + b bᵀ the real
//!   embedding of c cᴴ.
//! A(UVᵀ) needs G_design·U (forward applies); S(w)·V needs G_design·V and
//! G_designᵀ(w ∘ V) (transpose applies). G_t has n_t rows and is stored dense.

use std::cell::RefCell;

use faer::c64;

use crate::eig::{self, EigPair};
use crate::error::SolverError;
use crate::factors::Factors;
use crate::green::GreenOp;
use crate::layout::{BlockKind, BlockSpec, Layout};
use crate::operator::{Scaling, SdpOperator};
use crate::profile::{Kernel, Profile};
use crate::types::BlockIdx;

pub struct GreenSdp {
    pub g: GreenOp,
    nd_pix: usize,
    nd: usize,
    nt: usize,
    layout: Layout,
    /// G_t rows (complex, n_t × N_d, row-major), weights included.
    gt: Vec<c64>,
    bd_re: Vec<f64>,
    bt_re: Vec<f64>,
    /// The two real vectors a, b with C = a aᵀ + b bᵀ (length 2 n_t).
    cvec: [Vec<f64>; 2],
    rhs: Vec<f64>,
    scaling: Scaling,
    /// Last forward applies: input block 1 data → G_design·(y part), complex N_d × r.
    cache: RefCell<Vec<(Vec<f64>, Vec<c64>)>>,
    pub lanczos_steps: usize,
}

fn realify_into(z: &[c64], r: usize, nd_pix: usize, out: &mut [f64]) {
    for j in 0..nd_pix {
        for k in 0..r {
            out[j * r + k] = z[j * r + k].re;
            out[(nd_pix + j) * r + k] = z[j * r + k].im;
        }
    }
}

impl GreenSdp {
    /// Builds the SDP. With `row_scaling`, rows are divided by their exact
    /// Frobenius norms (computed with N_d transpose applies) when N_d ≤
    /// `exact_norms_max`, otherwise by norms estimated from 64 random probes.
    pub fn new(g: GreenOp, row_scaling: bool, exact_norms_max: usize) -> Result<Self, SolverError> {
        let nd_pix = g.n_design();
        let nd = 2 * nd_pix;
        let nt = g.n_target();
        let n = nd + 1;
        let m = nd + 2;
        // G_t rows from transpose applies: row t = G_tᵀ e_t.
        let zero_a = vec![c64::new(0.0, 0.0); nd_pix];
        let mut gt = vec![c64::new(0.0, 0.0); nt * nd_pix];
        for t in 0..nt {
            let mut e = vec![c64::new(0.0, 0.0); nt];
            e[t] = c64::new(1.0, 0.0);
            let row = g.adjoint(&zero_a, &e)?;
            gt[t * nd_pix..(t + 1) * nd_pix].copy_from_slice(&row);
        }
        let bd_re: Vec<f64> = g.bd.iter().map(|z| z.re).chain(g.bd.iter().map(|z| z.im)).collect();
        let bt_re: Vec<f64> = g.bt.iter().map(|z| z.re).chain(g.bt.iter().map(|z| z.im)).collect();
        let (cr, ci): (Vec<f64>, Vec<f64>) = g.data.c.iter().map(|z| (z.re, z.im)).unzip();
        let a: Vec<f64> = cr.iter().chain(&ci).copied().collect();
        let b: Vec<f64> = ci.iter().map(|x| -x).chain(cr.iter().copied()).collect();
        let layout = Layout {
            m,
            blocks: vec![
                BlockSpec { kind: BlockKind::Sym, n, mult: 1.0 },
                BlockSpec { kind: BlockKind::Lp, n, mult: 1.0 },
            ],
        };
        let mut rhs_file = vec![0.0; m];
        rhs_file[nd] = 1.0;
        rhs_file[nd + 1] = g.data.trace_bound;
        let bf = g.data.b_factor;
        let mut op = GreenSdp {
            g,
            nd_pix,
            nd,
            nt,
            layout,
            gt,
            bd_re,
            bt_re,
            cvec: [a, b],
            rhs: Vec::new(),
            scaling: Scaling { row: vec![1.0; m], obj: 1.0, b_norm: 0.0, c_norm: 0.0 },
            cache: RefCell::new(Vec::new()),
            lanczos_steps: 300,
        };
        // Row norms in file units.
        let (diag, rown2) = op.g_row_stats(nd_pix <= exact_norms_max)?;
        let mut norms = vec![0.0; m];
        for i in 0..nd {
            let j = i % nd_pix;
            let gii = diag[j].re;
            let off = (rown2[j] - gii * gii).max(0.0);
            norms[i] = ((1.0 + gii).powi(2) + 0.5 * off + 0.5 * (bf * op.bd_re[i]).powi(2) + 1.0).sqrt();
        }
        // Q and P through L: ‖Q‖_F = ‖L Lᵀ‖_F, ‖P‖_F² = Σ_{q,q'} (p_q · p_q')² with p_q = Lᵀ c_q.
        let lrows: Vec<Vec<f64>> = (0..2 * nt).map(|k| op.l_row(k)).collect();
        let mut q2 = 0.0;
        for x in &lrows {
            for y in &lrows {
                let d: f64 = x.iter().zip(y).map(|(a, b)| a * b).sum();
                q2 += d * d;
            }
        }
        norms[nd] = q2.sqrt();
        norms[nd + 1] = ((n + n) as f64).sqrt();
        let p: Vec<Vec<f64>> = op.cvec.iter().map(|cq| op.lt_times(cq)).collect();
        let mut p2 = 0.0;
        for x in &p {
            for y in &p {
                let d: f64 = x.iter().zip(y).map(|(a, b)| a * b).sum();
                p2 += d * d;
            }
        }
        let c_norm = p2.sqrt();
        let b_norm = rhs_file.iter().map(|x| x * x).sum::<f64>().sqrt();
        let (row, obj) = if row_scaling {
            (norms.iter().map(|&x| if x > 0.0 { x } else { 1.0 }).collect(), if c_norm > 0.0 { c_norm } else { 1.0 })
        } else {
            (vec![1.0; m], 1.0)
        };
        op.rhs = rhs_file.iter().zip(&row).map(|(b, s)| b / s).collect();
        op.scaling = Scaling { row, obj, b_norm, c_norm };
        Ok(op)
    }

    /// Diagonal of G_design and squared row norms Σ_j |G_ij|².
    fn g_row_stats(&self, exact: bool) -> Result<(Vec<c64>, Vec<f64>), SolverError> {
        let n = self.nd_pix;
        let zero_b = vec![c64::new(0.0, 0.0); self.nt];
        let mut diag = vec![c64::new(0.0, 0.0); n];
        let mut rown2 = vec![0.0; n];
        if exact {
            for i in 0..n {
                let mut e = vec![c64::new(0.0, 0.0); n];
                e[i] = c64::new(1.0, 0.0);
                let row = self.g.adjoint(&e, &zero_b)?;
                diag[i] = row[i];
                rown2[i] = row.iter().map(|z| z.norm_sqr()).sum();
            }
        } else {
            let mut rng = crate::rng::Rng::new(0x9a0b);
            let probes = 64;
            for _ in 0..probes {
                let z: Vec<c64> = (0..n)
                    .map(|_| {
                        let t = std::f64::consts::TAU * rng.uniform();
                        c64::new(t.cos(), t.sin())
                    })
                    .collect();
                let (gz, _) = self.g.forward(&z)?;
                for i in 0..n {
                    diag[i] += z[i].conj() * gz[i] / probes as f64;
                    rown2[i] += gz[i].norm_sqr() / probes as f64;
                }
            }
        }
        Ok((diag, rown2))
    }

    /// Row k of L = [G_t | b_t] in real coordinates (length nd + 1).
    fn l_row(&self, k: usize) -> Vec<f64> {
        let (t, im) = (k % self.nt, k >= self.nt);
        let g = &self.gt[t * self.nd_pix..(t + 1) * self.nd_pix];
        let mut row = vec![0.0; self.nd + 1];
        for j in 0..self.nd_pix {
            // Real embedding [[Re, −Im], [Im, Re]].
            if im {
                row[j] = g[j].im;
                row[self.nd_pix + j] = g[j].re;
            } else {
                row[j] = g[j].re;
                row[self.nd_pix + j] = -g[j].im;
            }
        }
        row[self.nd] = self.bt_re[k];
        row
    }

    /// Lᵀ u for u of length 2 n_t.
    fn lt_times(&self, u: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.nd + 1];
        for (k, &uk) in u.iter().enumerate() {
            if uk != 0.0 {
                for (o, l) in out.iter_mut().zip(self.l_row(k)) {
                    *o += uk * l;
                }
            }
        }
        out
    }

    /// L V for block-1 factor data (n × r): 2 n_t × r.
    fn l_times(&self, v: &[f64], r: usize) -> Vec<f64> {
        let (np, nt) = (self.nd_pix, self.nt);
        let mut out = vec![0.0; 2 * nt * r];
        for t in 0..nt {
            let g = &self.gt[t * np..(t + 1) * np];
            for k in 0..r {
                let (mut re, mut im) = (0.0, 0.0);
                for j in 0..np {
                    let (yr, yi) = (v[j * r + k], v[(np + j) * r + k]);
                    re += g[j].re * yr - g[j].im * yi;
                    im += g[j].im * yr + g[j].re * yi;
                }
                let a = v[self.nd * r + k];
                out[t * r + k] = re + self.bt_re[t] * a;
                out[(nt + t) * r + k] = im + self.bt_re[nt + t] * a;
            }
        }
        out
    }

    /// Lᵀ Z for Z (2 n_t × r): (nd + 1) × r.
    fn lt_times_mat(&self, z: &[f64], r: usize) -> Vec<f64> {
        let (np, nt) = (self.nd_pix, self.nt);
        let mut out = vec![0.0; (self.nd + 1) * r];
        for t in 0..nt {
            let g = &self.gt[t * np..(t + 1) * np];
            for k in 0..r {
                let (zr, zi) = (z[t * r + k], z[(nt + t) * r + k]);
                if zr == 0.0 && zi == 0.0 {
                    continue;
                }
                for j in 0..np {
                    out[j * r + k] += g[j].re * zr + g[j].im * zi;
                    out[(np + j) * r + k] += -g[j].im * zr + g[j].re * zi;
                }
                out[self.nd * r + k] += self.bt_re[t] * zr + self.bt_re[nt + t] * zi;
            }
        }
        out
    }

    /// G_design applied to the y part of each column, as complex N_d × r.
    fn gd_cols(&self, v: &[f64], r: usize, prof: &mut Profile) -> Result<Vec<c64>, SolverError> {
        if let Some((_, out)) = self.cache.borrow().iter().find(|(k, _)| k.as_slice() == v) {
            return Ok(out.clone());
        }
        let np = self.nd_pix;
        let mut out = vec![c64::new(0.0, 0.0); np * r];
        let flops = r as u64 * 3 * self.g.conv.flops();
        prof.run(Kernel::Green, flops, || -> Result<(), SolverError> {
            let ws: Vec<Vec<c64>> =
                (0..r).map(|k| (0..np).map(|j| c64::new(v[j * r + k], v[(np + j) * r + k])).collect()).collect();
            for (k, (gd, _)) in self.g.forward_batch(&ws)?.into_iter().enumerate() {
                for j in 0..np {
                    out[j * r + k] = gd[j];
                }
            }
            Ok(())
        })?;
        let mut c = self.cache.borrow_mut();
        if c.len() >= 3 {
            c.remove(0);
        }
        c.push((v.to_vec(), out.clone()));
        Ok(out)
    }

    /// G_design_realᵀ applied to Y (nd × r real), i.e. realify(Gᴴ complexify(Y)).
    fn gdt_cols(&self, y: &[f64], r: usize, prof: &mut Profile) -> Result<Vec<f64>, SolverError> {
        let np = self.nd_pix;
        let mut out = vec![0.0; self.nd * r];
        let zero_b = vec![c64::new(0.0, 0.0); self.nt];
        let flops = r as u64 * 3 * self.g.conv.flops();
        prof.run(Kernel::Green, flops, || -> Result<(), SolverError> {
            // Gᴴ x = conj(Gᵀ conj(x)).
            let ab: Vec<(Vec<c64>, Vec<c64>)> = (0..r)
                .map(|k| ((0..np).map(|j| c64::new(y[j * r + k], -y[(np + j) * r + k])).collect(), zero_b.clone()))
                .collect();
            for (k, g) in self.g.adjoint_batch(&ab)?.into_iter().enumerate() {
                for j in 0..np {
                    out[j * r + k] = g[j].re;
                    out[(np + j) * r + k] = -g[j].im;
                }
            }
            Ok(())
        })?;
        Ok(out)
    }

    fn try_apply_a(&self, u: &Factors<f64>, v: Option<&Factors<f64>>, out: &mut [f64], prof: &mut Profile) -> Result<(), SolverError> {
        let (b1, b2) = (BlockIdx::new(0), BlockIdx::new(1));
        let r = u.rank(b1);
        let (np, nd, nt) = (self.nd_pix, self.nd, self.nt);
        let ub = u.block(b1);
        let vb = v.map(|v| v.block(b1)).unwrap_or(ub);
        let gu = self.gd_cols(ub, r, prof)?;
        let gv = if v.is_some() { self.gd_cols(vb, r, prof)? } else { gu.clone() };
        let mut gur = vec![0.0; nd * r];
        let mut gvr = vec![0.0; nd * r];
        realify_into(&gu, r, np, &mut gur);
        realify_into(&gv, r, np, &mut gvr);
        let (ulp, vlp) = (u.block(b2), v.map(|v| v.block(b2)).unwrap_or(u.block(b2)));
        let bf = self.g.data.b_factor;
        prof.run(Kernel::OuterProduct, (8 * nd * r) as u64, || {
            let ua = &ub[nd * r..(nd + 1) * r];
            let va = &vb[nd * r..(nd + 1) * r];
            let mut trace = 0.0;
            for i in 0..nd {
                let (ui, vi) = (&ub[i * r..(i + 1) * r], &vb[i * r..(i + 1) * r]);
                let (gvi, gui) = (&gvr[i * r..(i + 1) * r], &gur[i * r..(i + 1) * r]);
                let (mut uv, mut ug, mut vg, mut cross) = (0.0, 0.0, 0.0, 0.0);
                for k in 0..r {
                    uv += ui[k] * vi[k];
                    ug += ui[k] * gvi[k];
                    vg += vi[k] * gui[k];
                    cross += ui[k] * va[k] + vi[k] * ua[k];
                }
                trace += uv;
                out[i + 1] = (uv + 0.5 * (ug + vg) - 0.5 * bf * self.bd_re[i] * cross + ulp[i] * vlp[i]) / self.scaling.row[i];
            }
            let aa: f64 = (0..r).map(|k| ua[k] * va[k]).sum();
            let lps: f64 = ulp.iter().zip(vlp).map(|(a, b)| a * b).sum();
            out[nd + 2] = (trace + aa + lps) / self.scaling.row[nd + 1];
        });
        let lu = self.l_times(ub, r);
        let lv = if v.is_some() { self.l_times(vb, r) } else { lu.clone() };
        prof.run(Kernel::SpmvA, (8 * nt * r) as u64, || {
            let q: f64 = lu.iter().zip(&lv).map(|(a, b)| a * b).sum();
            out[nd + 1] = q / self.scaling.row[nd];
            let mut p = 0.0;
            for cq in &self.cvec {
                for k in 0..r {
                    let (mut x, mut y) = (0.0, 0.0);
                    for t in 0..2 * nt {
                        x += cq[t] * lu[t * r + k];
                        y += cq[t] * lv[t * r + k];
                    }
                    p += x * y;
                }
            }
            out[0] = -p / self.scaling.obj;
        });
        Ok(())
    }

    fn try_apply_s(&self, w: &[f64], v: &Factors<f64>, out: &mut Factors<f64>, prof: &mut Profile) -> Result<(), SolverError> {
        let (b1, b2) = (BlockIdx::new(0), BlockIdx::new(1));
        let r = v.rank(b1);
        let (np, nd, nt) = (self.nd_pix, self.nd, self.nt);
        let vb = v.block(b1);
        let sc = &self.scaling;
        let w0 = w[0] / sc.obj;
        let wi: Vec<f64> = (0..nd).map(|i| w[i + 1] / sc.row[i]).collect();
        let wq = w[nd + 1] / sc.row[nd];
        let wt = w[nd + 2] / sc.row[nd + 1];
        let gv = self.gd_cols(vb, r, prof)?;
        let mut gvr = vec![0.0; nd * r];
        realify_into(&gv, r, np, &mut gvr);
        let mut wy = vec![0.0; nd * r];
        for i in 0..nd {
            for k in 0..r {
                wy[i * r + k] = wi[i] * vb[i * r + k];
            }
        }
        let gtw = self.gdt_cols(&wy, r, prof)?;
        let lv = self.l_times(vb, r);
        let mut z = vec![0.0; 2 * nt * r];
        prof.run(Kernel::SpmvAt, (8 * nt * r) as u64, || {
            for k in 0..r {
                let proj: Vec<f64> = self
                    .cvec
                    .iter()
                    .map(|cq| (0..2 * nt).map(|t| cq[t] * lv[t * r + k]).sum::<f64>())
                    .collect();
                for t in 0..2 * nt {
                    z[t * r + k] = wq * lv[t * r + k] - w0 * (self.cvec[0][t] * proj[0] + self.cvec[1][t] * proj[1]);
                }
            }
        });
        let ltz = self.lt_times_mat(&z, r);
        let bf = self.g.data.b_factor;
        let ob = out.block_mut(b1);
        prof.run(Kernel::SpmmS, (10 * nd * r) as u64, || {
            let va = &vb[nd * r..(nd + 1) * r];
            let mut arow = vec![0.0; r];
            for i in 0..nd {
                for k in 0..r {
                    let vik = vb[i * r + k];
                    ob[i * r + k] = wt * vik + wi[i] * vik + 0.5 * wi[i] * gvr[i * r + k] + 0.5 * gtw[i * r + k]
                        - 0.5 * bf * wi[i] * self.bd_re[i] * va[k]
                        + ltz[i * r + k];
                    arow[k] -= 0.5 * bf * wi[i] * self.bd_re[i] * vik;
                }
            }
            for k in 0..r {
                ob[nd * r + k] = wt * va[k] + arow[k] + ltz[nd * r + k];
            }
        });
        let vlp = v.block(b2).to_vec();
        let olp = out.block_mut(b2);
        for i in 0..=nd {
            let wl = if i < nd { wi[i] } else { 0.0 };
            olp[i] = (wl + wt) * vlp[i];
        }
        Ok(())
    }
}

impl SdpOperator<f64> for GreenSdp {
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
        if b.get() == 0 { self.layout.m } else { self.nd + 1 }
    }

    fn apply_a(&self, u: &Factors<f64>, v: Option<&Factors<f64>>, out: &mut [f64], prof: &mut Profile) {
        if let Err(e) = self.try_apply_a(u, v, out, prof) {
            tracing::error!("green apply_a: {e}");
            out.iter_mut().for_each(|x| *x = f64::NAN);
        }
    }

    fn apply_s(&self, w: &[f64], v: &Factors<f64>, out: &mut Factors<f64>, prof: &mut Profile) {
        if let Err(e) = self.try_apply_s(w, v, out, prof) {
            tracing::error!("green apply_s: {e}");
            out.data_mut().iter_mut().for_each(|x| *x = f64::NAN);
        }
    }

    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError> {
        let n = self.nd + 1;
        if b.get() == 1 {
            let diag = self.lp_diagonal(w, b).unwrap_or_default();
            let (i, &v) = diag
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.total_cmp(b.1))
                .ok_or_else(|| SolverError::Eig { block: 2, msg: "empty LP block".into() })?;
            let mut vector = vec![0.0; n];
            vector[i] = 1.0;
            return Ok(EigPair { value: v, vector, residual: 0.0, method: "lp-diagonal", iters: 0 });
        }
        let layout = Layout { m: self.layout.m, blocks: self.layout.blocks.clone() };
        let mut x = Factors::<f64>::zeros(&layout, &[1, 1]);
        let mut y = x.zeros_like();
        let mut sub = Profile::default();
        let e = eig::lanczos_matvec(n, self.lanczos_steps, 1e-10, 0x5eed, None, |xin, yout| {
            x.block_mut(BlockIdx::new(0)).copy_from_slice(xin);
            self.try_apply_s(w, &x, &mut y, &mut sub)?;
            yout.copy_from_slice(y.block(BlockIdx::new(0)));
            Ok(())
        })?;
        // The eigensolve counts as one Eig call holding all its time; its Green
        // applies also show in the Green call and flop counts.
        prof.calls[Kernel::Eig as usize] += 1;
        prof.flops[Kernel::Green as usize] += sub.flops[Kernel::Green as usize];
        prof.calls[Kernel::Green as usize] += sub.calls[Kernel::Green as usize];
        prof.nanos[Kernel::Eig as usize] += sub.nanos.iter().sum::<u64>();
        Ok(e)
    }

    fn lp_diagonal(&self, w: &[f64], b: BlockIdx) -> Option<Vec<f64>> {
        if b.get() != 1 {
            return None;
        }
        let nd = self.nd;
        let wt = w[nd + 2] / self.scaling.row[nd + 1];
        Some((0..=nd).map(|i| if i < nd { w[i + 1] / self.scaling.row[i] + wt } else { wt }).collect())
    }

    fn bytes(&self) -> usize {
        let (nr, nc) = self.g.conv.padded();
        self.gt.len() * 16 + nr * nc * 16 * 3 + self.g.n_other().pow(2) * 16 * usize::from(self.g.uses_lu())
    }
}
