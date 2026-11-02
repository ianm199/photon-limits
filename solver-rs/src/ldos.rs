//! The LDOS bound SDP (G4/G5b/G6a family) on a dense Green's matrix.
//!
//! Same X-problem as `builder/build_g4.py`: x = (Re P, Im P, s), N design
//! pixels, n = 2N + 1, rows
//! - 2j+1 (Re) and 2j+2 (Im) for pixel j: the real embedding of
//!   Herm(e_j k_jᵀ) and Herm(−i e_j k_jᵀ), k_j = (−G[j, :] + e_j/χ, −E_j);
//! - 2N+1: the normalization −Σ_j (cos θ Im_j + sin θ Re_j) + κ e_s e_sᵀ = κ;
//! - objective: maximize xᵀF₀x with xᵀF₀x = Re(s · (−½) g_src·P) / ρ_vac.
//! With a factor column w = (z, s), t(w) = z/χ − G z − E s, the pixel rows are
//! bilinear forms ½[Re(z̄_u t_v) + Re(z̄_v t_u)] (and Im). A(UVᵀ) needs G·Z;
//! S(w)·V needs G·Z and Gᴴ(γ∘Z), γ_j folding the Re, Im and normalization
//! weights of pixel j into one complex number.

use std::cell::RefCell;

use faer::{Mat, c64};

use crate::eig::{self, EigPair};
use crate::error::SolverError;
use crate::factors::Factors;
use crate::fdfd::LdosGreen;
use crate::layout::{BlockKind, BlockSpec, Layout};
use crate::operator::{Scaling, SdpOperator};
use crate::profile::{Kernel, Profile};
use crate::types::BlockIdx;

pub struct LdosSdp {
    pub green: LdosGreen,
    chi: c64,
    theta: f64,
    kappa: f64,
    layout: Layout,
    rhs: Vec<f64>,
    scaling: Scaling,
    cache: RefCell<Vec<(Vec<f64>, Mat<c64>)>>,
    pub lanczos_steps: usize,
    /// Threads for the dense G products. Each thread takes fixed 16-column
    /// chunks, so results do not depend on the thread count.
    pub threads: usize,
    /// Solve with C − εI (file units) in place of C, so a converged dual has
    /// F(y) ⪰ εI on the original problem and certifies with no correction.
    pub strict_eps: f64,
    /// Lanczos start vector: the previous λ_min call's Ritz vector.
    eig_warm: RefCell<Option<Vec<f64>>>,
}

fn czero() -> c64 {
    c64::new(0.0, 0.0)
}

impl LdosSdp {
    pub fn new(green: LdosGreen, chi: c64, theta: f64, kappa: f64, row_scaling: bool, threads: usize) -> Result<Self, SolverError> {
        let n_pix = green.n;
        let n = 2 * n_pix + 1;
        let m = 2 * n_pix + 1;
        let layout = Layout { m, blocks: vec![BlockSpec { kind: BlockKind::Sym, n, mult: 1.0 }] };
        let mut op = LdosSdp {
            green,
            chi,
            theta,
            kappa,
            layout,
            rhs: Vec::new(),
            scaling: Scaling { row: vec![1.0; m], obj: 1.0, b_norm: 0.0, c_norm: 0.0 },
            cache: RefCell::new(Vec::new()),
            lanczos_steps: 300,
            threads: threads.max(1),
            strict_eps: 0.0,
            eig_warm: RefCell::new(None),
        };
        let (norms, c_norm) = op.row_norms();
        let mut b_file = vec![0.0; m];
        b_file[m - 1] = kappa;
        let b_norm = kappa.abs();
        let (row, obj) = if row_scaling {
            (norms.iter().map(|&x| if x > 0.0 { x } else { 1.0 }).collect(), if c_norm > 0.0 { c_norm } else { 1.0 })
        } else {
            (vec![1.0; m], 1.0)
        };
        op.rhs = b_file.iter().zip(&row).map(|(b, s)| b / s).collect();
        op.scaling = Scaling { row, obj, b_norm, c_norm };
        Ok(op)
    }

    /// k_j from row j of G (`grow[l]` = G[j, l]).
    fn k_row(&self, j: usize, grow: &[c64]) -> (Vec<f64>, Vec<f64>) {
        let n = self.green.n;
        let ci = c64::new(1.0, 0.0) / self.chi;
        let mut p = vec![0.0; n + 1];
        let mut q = vec![0.0; n + 1];
        for l in 0..n {
            let mut k = -grow[l];
            if l == j {
                k += ci;
            }
            p[l] = k.re;
            q[l] = k.im;
        }
        let ke = -self.green.e_i[j];
        p[n] = ke.re;
        q[n] = ke.im;
        (p, q)
    }

    /// The two dense rows (a = j, b = N + j) of the unsymmetrized T for the Re
    /// (im = false) or Im constraint of pixel j, as `builder/ldos.py` builds them.
    fn t_rows(&self, j: usize, p: &[f64], q: &[f64], im: bool) -> (Vec<f64>, Vec<f64>) {
        let n = self.green.n;
        let nn = 2 * n + 1;
        let (mut ta, mut tb) = (vec![0.0; nn], vec![0.0; nn]);
        for l in 0..n {
            if im {
                ta[n + l] += p[l];
                ta[l] += q[l];
                tb[l] += -p[l];
                tb[n + l] += q[l];
            } else {
                ta[l] += p[l];
                ta[n + l] += -q[l];
                tb[n + l] += p[l];
                tb[l] += q[l];
            }
        }
        if im {
            ta[2 * n] += q[n];
            tb[2 * n] += -p[n];
        } else {
            ta[2 * n] += p[n];
            tb[2 * n] += q[n];
        }
        let _ = j;
        (ta, tb)
    }

    /// Frobenius norms of every constraint row (file units) and of F₀. Exact
    /// with a dense G. Through the LU, the pixel rows are exact and the
    /// normalization row is estimated as ‖T_tot‖_F (its exact value needs all
    /// of G at once); any positive row scale leaves the problem unchanged.
    fn row_norms(&self) -> (Vec<f64>, f64) {
        if !self.green.is_dense() {
            return self.row_norms_streamed();
        }
        let n = self.green.n;
        let m = 2 * n + 1;
        let mut norms = vec![0.0; m];
        let (c1, c2) = (-self.theta.sin(), -self.theta.cos());
        // F_ν = sym(T_tot) + κ e_s e_sᵀ with T_tot = Σ_j (c1 T_j^Re + c2 T_j^Im);
        // ‖sym(T)‖² = ½(‖T‖² + Σ T_ij T_ji). Rows a_j = j and b_j = N + j.
        let mut tot_rows: Vec<Vec<f64>> = Vec::with_capacity(2 * n);
        let mut tot_b: Vec<Vec<f64>> = Vec::with_capacity(n);
        for j in 0..n {
            let (p, q) = self.k_row(j, &self.green.g[j * n..(j + 1) * n]);
            norms[2 * j] = self.pixel_norm(j, &p, &q, false);
            norms[2 * j + 1] = self.pixel_norm(j, &p, &q, true);
            let (ra, rb) = self.t_rows(j, &p, &q, false);
            let (ia, ib) = self.t_rows(j, &p, &q, true);
            tot_rows.push(ra.iter().zip(&ia).map(|(x, y)| c1 * x + c2 * y).collect());
            tot_b.push(rb.iter().zip(&ib).map(|(x, y)| c1 * x + c2 * y).collect());
        }
        // Row r of T_tot: r < N is a_r, N ≤ r < 2N is b_{r−N}, 2N is zero.
        let row = |r: usize| -> Option<&Vec<f64>> {
            if r < n { Some(&tot_rows[r]) } else if r < 2 * n { Some(&tot_b[r - n]) } else { None }
        };
        let (mut fro, mut cross) = (0.0, 0.0);
        for r in 0..(2 * n) {
            if let Some(tr) = row(r) {
                for c in 0..(2 * n + 1) {
                    let v = tr[c];
                    if v == 0.0 {
                        continue;
                    }
                    fro += v * v;
                    if let Some(tc) = row(c) {
                        cross += v * tc[r];
                    }
                }
            }
        }
        // κ sits on the diagonal (2N, 2N), outside T_tot's rows.
        norms[m - 1] = (0.5 * (fro + cross) + self.kappa * self.kappa).sqrt();
        (norms, self.f0_norm())
    }

    /// ‖sym(T)‖_F of pixel j's Re (im = false) or Im constraint.
    fn pixel_norm(&self, j: usize, p: &[f64], q: &[f64], im: bool) -> f64 {
        let n = self.green.n;
        let (ta, tb) = self.t_rows(j, p, q, im);
        let (a, b) = (j, n + j);
        let mut s2 = 0.0;
        for c in 0..(2 * n + 1) {
            if c != a && c != b {
                s2 += (ta[c] * ta[c] + tb[c] * tb[c]) / 2.0;
            }
        }
        s2 += ta[a] * ta[a] + tb[b] * tb[b] + 2.0 * ((ta[b] + tb[a]) / 2.0).powi(2);
        s2.sqrt()
    }

    /// F₀: entries (s, c) = T/2 and (c, s) = T/2, T = [−½ Re g, ½ Im g] / ρ_vac.
    fn f0_norm(&self) -> f64 {
        let mut f0 = 0.0;
        for z in &self.green.g_src {
            let (a, b) = (-0.5 * z.re / self.green.rho_vac, 0.5 * z.im / self.green.rho_vac);
            f0 += (a * a + b * b) / 2.0;
        }
        f0.sqrt()
    }

    fn row_norms_streamed(&self) -> (Vec<f64>, f64) {
        const TILE: usize = 256;
        let n = self.green.n;
        let m = 2 * n + 1;
        let mut norms = vec![0.0; m];
        let (c1, c2) = (-self.theta.sin(), -self.theta.cos());
        let mut fro = 0.0;
        for j0 in (0..n).step_by(TILE) {
            let j1 = (j0 + TILE).min(n);
            let rows = self.green.rows_t(j0, j1, self.threads);
            for j in j0..j1 {
                let grow: Vec<c64> = (0..n).map(|l| rows[(l, j - j0)]).collect();
                let (p, q) = self.k_row(j, &grow);
                norms[2 * j] = self.pixel_norm(j, &p, &q, false);
                norms[2 * j + 1] = self.pixel_norm(j, &p, &q, true);
                let (ra, rb) = self.t_rows(j, &p, &q, false);
                let (ia, ib) = self.t_rows(j, &p, &q, true);
                for c in 0..m {
                    fro += (c1 * ra[c] + c2 * ia[c]).powi(2) + (c1 * rb[c] + c2 * ib[c]).powi(2);
                }
            }
        }
        norms[m - 1] = (fro + self.kappa * self.kappa).sqrt();
        (norms, self.f0_norm())
    }

    fn split(&self, v: &[f64], r: usize) -> (Mat<c64>, Vec<f64>) {
        let n = self.green.n;
        let z = Mat::<c64>::from_fn(n, r, |j, k| c64::new(v[j * r + k], v[(n + j) * r + k]));
        let s = (0..r).map(|k| v[2 * n * r + k]).collect();
        (z, s)
    }

    fn g_times(&self, v: &[f64], z: &Mat<c64>, prof: &mut Profile) -> Mat<c64> {
        if let Some((_, out)) = self.cache.borrow().iter().find(|(k, _)| k.as_slice() == v) {
            return out.clone();
        }
        let n = self.green.n;
        let r = z.ncols();
        let out = prof.run(Kernel::Green, 8 * (n * n * r) as u64, || self.green.apply(z.as_ref(), self.threads));
        let mut c = self.cache.borrow_mut();
        if c.len() >= 3 {
            c.remove(0);
        }
        c.push((v.to_vec(), out.clone()));
        out
    }

    fn gh_times(&self, y: &Mat<c64>, prof: &mut Profile) -> Mat<c64> {
        let n = self.green.n;
        prof.run(Kernel::Green, 8 * (n * n * y.ncols()) as u64, || self.green.apply_adjoint(y.as_ref(), self.threads))
    }

    /// t = Z/χ − G Z − E sᵀ.
    fn t_of(&self, z: &Mat<c64>, gz: &Mat<c64>, s: &[f64]) -> Mat<c64> {
        let ci = c64::new(1.0, 0.0) / self.chi;
        Mat::<c64>::from_fn(z.nrows(), z.ncols(), |j, k| z[(j, k)] * ci - gz[(j, k)] - self.green.e_i[j] * s[k])
    }
}

impl SdpOperator<f64> for LdosSdp {
    fn layout(&self) -> &Layout {
        &self.layout
    }
    fn rhs(&self) -> &[f64] {
        &self.rhs
    }
    fn scaling(&self) -> &Scaling {
        &self.scaling
    }
    fn touching(&self, _b: BlockIdx) -> usize {
        self.layout.m
    }

    fn apply_a(&self, u: &Factors<f64>, v: Option<&Factors<f64>>, out: &mut [f64], prof: &mut Profile) {
        let b0 = BlockIdx::new(0);
        let r = u.rank(b0);
        let n = self.green.n;
        let (zu, su) = self.split(u.block(b0), r);
        let gu = self.g_times(u.block(b0), &zu, prof);
        let (zv, sv, gv) = match v {
            Some(v) => {
                let (zv, sv) = self.split(v.block(b0), r);
                let gv = self.g_times(v.block(b0), &zv, prof);
                (zv, sv, gv)
            }
            None => (zu.clone(), su.clone(), gu.clone()),
        };
        let tu = self.t_of(&zu, &gu, &su);
        let tv = self.t_of(&zv, &gv, &sv);
        let sc = &self.scaling;
        prof.run(Kernel::OuterProduct, (16 * n * r) as u64, || {
            let (mut nre, mut nim) = (0.0, 0.0);
            let (c1, c2) = (-self.theta.sin(), -self.theta.cos());
            for j in 0..n {
                let (mut re, mut im) = (0.0, 0.0);
                for k in 0..r {
                    let a = zu[(j, k)].conj() * tv[(j, k)];
                    let b = zv[(j, k)].conj() * tu[(j, k)];
                    re += 0.5 * (a.re + b.re);
                    im += 0.5 * (a.im + b.im);
                }
                out[2 * j + 1] = re / sc.row[2 * j];
                out[2 * j + 2] = im / sc.row[2 * j + 1];
                nre += c1 * re;
                nim += c2 * im;
            }
            let ss: f64 = su.iter().zip(&sv).map(|(a, b)| a * b).sum();
            out[2 * n + 1] = (nre + nim + self.kappa * ss) / sc.row[2 * n];
            let mut obj = 0.0;
            for k in 0..r {
                let (mut gzv, mut gzu) = (czero(), czero());
                for j in 0..n {
                    gzv += self.green.g_src[j] * zv[(j, k)];
                    gzu += self.green.g_src[j] * zu[(j, k)];
                }
                obj += 0.5 * (su[k] * (-0.5 * gzv).re + sv[k] * (-0.5 * gzu).re);
            }
            let uv: f64 = u.block(b0).iter().zip(v.unwrap_or(u).block(b0)).map(|(a, b)| a * b).sum();
            out[0] = (-(obj / self.green.rho_vac) - self.strict_eps * uv) / sc.obj;
        });
    }

    fn apply_s(&self, w: &[f64], v: &Factors<f64>, out: &mut Factors<f64>, prof: &mut Profile) {
        let b0 = BlockIdx::new(0);
        let r = v.rank(b0);
        let n = self.green.n;
        let sc = &self.scaling;
        let wobj = -w[0] / sc.obj;
        let wn = w[2 * n + 1] / sc.row[2 * n];
        let gamma: Vec<c64> = (0..n)
            .map(|j| {
                c64::new(w[2 * j + 1] / sc.row[2 * j] - wn * self.theta.sin(), w[2 * j + 2] / sc.row[2 * j + 1] - wn * self.theta.cos())
            })
            .collect();
        let (zv, sv) = self.split(v.block(b0), r);
        let gz = self.g_times(v.block(b0), &zv, prof);
        let t = self.t_of(&zv, &gz, &sv);
        let y = Mat::<c64>::from_fn(n, r, |j, k| gamma[j] * zv[(j, k)]);
        let ghy = self.gh_times(&y, prof);
        let cchi = self.chi.conj();
        let rho = self.green.rho_vac;
        let ob = out.block_mut(b0);
        prof.run(Kernel::SpmmS, (24 * n * r) as u64, || {
            for k in 0..r {
                let mut gs = self.kappa * wn * sv[k];
                let mut gzsum = czero();
                for j in 0..n {
                    gs += -0.5 * (y[(j, k)].conj() * self.green.e_i[j]).re;
                    gzsum += self.green.g_src[j] * zv[(j, k)];
                }
                gs += wobj * 0.5 * (-0.5 * gzsum).re / rho;
                for j in 0..n {
                    let mut gzj = 0.5 * (gamma[j].conj() * t[(j, k)] + gamma[j] * zv[(j, k)] / cchi - ghy[(j, k)]);
                    gzj += wobj * (-0.25 * sv[k]) * self.green.g_src[j].conj() / rho;
                    ob[j * r + k] = gzj.re;
                    ob[(n + j) * r + k] = gzj.im;
                }
                ob[2 * n * r + k] = gs;
            }
            if self.strict_eps != 0.0 {
                let e = -w[0] * self.strict_eps / sc.obj;
                for (o, x) in ob.iter_mut().zip(v.block(b0)) {
                    *o += e * x;
                }
            }
        });
    }

    fn min_eig(&self, w: &[f64], b: BlockIdx, prof: &mut Profile) -> Result<EigPair, SolverError> {
        let n = self.layout.blocks[0].n;
        let mut x = Factors::<f64>::zeros(&self.layout, &[1]);
        let mut y = x.zeros_like();
        let mut sub = Profile::default();
        let warm = self.eig_warm.borrow().clone();
        let e = eig::lanczos_matvec(n, self.lanczos_steps, 1e-10, 0x5eed, warm.as_deref(), |xin, yout| {
            x.block_mut(b).copy_from_slice(xin);
            self.apply_s(w, &x, &mut y, &mut sub);
            yout.copy_from_slice(y.block(b));
            Ok(())
        })?;
        prof.calls[Kernel::Eig as usize] += 1;
        prof.flops[Kernel::Green as usize] += sub.flops[Kernel::Green as usize];
        prof.nanos[Kernel::Eig as usize] += sub.nanos.iter().sum::<u64>();
        *self.eig_warm.borrow_mut() = Some(e.vector.clone());
        Ok(e)
    }

    fn bytes(&self) -> usize {
        self.green.g.len() * 16
    }
}

