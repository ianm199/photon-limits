//! Rigorous lower bounds on lambda_min of one assembled complex Hermitian
//! matrix of the dense LDOS family.
//!
//! The argument is the file mode's (bound.rs). faer's dense complex LLT of
//! H~ = fl(A~ - s I) is only a witness. The certifier recomputes the residual
//! D = L L^H - H~ itself, recomputing H~ entry by entry from G, and uses
//!
//!   lambda_min(A) >= s - ||A~ - A||_2 - (shift rounding) - ||D||_2,
//!
//! because L L^H is positive semidefinite for any complex lower-triangular L.
//! Only the lower triangle of the buffer is read as L; anything above the
//! diagonal is ignored.
//!
//! The residual is computed in tiles with a fixed summation tree: products
//! are summed in blocks of KB terms (two additions per complex term), blocks
//! are summed in groups of GB, groups are summed in order, and the result is
//! subtracted from h~_ij. Every product passes through at most
//! DEPTH = 2 KB + GB + ceil(n / (KB GB)) + 2 roundings, so each real part has
//! error at most gamma_DEPTH (|h~_ij| + sum_k |l_ik| |l_jk|) plus underflow
//! (Higham, Accuracy and Stability of Numerical Algorithms, 2nd ed., eq. 4.4,
//! for any summation tree). By Cauchy-Schwarz sum_k |l_ik||l_jk| <= r_i r_j
//! with r_i the norm of row i of L, so the error matrix has 2-norm at most
//! 2 gamma_DEPTH (||H~||_F + ||L||_F^2) plus underflow.

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::{
    LltRegularization, cholesky_in_place, cholesky_in_place_scratch,
};
use faer::linalg::triangular_solve::{
    solve_lower_triangular_in_place, solve_upper_triangular_in_place,
};
use faer::{Mat, MatMut, MatRef, Par, Side, c64};
use num_rational::BigRational;

use crate::dense_assemble::{AsmInfo, Coefs, fill, frob_bound, shift_err};
use crate::dense_input::{DenseSpec, Green};
use crate::error::CertError;
use crate::exact::{MIN_NORMAL, TINY, gamma_bound, rat, round_down};
use crate::par::par_map;

/// Output tile edge of the residual computation.
const TB: usize = 128;
/// Terms per register-accumulated block.
const KB: usize = 64;
/// Blocks per group.
const GB: usize = 32;
const MR: usize = 8;
const NR: usize = 4;

/// Matrices up to this complex dimension get faer's dense eigensolver as the
/// lambda_min estimate, as in the file mode; larger ones use inverse subspace
/// iteration on a Cholesky factor.
pub const EIG_MAX: usize = 2048;

pub const METHOD_EIG: &str =
    "dense complex: faer eigvalsh estimate + faer LLT witness + verified residual";
pub const METHOD_ITER: &str = "dense complex: faer LLT + block Krylov estimate on the inverse \
+ faer LLT witness + verified residual";
pub const METHOD_FIXED: &str =
    "dense complex: faer LLT witness at half the Weyl margin + verified residual";

#[derive(Clone, Debug)]
pub struct DenseBound {
    /// Proven: lambda_min(A) >= lower.
    pub lower: f64,
    /// Numerical estimate of lambda_min(A~); not part of the proof.
    pub estimate: f64,
    pub slack: f64,
    /// Largest absolute entry of the real embedding of A~.
    pub scale: f64,
    pub method: &'static str,
    /// Cholesky factorizations attempted for this bound.
    pub factorizations: u32,
    pub parts: SlackParts,
}

/// The terms of lower = shift - assembly - shift_rounding - residual_computed
/// - residual_rounding (each an upper bound; the sum is taken exactly).
#[derive(Clone, Copy, Debug)]
pub struct SlackParts {
    pub shift: f64,
    pub assembly: f64,
    pub shift_rounding: f64,
    pub residual_computed: f64,
    pub residual_rounding: f64,
}

pub struct Ctx<'a> {
    pub spec: &'a DenseSpec,
    pub g: &'a Green,
    pub threads: usize,
    /// Complex dimension above which the iterative estimate is used.
    pub eig_max: usize,
    pub verbose: bool,
    pub t0: std::time::Instant,
}

impl Ctx<'_> {
    pub fn n(&self) -> usize {
        self.spec.n_px + 1
    }
    fn par(&self) -> Par {
        if self.threads <= 1 {
            Par::Seq
        } else {
            Par::rayon(self.threads)
        }
    }
    pub fn log(&self, msg: &str) {
        if self.verbose {
            eprintln!(
                "[{:9.2} s, rss {:.1} GB] {msg}",
                self.t0.elapsed().as_secs_f64(),
                peak_rss_gb()
            );
        }
    }
}

/// Peak resident set size of this process (Linux VmHWM), in GB.
pub fn peak_rss_gb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmHWM:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|k| k.parse::<f64>().ok())
        })
        .map(|kb| kb / 1024.0 / 1024.0)
        .unwrap_or(0.0)
}

/// Facts about a residual computation.
pub struct Residual {
    /// Rigorous bound on ||L L^H - H~||_2: `computed + rounding`.
    pub d_norm: f64,
    /// Frobenius bound of the computed residual.
    pub computed: f64,
    /// Bound on the rounding error of the residual computation.
    pub rounding: f64,
    pub max_hdiag: f64,
}

pub fn factor(buf: &mut [c64], n: usize, par: Par) -> bool {
    let a = MatMut::from_column_major_slice_mut(buf, n, n);
    let req = cholesky_in_place_scratch::<c64>(n, par, Default::default());
    let Ok(mut mem) = MemBuffer::try_new(req) else {
        return false;
    };
    let stack = MemStack::new(&mut mem);
    cholesky_in_place(
        a,
        LltRegularization::default(),
        par,
        stack,
        Default::default(),
    )
    .is_ok()
}

/// Packs rows `r0..r1` of L, columns `k0..k1`, into strips of `w` rows:
/// `out[(strip * kb + k) * w + i]`. Entries above the diagonal of L are read
/// as zero.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
fn pack(
    l: &[c64],
    n: usize,
    r0: usize,
    r1: usize,
    k0: usize,
    k1: usize,
    w: usize,
    re: &mut Vec<f64>,
    im: &mut Vec<f64>,
) {
    let kb = k1 - k0;
    let strips = (r1 - r0).div_ceil(w);
    re.clear();
    im.clear();
    re.resize(strips * kb * w, 0.0);
    im.resize(strips * kb * w, 0.0);
    for k in k0..k1 {
        let col = &l[k * n..(k + 1) * n];
        for r in r0.max(k)..r1 {
            let (s, i) = ((r - r0) / w, (r - r0) % w);
            let p = (s * kb + (k - k0)) * w + i;
            re[p] = col[r].re;
            im[p] = col[r].im;
        }
    }
}

/// c = sum_k a_k conj(b_k) over one packed block, two additions per term in
/// increasing k.
#[inline(always)]
fn kernel(
    kb: usize,
    ar: &[f64],
    ai: &[f64],
    br: &[f64],
    bi: &[f64],
    cr: &mut [[f64; MR]; NR],
    ci: &mut [[f64; MR]; NR],
) {
    *cr = [[0.0; MR]; NR];
    *ci = [[0.0; MR]; NR];
    for k in 0..kb {
        let mut xr = [0.0f64; MR];
        let mut xi = [0.0f64; MR];
        xr.copy_from_slice(&ar[k * MR..k * MR + MR]);
        xi.copy_from_slice(&ai[k * MR..k * MR + MR]);
        for jj in 0..NR {
            let yr = br[k * NR + jj];
            let yi = bi[k * NR + jj];
            let (rr, ri) = (&mut cr[jj], &mut ci[jj]);
            for ii in 0..MR {
                rr[ii] += xr[ii] * yr;
                rr[ii] += xi[ii] * yi;
                ri[ii] += xi[ii] * yr;
                ri[ii] -= xr[ii] * yi;
            }
        }
    }
}

/// Summation depth of the residual for dimension n (see the module comment).
fn depth(n: usize) -> usize {
    2 * KB + GB + n.div_ceil(KB * GB) + 2
}

/// Computes the residual of the witness in `l` against H~ = fl(A~ - s I)
/// recomputed from G.
pub fn residual(ctx: &Ctx, co: &Coefs, s: f64, l: &[c64]) -> Result<Residual, CertError> {
    let n = ctx.n();
    let nb = n.div_ceil(TB);
    // Tiles (I, J), I >= J, largest J first for load balance.
    let mut tiles = Vec::with_capacity(nb * (nb + 1) / 2);
    for jb in (0..nb).rev() {
        for ib in jb..nb {
            tiles.push((ib, jb));
        }
    }
    let parts = par_map(
        tiles.len(),
        ctx.threads,
        |t| -> Result<(f64, f64, f64, f64), CertError> {
            let (ib, jb) = tiles[t];
            let (i0, i1) = (ib * TB, ((ib + 1) * TB).min(n));
            let (j0, j1) = (jb * TB, ((jb + 1) * TB).min(n));
            let (mi, mj) = (i1 - i0, j1 - j0);
            let si = mi.div_ceil(MR);
            let sj = mj.div_ceil(NR);
            let (pi, pj) = (si * MR, sj * NR);
            let mut tot_re = vec![0.0f64; pi * pj];
            let mut tot_im = vec![0.0f64; pi * pj];
            let mut grp_re = vec![0.0f64; pi * pj];
            let mut grp_im = vec![0.0f64; pi * pj];
            let (mut are, mut aim, mut bre, mut bim) =
                (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            let mut cr = [[0.0f64; MR]; NR];
            let mut ci = [[0.0f64; MR]; NR];
            let kend = j1;
            let mut blocks_in_group = 0usize;
            let mut k0 = 0;
            while k0 < kend {
                let k1 = (k0 + KB).min(kend);
                let kb = k1 - k0;
                pack(l, n, i0, i1, k0, k1, MR, &mut are, &mut aim);
                pack(l, n, j0, j1, k0, k1, NR, &mut bre, &mut bim);
                for sb in 0..sj {
                    let bo = sb * kb * NR;
                    for sa in 0..si {
                        let ao = sa * kb * MR;
                        kernel(
                            kb,
                            &are[ao..ao + kb * MR],
                            &aim[ao..ao + kb * MR],
                            &bre[bo..bo + kb * NR],
                            &bim[bo..bo + kb * NR],
                            &mut cr,
                            &mut ci,
                        );
                        for jj in 0..NR {
                            let col = sb * NR + jj;
                            for ii in 0..MR {
                                let p = col * pi + sa * MR + ii;
                                grp_re[p] += cr[jj][ii];
                                grp_im[p] += ci[jj][ii];
                            }
                        }
                    }
                }
                blocks_in_group += 1;
                if blocks_in_group == GB {
                    for p in 0..pi * pj {
                        tot_re[p] += grp_re[p];
                        tot_im[p] += grp_im[p];
                        grp_re[p] = 0.0;
                        grp_im[p] = 0.0;
                    }
                    blocks_in_group = 0;
                }
                k0 = k1;
            }
            for p in 0..pi * pj {
                tot_re[p] += grp_re[p];
                tot_im[p] += grp_im[p];
            }
            let (mut sd, mut terms, mut sh, mut mhd) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for c in j0..j1 {
                for r in i0.max(c)..i1 {
                    let e = co.entry(ctx.spec, ctx.g, r, c);
                    let (hr, hi) = if r == c {
                        (e.re - s, 0.0)
                    } else {
                        (e.re, e.im)
                    };
                    let p = (c - j0) * pi + (r - i0);
                    let dr = hr - tot_re[p];
                    let di = if r == c { 0.0 } else { hi - tot_im[p] };
                    if !(dr.is_finite() && di.is_finite()) {
                        return Err(CertError::Numerical("non-finite residual".into()));
                    }
                    let w = if r == c { 1.0 } else { 2.0 };
                    sd += w * (dr * dr + di * di);
                    sh += w * (hr * hr + hi * hi);
                    terms += w;
                    if r == c {
                        mhd = mhd.max(hr.abs());
                    }
                }
            }
            Ok((sd, terms, sh, mhd))
        },
    );
    let (mut sd, mut terms, mut sh, mut mhd) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for p in parts {
        let (a, b, c, d) = p?;
        sd += a;
        terms += b;
        sh += c;
        mhd = mhd.max(d);
    }
    // ||L||_F^2 over the lower triangle: column sums in order, then summed.
    let cols = par_map(n, ctx.threads, |j| {
        let col = &l[j * n..(j + 1) * n];
        let mut s2 = 0.0f64;
        for x in &col[j..] {
            s2 += x.re * x.re + x.im * x.im;
        }
        s2
    });
    let mut lf2 = 0.0f64;
    for c in cols {
        lf2 += c;
    }
    let count = (n * (n + 1) / 2) as f64;
    let lf2_up = lf2 * (1.0 + gamma_bound(2 * n + 4)?) + 2.0 * count * MIN_NORMAL;
    let gam = gamma_bound(depth(n))?;
    let e_round =
        2.0 * gam * (frob_bound(sh, terms)? + lf2_up) + (n as f64) * (4.0 * n as f64) * TINY;
    let d_norm = frob_bound(sd, terms)? + e_round;
    if !d_norm.is_finite() {
        return Err(CertError::Numerical("non-finite residual bound".into()));
    }
    Ok(Residual {
        d_norm,
        computed: frob_bound(sd, terms)?,
        rounding: e_round,
        max_hdiag: mhd,
    })
}

/// lambda_min(A) >= s - err_norm - shift rounding - ||D||_2, exactly.
fn bound_at(
    ctx: &Ctx,
    co: &Coefs,
    s: f64,
    asm: &AsmInfo,
    l: &[c64],
) -> Result<(BigRational, SlackParts), CertError> {
    let res = residual(ctx, co, s, l)?;
    let e_shift = shift_err(res.max_hdiag);
    let parts = SlackParts {
        shift: s,
        assembly: asm.err_norm,
        shift_rounding: e_shift,
        residual_computed: res.computed,
        residual_rounding: res.rounding,
    };
    Ok((
        rat(s)? - rat(asm.err_norm)? - rat(e_shift)? - rat(res.d_norm)?,
        parts,
    ))
}

/// Assembles A~ - s I into `buf` and factors it. Returns the assembly facts
/// and whether the factorization succeeded.
fn assemble_factor(
    ctx: &Ctx,
    co: &Coefs,
    s: f64,
    buf: &mut [c64],
) -> Result<(AsmInfo, bool), CertError> {
    let asm = fill(ctx.spec, ctx.g, co, s, buf, ctx.threads)?;
    let ok = factor(buf, ctx.n(), ctx.par());
    Ok((asm, ok))
}

fn finish(
    lower: BigRational,
    parts: SlackParts,
    estimate: f64,
    scale: f64,
    method: &'static str,
    factorizations: u32,
) -> Result<DenseBound, CertError> {
    let lower = round_down(&lower)?;
    Ok(DenseBound {
        lower,
        estimate,
        slack: estimate - lower,
        scale,
        method,
        factorizations,
        parts,
    })
}

/// Proves a lower bound on lambda_min of sum_i coef_i F_i. `buf` is the
/// n x n work buffer and is overwritten.
pub fn lambda_min_lower(ctx: &Ctx, co: &Coefs, buf: &mut [c64]) -> Result<DenseBound, CertError> {
    let n = ctx.n();
    if n <= ctx.eig_max {
        let asm = fill(ctx.spec, ctx.g, co, 0.0, buf, ctx.threads)?;
        let est = {
            let m = MatRef::from_column_major_slice(buf, n, n).to_owned();
            match m.self_adjoint_eigenvalues(Side::Lower) {
                Ok(ev) if !ev.is_empty() && ev.iter().all(|x| x.is_finite()) => {
                    ev.iter().fold(f64::INFINITY, |acc, &x| acc.min(x))
                }
                _ => {
                    return Err(CertError::Numerical(
                        "dense block: eigenvalue estimate failed".into(),
                    ));
                }
            }
        };
        let scale = asm.scale;
        let mut gap = scale.max(est.abs()).max(f64::MIN_POSITIVE * 1e10) * (2.0f64).powi(-40);
        let mut tries = 0u32;
        for _ in 0..80 {
            let s = est - gap;
            tries += 1;
            let (asm_s, ok) = assemble_factor(ctx, co, s, buf)?;
            if ok && let Ok((lb, parts)) = bound_at(ctx, co, s, &asm_s, buf) {
                return finish(lb, parts, est, scale, METHOD_EIG, tries);
            }
            gap *= 4.0;
            if !gap.is_finite() {
                break;
            }
        }
        return Err(CertError::Numerical(
            "dense block: no Cholesky witness found".into(),
        ));
    }

    // Iterative path: a first factor at a safe shift s0 drives inverse
    // subspace iteration for the estimate, then the witness is taken just
    // below the estimate.
    let scale = fill(ctx.spec, ctx.g, co, 0.0, buf, ctx.threads)?
        .scale
        .max(f64::MIN_POSITIVE * 1e10);
    let mut tries = 0u32;
    let mut s0 = -scale * (2.0f64).powi(-20);
    let mut base = None;
    for _ in 0..6 {
        tries += 1;
        let (asm, ok) = assemble_factor(ctx, co, s0, buf)?;
        ctx.log(&format!(
            "factor at s0 = {s0:.3e}: {}",
            if ok { "ok" } else { "failed" }
        ));
        if ok {
            base = Some(asm);
            break;
        }
        s0 *= (2.0f64).powi(10);
    }
    let Some(mut asm0) = base else {
        return Err(CertError::Numerical(
            "dense block: no Cholesky witness found".into(),
        ));
    };
    let (est, change) = estimate_iterative(ctx, buf, s0, scale);
    ctx.log(&format!(
        "inverse iteration estimate lambda_min = {est:.6e}"
    ));
    let mut gap = scale.max(est.abs()) * (2.0f64).powi(-48);
    if change.is_finite() {
        gap = gap.max(4.0 * change);
    }
    // Shifts that factored (lo) and the lowest that did not (hi). First walk
    // down from the estimate with the gap growing 8x per failure; a first-try
    // success is the witness. After failures, bisect (lo, hi) up to 4 times.
    let mut lo = s0;
    let mut hi = f64::INFINITY;
    let mut holds = Some(lo);
    let mut bisections = 0;
    for step in 0..24 {
        let s = if !hi.is_finite() || (lo == s0 && est - gap > lo) {
            est - gap
        } else if bisections < 4 && hi - lo > 1e-4 * hi.abs().max(lo.abs()) {
            bisections += 1;
            lo + (hi - lo) / 2.0
        } else {
            break;
        };
        if s <= lo || s >= hi {
            if lo == s0 && hi.is_finite() && bisections < 4 {
                // The walk passed s0: bisect between s0 and the lowest failure.
                gap = f64::INFINITY;
                continue;
            }
            break;
        }
        tries += 1;
        let (asm_s, ok) = assemble_factor(ctx, co, s, buf)?;
        ctx.log(&format!(
            "factor at s = {s:.6e}: {}",
            if ok { "ok" } else { "failed" }
        ));
        if ok {
            if step == 0
                && let Ok((lb, parts)) = bound_at(ctx, co, s, &asm_s, buf)
            {
                ctx.log("residual done");
                return finish(lb, parts, est, scale, METHOD_ITER, tries);
            }
            lo = s;
            asm0 = asm_s;
            holds = Some(s);
        } else {
            hi = hi.min(s);
            holds = None;
            gap *= 8.0;
        }
    }
    if holds != Some(lo) {
        tries += 1;
        let (asm_s, ok) = assemble_factor(ctx, co, lo, buf)?;
        if !ok {
            return Err(CertError::Numerical(
                "dense block: factor failed on repeat".into(),
            ));
        }
        asm0 = asm_s;
    }
    let (lb, parts) = bound_at(ctx, co, lo, &asm0, buf)?;
    let est = if hi.is_finite() { est.min(hi) } else { est };
    finish(lb, parts, est, scale, METHOD_ITER, tries)
}

/// Proves lambda_min >= lower from one witness at a fixed shift s (no
/// estimate). Returns None when the factorization fails.
pub fn lower_at_fixed_shift(
    ctx: &Ctx,
    co: &Coefs,
    s: f64,
    buf: &mut [c64],
) -> Result<Option<DenseBound>, CertError> {
    let (asm, ok) = assemble_factor(ctx, co, s, buf)?;
    if !ok {
        return Ok(None);
    }
    let (lb, parts) = bound_at(ctx, co, s, &asm, buf)?;
    finish(lb, parts, s, asm.scale, METHOD_FIXED, 1).map(Some)
}

/// Orthonormalizes the columns of v by classical Gram-Schmidt applied twice.
fn orthonormalize(v: &mut Mat<c64>) {
    let (n, b) = (v.nrows(), v.ncols());
    for j in 0..b {
        for _ in 0..2 {
            for i in 0..j {
                let mut d = c64::new(0.0, 0.0);
                for r in 0..n {
                    d += v[(r, i)].conj() * v[(r, j)];
                }
                for r in 0..n {
                    let x = v[(r, i)];
                    v[(r, j)] -= x * d;
                }
            }
        }
        let mut nrm = 0.0f64;
        for r in 0..n {
            nrm += v[(r, j)].norm_sqr();
        }
        let nrm = nrm.sqrt();
        if nrm > 0.0 {
            for r in 0..n {
                v[(r, j)] /= nrm;
            }
        }
    }
}

/// Estimate of lambda_min from a block Krylov space of (L L^H)^-1, with L the
/// factor of A~ - s0 I held in `buf`: the largest Ritz value mu of the inverse
/// on the space gives lambda_min ~ s0 + 1/mu. Full reorthogonalization; Ritz
/// values from the projected matrix Q^H (L L^H)^-1 Q.
fn estimate_iterative(ctx: &Ctx, buf: &[c64], s0: f64, scale: f64) -> (f64, f64) {
    let n = ctx.n();
    let b = 8.min(n);
    let steps = (n / b).clamp(1, 24);
    let l = MatRef::from_column_major_slice(buf, n, n);
    let mut q = Mat::<c64>::zeros(n, b * (steps + 1));
    let mut w = Mat::<c64>::zeros(n, b * steps);
    let mut st = 0x9E3779B97F4A7C15u64;
    let mut rnd = || {
        st = st
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((st >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    };
    let mut v = Mat::<c64>::zeros(n, b);
    for j in 0..b {
        for r in 0..n {
            v[(r, j)] = c64::new(rnd(), rnd());
        }
    }
    orthonormalize(&mut v);
    q.subcols_mut(0, b).copy_from(&v);
    let mut est = f64::INFINITY;
    let mut change = f64::INFINITY;
    let mut k = 0;
    for step in 0..steps {
        let mut x = q.subcols(step * b, b).to_owned();
        solve_lower_triangular_in_place(l, x.as_mut(), ctx.par());
        solve_upper_triangular_in_place(l.adjoint(), x.as_mut(), ctx.par());
        w.subcols_mut(step * b, b).copy_from(&x);
        k = (step + 1) * b;
        let t = q.subcols(0, k).adjoint() * w.subcols(0, k);
        let t = Mat::<c64>::from_fn(k, k, |i, j| (t[(i, j)] + t[(j, i)].conj()) * 0.5);
        let mu = match t.self_adjoint_eigenvalues(Side::Lower) {
            Ok(ev) => ev.iter().fold(0.0f64, |a, &x| a.max(x)),
            Err(_) => 0.0,
        };
        if !(mu > 0.0 && mu.is_finite()) {
            break;
        }
        let e = s0 + 1.0 / mu;
        change = (est - e).abs();
        let done = change <= 1e-15 * scale.max(e.abs());
        est = e;
        if done || step + 1 == steps {
            break;
        }
        // Next block: x orthogonalized twice against the basis, then itself.
        for _ in 0..2 {
            let c = q.subcols(0, k).adjoint() * &x;
            x -= q.subcols(0, k) * &c;
        }
        orthonormalize(&mut x);
        q.subcols_mut(k, b).copy_from(&x);
    }
    ctx.log(&format!("block Krylov estimate after {} vectors", k));
    if est.is_finite() {
        (est, change)
    } else {
        (s0, f64::INFINITY)
    }
}
