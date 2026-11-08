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
//! The residual is computed in tiles, in compensated arithmetic: every
//! product is rounded once and added by TwoSum, so the only roundings that
//! scale with the products are the products' own, u |l_ik| |l_jk| each. The
//! rounding error of the computed residual is then at most
//! 2 u (1 + eta) rho(|L| |L|^T) plus terms of the size of the residual
//! itself (see `residual`), with rho bounded by Collatz-Wielandt
//! (`abs_gram_rho`).
//!
//! The shift sits just below the eigenvalue estimate. Small blocks take the
//! estimate from a dense eigensolver and widen the gap 4x per failed
//! factorization; large blocks bisect on Cholesky success. The bound is the
//! shift that factored minus the error terms, so the proof slack is the gap
//! plus those terms.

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
use crate::exact::{MIN_NORMAL, TINY, U, gamma_bound, rat, round_down};
use crate::par::par_map;

/// Output tile edge of the residual computation.
const TB: usize = 128;
/// Terms per register-accumulated block.
const KB: usize = 64;
const MR: usize = 8;
const NR: usize = 4;

/// Matrices up to this complex dimension get faer's dense eigensolver as the
/// lambda_min estimate, as in the file mode; larger ones use inverse subspace
/// iteration on a Cholesky factor.
pub const EIG_MAX: usize = 2048;

/// Bisection steps on the shift, at most, after the bracket is found.
const BISECT_MAX: usize = 48;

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

/// Error-free sum a + b = s + e (Knuth's TwoSum). Exact in binary64 with
/// round to nearest, including in the subnormal range.
#[inline(always)]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

/// Block sums of a_k conj(b_k) over one packed block, in compensated form:
/// each real product is rounded once and added to the running sum by
/// TwoSum, whose error goes to a separate plain accumulator. On return
/// (sr + er, si + ei) is the block's sum of the rounded products, up to the
/// rounding of the error accumulators.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn kernel(
    kb: usize,
    ar: &[f64],
    ai: &[f64],
    br: &[f64],
    bi: &[f64],
    sr: &mut [[f64; MR]; NR],
    si: &mut [[f64; MR]; NR],
    er: &mut [[f64; MR]; NR],
    ei: &mut [[f64; MR]; NR],
) {
    *sr = [[0.0; MR]; NR];
    *si = [[0.0; MR]; NR];
    *er = [[0.0; MR]; NR];
    *ei = [[0.0; MR]; NR];
    for k in 0..kb {
        let mut xr = [0.0f64; MR];
        let mut xi = [0.0f64; MR];
        xr.copy_from_slice(&ar[k * MR..k * MR + MR]);
        xi.copy_from_slice(&ai[k * MR..k * MR + MR]);
        for jj in 0..NR {
            let yr = br[k * NR + jj];
            let yi = bi[k * NR + jj];
            let (s_r, s_i) = (&mut sr[jj], &mut si[jj]);
            let (e_r, e_i) = (&mut er[jj], &mut ei[jj]);
            for ii in 0..MR {
                let (s, e) = two_sum(s_r[ii], xr[ii] * yr);
                let (s, e2) = two_sum(s, xi[ii] * yi);
                s_r[ii] = s;
                e_r[ii] += e + e2;
                let (t, f) = two_sum(s_i[ii], xi[ii] * yr);
                let (t, f2) = two_sum(t, -(xr[ii] * yi));
                s_i[ii] = t;
                e_i[ii] += f + f2;
            }
        }
    }
}

/// Computes the residual of the witness in `l` against H~ = fl(A~ - s I)
/// recomputed from G, in compensated arithmetic, with a rigorous bound on
/// the 2-norm of its rounding error.
///
/// Each real part of (L L^H)_ij is a sum of 2K real products. Each product
/// is rounded once, which costs at most u |x_k y_k|, and the real-part pairs
/// satisfy |xr yr| + |xi yi| <= |x| |y|, so the products cost at most
/// u B_ij per real part, B = |L| |L|^T. Every addition of a product, a block
/// or a group into its running sum is a TwoSum, so the leading sums plus the
/// exact TwoSum errors equal the sum of the rounded products exactly; the
/// errors (each at most u times a partial sum, so at most u (1 + u) B_ij
/// each, at most m = 4K + 4 of them) are summed plainly, which costs at
/// most gamma_m m u (1 + u) B_ij. The entry is then a = fl(h - S),
/// r = fl(a - E), at most u (|a| + |r|) (1 + u) more. Per complex entry the
/// error is at most 2 u (1 + eta) B_ij + 2 u (|a|_1 + |r|_1) (1 + u) plus
/// underflow in the products, with eta = 2u + gamma_m m u. So
/// ||fl(D) - D||_2 <= 2 u (1 + eta) rho(B) + ||(2 u (|a|_1 + |r|_1))_ij||_F
/// + underflow, with rho(B) bounded by `abs_gram_rho`.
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
        |t| -> Result<(f64, f64, f64, f64, f64), CertError> {
            let (ib, jb) = tiles[t];
            let (i0, i1) = (ib * TB, ((ib + 1) * TB).min(n));
            let (j0, j1) = (jb * TB, ((jb + 1) * TB).min(n));
            let (mi, mj) = (i1 - i0, j1 - j0);
            let si_ = mi.div_ceil(MR);
            let sj = mj.div_ceil(NR);
            let (pi, pj) = (si_ * MR, sj * NR);
            let mut s_re = vec![0.0f64; pi * pj];
            let mut s_im = vec![0.0f64; pi * pj];
            let mut e_re = vec![0.0f64; pi * pj];
            let mut e_im = vec![0.0f64; pi * pj];
            let (mut are, mut aim, mut bre, mut bim) =
                (Vec::new(), Vec::new(), Vec::new(), Vec::new());
            let mut cr = [[0.0f64; MR]; NR];
            let mut ci = [[0.0f64; MR]; NR];
            let mut cer = [[0.0f64; MR]; NR];
            let mut cei = [[0.0f64; MR]; NR];
            let kend = j1;
            let mut k0 = 0;
            while k0 < kend {
                let k1 = (k0 + KB).min(kend);
                let kb = k1 - k0;
                pack(l, n, i0, i1, k0, k1, MR, &mut are, &mut aim);
                pack(l, n, j0, j1, k0, k1, NR, &mut bre, &mut bim);
                for sb in 0..sj {
                    let bo = sb * kb * NR;
                    for sa in 0..si_ {
                        let ao = sa * kb * MR;
                        kernel(
                            kb,
                            &are[ao..ao + kb * MR],
                            &aim[ao..ao + kb * MR],
                            &bre[bo..bo + kb * NR],
                            &bim[bo..bo + kb * NR],
                            &mut cr,
                            &mut ci,
                            &mut cer,
                            &mut cei,
                        );
                        for jj in 0..NR {
                            let col = sb * NR + jj;
                            for ii in 0..MR {
                                let p = col * pi + sa * MR + ii;
                                let (a, e) = two_sum(s_re[p], cr[jj][ii]);
                                s_re[p] = a;
                                e_re[p] += e + cer[jj][ii];
                                let (b, f) = two_sum(s_im[p], ci[jj][ii]);
                                s_im[p] = b;
                                e_im[p] += f + cei[jj][ii];
                            }
                        }
                    }
                }
                k0 = k1;
            }
            let (mut sd, mut terms, mut sh, mut mhd, mut fin) =
                (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
            for c in j0..j1 {
                for r in i0.max(c)..i1 {
                    let e = co.entry(ctx.spec, ctx.g, r, c);
                    let (hr, hi) = if r == c {
                        (e.re - s, 0.0)
                    } else {
                        (e.re, e.im)
                    };
                    let p = (c - j0) * pi + (r - i0);
                    let ar = hr - s_re[p];
                    let dr = ar - e_re[p];
                    let (ai, di) = if r == c {
                        (0.0, 0.0)
                    } else {
                        let ai = hi - s_im[p];
                        (ai, ai - e_im[p])
                    };
                    if !(dr.is_finite() && di.is_finite() && ar.is_finite() && ai.is_finite()) {
                        return Err(CertError::Numerical("non-finite residual".into()));
                    }
                    let w = if r == c { 1.0 } else { 2.0 };
                    sd += w * (dr * dr + di * di);
                    let f = 2.0 * U * (ar.abs() + ai.abs() + dr.abs() + di.abs()) * (1.0 + U);
                    fin += w * f * f;
                    sh += w * (hr * hr + hi * hi);
                    terms += w;
                    if r == c {
                        mhd = mhd.max(hr.abs());
                    }
                }
            }
            Ok((sd, terms, sh, mhd, fin))
        },
    );
    let (mut sd, mut terms, mut mhd, mut fin) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for p in parts {
        let (a, b, _c, d, e) = p?;
        sd += a;
        terms += b;
        mhd = mhd.max(d);
        fin += e;
    }
    let computed = frob_bound(sd, terms)?;
    let m = 4 * n + 4;
    let eta = 2.0 * U + gamma_bound(m)? * (m as f64) * U * (1.0 + U);
    let rho_b = abs_gram_rho(l, n, ctx.threads)?;
    let under = (n as f64) * (4.0 * n as f64) * TINY;
    let e_round =
        (2.0 * U * (1.0 + eta) * rho_b + frob_bound(fin, terms)? + under) * (1.0 + 8.0 * U);
    ctx.log(&format!(
        "residual: computed {computed:.3e}, rounding {e_round:.3e} (rho(|L||L|^T) <= {rho_b:.3e})"
    ));
    let d_norm = computed + e_round;
    if !d_norm.is_finite() {
        return Err(CertError::Numerical("non-finite residual bound".into()));
    }
    Ok(Residual {
        d_norm,
        computed,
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
        // Start about one ulp of the scale below the estimate and widen 4x
        // per failed factorization, so the proof gives up little more gap
        // than the Cholesky witness needs.
        let mut gap = scale.max(est.abs()).max(f64::MIN_POSITIVE * 1e10) * (2.0f64).powi(-52);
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
    // Bracket the Cholesky threshold: lo factors, hi does not. Walk down
    // from the estimate (gap growing 8x per failure) until a shift factors;
    // if the first one did, walk up from it instead until one fails. Then
    // bisect until hi - lo is below 2^-10 of the shifts' size, or below
    // scale 2^-56. The estimate only chooses where to start; every shift is
    // tested by a factorization, and only lo's witness enters the proof.
    let mut lo = s0;
    let mut hi = f64::INFINITY;
    let mut holds = Some(lo);
    let mut attempt = |s: f64,
                       lo: &mut f64,
                       hi: &mut f64,
                       holds: &mut Option<f64>,
                       asm0: &mut AsmInfo,
                       tries: &mut u32|
     -> Result<bool, CertError> {
        *tries += 1;
        let (asm_s, ok) = assemble_factor(ctx, co, s, buf)?;
        ctx.log(&format!(
            "factor at s = {s:.9e}: {}",
            if ok { "ok" } else { "failed" }
        ));
        if ok {
            *lo = s;
            *asm0 = asm_s;
            *holds = Some(s);
        } else {
            *hi = hi.min(s);
            *holds = None;
        }
        Ok(ok)
    };
    for _ in 0..24 {
        let s = est - gap;
        if s <= lo || !s.is_finite() {
            break;
        }
        if attempt(s, &mut lo, &mut hi, &mut holds, &mut asm0, &mut tries)? {
            break;
        }
        gap *= 8.0;
    }
    if !hi.is_finite() {
        let mut up = gap
            .max(lo.abs() * (2.0f64).powi(-10))
            .max(scale * (2.0f64).powi(-56));
        for _ in 0..24 {
            let s = lo + up;
            if !s.is_finite() || !attempt(s, &mut lo, &mut hi, &mut holds, &mut asm0, &mut tries)? {
                break;
            }
            up *= 8.0;
        }
    }
    for _ in 0..BISECT_MAX {
        let tol = (lo.abs().max(hi.abs()) * (2.0f64).powi(-10)).max(scale * (2.0f64).powi(-56));
        if !hi.is_finite() || hi - lo <= tol {
            break;
        }
        let mid = lo + (hi - lo) / 2.0;
        if !(mid > lo && mid < hi) {
            break;
        }
        attempt(mid, &mut lo, &mut hi, &mut holds, &mut asm0, &mut tries)?;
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

/// Upper bound on |l_ij|: the computed modulus, raised by 4u for the
/// roundings of the squares, the sum and the square root.
#[inline]
fn modulus_up(z: c64) -> f64 {
    (z.re * z.re + z.im * z.im).sqrt() * (1.0 + 4.0 * U)
}

/// Rigorous upper bound on rho(|L| |L|^T) for the lower triangle of `l`
/// (column major, n x n). By Collatz-Wielandt, rho(B) <= max_i (B w)_i / w_i
/// for any positive w; w comes from power iteration and is not trusted.
/// B w = |L| (|L|^T w) is computed as two passes of nonnegative sums, each
/// raised by 1 + gamma_bound(n + 2) for its roundings (products included),
/// plus 2^-1022 per term for underflow. Rows are processed in fixed chunks,
/// so the result does not depend on the thread count.
pub fn abs_gram_rho(l: &[c64], n: usize, threads: usize) -> Result<f64, CertError> {
    if n == 0 {
        return Ok(0.0);
    }
    const CHUNK: usize = 256;
    let n_chunks = n.div_ceil(CHUNK);
    // v = |L|^T w: v_j = sum_{i >= j} |l_ij| w_i (column j).
    let lt_mul = |w: &[f64]| -> Vec<f64> {
        let parts = par_map(n_chunks, threads, |c| {
            let (j0, j1) = (c * CHUNK, ((c + 1) * CHUNK).min(n));
            (j0..j1)
                .map(|j| {
                    let col = &l[j * n..(j + 1) * n];
                    let mut s = 0.0f64;
                    for i in j..n {
                        s += modulus_up(col[i]) * w[i];
                    }
                    s
                })
                .collect::<Vec<f64>>()
        });
        parts.into_iter().flatten().collect()
    };
    // u = |L| v: u_i = sum_{j <= i} |l_ij| v_j, rows in chunks.
    let l_mul = |v: &[f64]| -> Vec<f64> {
        let parts = par_map(n_chunks, threads, |c| {
            let (i0, i1) = (c * CHUNK, ((c + 1) * CHUNK).min(n));
            let mut u = vec![0.0f64; i1 - i0];
            for j in 0..i1 {
                let col = &l[j * n..(j + 1) * n];
                let vj = v[j];
                for i in i0.max(j)..i1 {
                    u[i - i0] += modulus_up(col[i]) * vj;
                }
            }
            u
        });
        parts.into_iter().flatten().collect()
    };
    let mut w = vec![1.0f64; n];
    for _ in 0..16 {
        let u = l_mul(&lt_mul(&w));
        let mx = u.iter().fold(0.0f64, |m, &x| m.max(x));
        if mx.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) || !mx.is_finite() {
            break;
        }
        for (wi, ui) in w.iter_mut().zip(&u) {
            *wi = (ui / mx).max(1e-6);
        }
    }
    let g = 1.0 + gamma_bound(n + 2)?;
    let pad = n as f64 * MIN_NORMAL;
    let v: Vec<f64> = lt_mul(&w).into_iter().map(|x| x * g + pad).collect();
    let u: Vec<f64> = l_mul(&v).into_iter().map(|x| x * g + pad).collect();
    let mut b = 0.0f64;
    for i in 0..n {
        b = b.max(u[i] / w[i] * (1.0 + 4.0 * U));
    }
    if b.is_finite() {
        Ok(b)
    } else {
        Err(CertError::Numerical("non-finite |L||L|^T bound".into()))
    }
}
