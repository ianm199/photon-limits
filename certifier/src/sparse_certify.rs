//! Certification of one dual vector against a field-form (sparse) LDOS
//! instance. The dual is the dense-ldos one: the field form has the same
//! pixel and normalization constraints, and the physics L z = 0 enters only
//! through the proof that F(y) is positive definite on null(L).

use std::path::Path;
use std::time::Instant;

use num_rational::BigRational;
use num_traits::{Signed, Zero};
use serde_json::{Map, Value, json};

use crate::certify::{
    CertifiedObjective, Outcome, RIGOR, r_dependence, read, sha256_hex, source_sha256,
};
use crate::dense_assemble::Coefs;
use crate::dense_bound::peak_rss_gb;
use crate::error::CertError;
use crate::exact::{json_down, json_up, rat, round_up};
use crate::inputs::{Direction, RowNuRole, parse_dual};
use crate::sparse_bound::{
    Attempt, Factorizer, Layout, Saddle, assemble, attempt, equilibrate, negatives_dd,
};
use crate::sparse_input::{SparseSpec, helmholtz, parse_sparse_spec};

#[derive(Clone, Copy, Debug)]
pub struct SparseOptions {
    /// Threads for faer's factorization. 1 is deterministic by construction.
    pub threads: usize,
    /// A single congruence weight (a power of two) instead of the
    /// schedule.
    pub beta_override: Option<f64>,
    pub verbose: bool,
}

impl Default for SparseOptions {
    fn default() -> Self {
        Self {
            threads: 1,
            beta_override: None,
            verbose: false,
        }
    }
}

struct Proof {
    sad_err: f64,
    scale: f64,
    ell: f64,
    total: usize,
    factor_nnz: usize,
    tries: Vec<(f64, Attempt)>,
    /// (beta, sigma, negative pivots) when the double-double count at the
    /// smallest shift exceeded rows(L).
    excess: Option<(f64, f64, usize)>,
}

impl Proof {
    fn proven(&self) -> Option<&Attempt> {
        self.tries.iter().map(|(_, a)| a).find(|a| a.proven)
    }
}

fn log(opts: &SparseOptions, t0: Instant, msg: &str) {
    if opts.verbose {
        eprintln!(
            "[{:8.2} s, {:6.2} GB] {msg}",
            t0.elapsed().as_secs_f64(),
            peak_rss_gb()
        );
    }
}

/// Shifts tried, as multiples of max |K entry|: 2^-20, 2^-22, ..., 2^-52.
const SHIFT_START: i32 = -20;
const SHIFT_STEPS: i32 = 17;

/// Tries to prove F(y) > 0 on null(L) at the coefficient vector `coef`
/// (coef[0] = -1, coef[1..] = y).
/// Congruence weights tried in turn. Each beta gives a different witness of
/// the same inertia; the backward error of the unpivoted factorization
/// depends on it, unpredictably, by up to two orders of magnitude.
const BETAS: [f64; 5] = [0.0625, 0.25, 0.015625, 1.0, 0.00390625];
/// Bisection steps on sigma, between the largest shift that failed the
/// inertia count and the first that passed.
const BISECT: usize = 5;
/// Shift reductions tried when the double-double witness has more negative
/// pivots than the binary64 factorization that chose the shift.
const DD_RETRIES: usize = 2;
const DD_BACKOFF: f64 = 16.0;
/// Growth steps (factor 16 each, from 2^-30 of max(|y_nu|, 1/kappa)) and
/// bisection steps of the correction search.
const GROW_STEPS: i32 = 16;
const BISECT_T: usize = 6;

/// Tries to prove F(y) > 0 on null(L) at the coefficient vector `coef`
/// (coef[0] = -1, coef[1..] = y). For each beta: the pivot count at the
/// smallest grid shift, in binary64 and, when that fails, in double-double.
/// A double-double excess there ends the search. Otherwise a shift is chosen
/// by `shift_b64`, or by `shift_dd` when only the double-double count passed,
/// then the double-double witness and its residual at that shift. The first
/// proof wins. The counts choose shifts only; the proof is the witness.
fn prove(
    spec: &SparseSpec,
    m: &[Vec<(usize, f64, f64)>],
    coef: &[f64],
    fz: &mut Option<Factorizer>,
    opts: &SparseOptions,
    t0: Instant,
) -> Result<Proof, CertError> {
    let co = Coefs::new(&spec.dense, coef)?;
    let betas: Vec<f64> = match opts.beta_override {
        Some(b) => vec![b],
        None => BETAS.to_vec(),
    };
    let mut tries = Vec::new();
    let mut info = None;
    let mut excess = None;
    for &beta in &betas {
        let mut sad: Saddle = assemble(spec, m, &co, beta)?;
        equilibrate(&mut sad)?;
        log(
            opts,
            t0,
            &format!(
                "beta {beta}: assembled K, n {}, nnz {}",
                sad.k.n,
                sad.k.val.len()
            ),
        );
        if fz.is_none() {
            *fz = Some(Factorizer::new(
                &sad.k,
                &Layout {
                    ng: sad.ng,
                    nd: sad.nd,
                },
                &sad.pix_of,
                opts.threads,
            )?);
            log(opts, t0, "symbolic analysis done");
        }
        let f = fz
            .as_ref()
            .ok_or_else(|| CertError::Numerical("no factorizer".into()))?;
        info = Some((sad.err_norm, sad.scale, sad.ell, sad.k.n, f.factor_nnz()));
        let ok = |a: &Option<Attempt>| a.as_ref().is_some_and(|a| a.negatives <= sad.m_c);
        // The number of eigenvalues below sigma grows with sigma, so an
        // excess at the smallest grid shift rules out every grid shift at
        // this beta. K is congruent across beta, so its negative eigenvalues
        // number the same for every beta; the excess then rules out the
        // other betas too, unless it is a positive eigenvalue below
        // sigma_min that another beta would place higher. The search stops
        // on the double-double count; the binary64 count only saves its
        // cost when it passes. Both choose what to try, never what is
        // accepted.
        let sigma_min = sad.scale * (2.0f64).powi(SHIFT_START - 2 * (SHIFT_STEPS - 1));
        let mut dd_search = false;
        if !ok(&attempt(&sad, f, sigma_min, false)?) {
            match negatives_dd(&sad, f, sigma_min)? {
                Some(n) if n > sad.m_c => {
                    log(
                        opts,
                        t0,
                        &format!(
                            "beta {beta}: {n} negative pivots at the smallest shift \
                             {sigma_min:.3e} (limit {}), no shift can pass",
                            sad.m_c
                        ),
                    );
                    excess = Some((beta, sigma_min, n));
                    break;
                }
                Some(_) => dd_search = true,
                None => {}
            }
        }
        let chosen = if dd_search {
            shift_dd(&sad, f, sigma_min)?
        } else {
            shift_b64(&sad, f)?
        };
        let Some(lo) = chosen else {
            log(
                opts,
                t0,
                &format!("beta {beta}: no shift passed the inertia count"),
            );
            continue;
        };
        if dd_search {
            log(
                opts,
                t0,
                &format!(
                    "beta {beta}: binary64 count fails at the smallest shift; double-double count chose sigma {lo:.3e}"
                ),
            );
        }
        // The proof's witness is the double-double factorization. Its pivot
        // count can differ from the count that chose lo; then the shift
        // drops by DD_BACKOFF a few times. A shift at or below the assembly
        // error cannot be proven: the proof error is at least that.
        let mut proof_attempt = None;
        for b in 0..=DD_RETRIES {
            let sigma = lo / DD_BACKOFF.powi(b as i32);
            if sigma <= sad.err_norm {
                break;
            }
            let Some(a) = attempt(&sad, f, sigma, true)? else {
                continue;
            };
            let inertia_ok = a.negatives <= sad.m_c;
            proof_attempt = Some(a);
            if inertia_ok {
                break;
            }
        }
        let Some(a) = proof_attempt else {
            continue;
        };
        log(
            opts,
            t0,
            &format!(
                "beta {beta}: sigma {:.3e}, {} negative pivots (limit {}), error {:.3e}{}",
                a.sigma,
                a.negatives,
                sad.m_c,
                a.total_err,
                if a.proven { ", proven" } else { "" }
            ),
        );
        let proven = a.proven;
        tries.push((beta, a));
        if proven {
            break;
        }
    }
    let (sad_err, scale, ell, total, factor_nnz) =
        info.ok_or_else(|| CertError::Numerical("no congruence weight tried".into()))?;
    Ok(Proof {
        sad_err,
        scale,
        ell,
        total,
        factor_nnz,
        tries,
        excess,
    })
}

/// The binary64 shift search: the first grid shift scale 2^(-20 - 2j) whose
/// count passes, raised by bisection toward the last one that failed.
pub fn shift_b64(sad: &Saddle, f: &Factorizer) -> Result<Option<f64>, CertError> {
    let ok = |a: &Option<Attempt>| a.as_ref().is_some_and(|a| a.negatives <= sad.m_c);
    let mut fail: Option<f64> = None;
    let mut pass: Option<f64> = None;
    for j in 0..SHIFT_STEPS {
        let sigma = sad.scale * (2.0f64).powi(SHIFT_START - 2 * j);
        if ok(&attempt(sad, f, sigma, false)?) {
            pass = Some(sigma);
            break;
        }
        fail = Some(sigma);
    }
    let (Some(mut lo), Some(mut hi)) = (pass, fail) else {
        return Ok(pass);
    };
    for _ in 0..BISECT {
        let mid = (lo * hi).sqrt();
        if !(mid > lo && mid < hi) {
            break;
        }
        if ok(&attempt(sad, f, mid, false)?) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(Some(lo))
}

/// The double-double shift search, for when the binary64 count fails at the
/// smallest shift `sigma_min` and the double-double count passes there:
/// the largest grid shift if it passes, else bisection in log scale between
/// the two.
pub fn shift_dd(sad: &Saddle, f: &Factorizer, sigma_min: f64) -> Result<Option<f64>, CertError> {
    let ok = |s: f64| -> Result<bool, CertError> {
        Ok(negatives_dd(sad, f, s)?.is_some_and(|n| n <= sad.m_c))
    };
    let mut hi = sad.scale * (2.0f64).powi(SHIFT_START);
    if ok(hi)? {
        return Ok(Some(hi));
    }
    let mut lo = sigma_min;
    for _ in 0..BISECT {
        let mid = (lo * hi).sqrt();
        if !(mid > lo && mid < hi) {
            break;
        }
        if ok(mid)? {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(Some(lo))
}

fn f(x: f64) -> Value {
    json!(x)
}

fn proof_json(p: &Proof) -> Value {
    let tries: Vec<Value> = p
        .tries
        .iter()
        .map(|(beta, a)| {
            json!({
                "beta": beta,
                "sigma": a.sigma,
                "negative_pivots": a.negatives,
                "error_bound": if a.total_err.is_finite() { json!(a.total_err) } else { Value::Null },
                "residual": if a.residual.is_finite() { json!(a.residual) } else { Value::Null },
                "assembly_error": a.assembly_error,
                "shift_rounding": a.shift_rounding,
                // sigma / total_err rounded to nearest; `proven` is the exact test.
                "margin": if a.total_err.is_finite() && a.total_err > 0.0 {
                    json!(a.sigma / a.total_err)
                } else {
                    Value::Null
                },
                "proven": a.proven,
            })
        })
        .collect();
    let mut v = json!({
        "saddle_size": p.total,
        "factor_nnz": p.factor_nnz,
        "assembly_error": p.sad_err,
        "scale": p.scale,
        "l_row_scale": p.ell,
        "shifts": tries,
    });
    if let (Some((beta, sigma, n)), Value::Object(o)) = (p.excess, &mut v) {
        o.insert(
            "inertia_excess".into(),
            json!({"beta": beta, "sigma": sigma, "negative_pivots": n}),
        );
    }
    v
}

pub fn certify_sparse(spec: &Path, y: &Path, opts: &SparseOptions) -> Outcome {
    let mut rep = Map::new();
    rep.insert(
        "certifier".into(),
        json!({
            "name": "certify",
            "version": env!("CARGO_PKG_VERSION"),
            "source_sha256": source_sha256(),
        }),
    );
    rep.insert("mode".into(), json!("sparse-ldos"));
    for k in [
        "certified_objective",
        "certified_physical_bound",
        "physical_bound_direction",
        "correction",
        "r_dependence",
    ] {
        rep.insert(k.into(), Value::Null);
    }
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        crate::exact::check_fp_env().and_then(|()| run(spec, y, opts, &mut rep))
    }));
    let (status, certified) = match result {
        Ok(Ok(c)) => ("certified".to_owned(), Some(c)),
        Ok(Err(e)) => (format!("refused: {e}"), None),
        Err(_) => ("refused: internal panic".to_owned(), None),
    };
    if certified.is_none() {
        for k in [
            "certified_objective",
            "certified_physical_bound",
            "physical_bound_direction",
            "r_dependence",
        ] {
            rep.insert(k.into(), Value::Null);
        }
    }
    rep.insert("status".into(), Value::String(status));
    Outcome {
        json: Value::Object(rep),
        certified,
    }
}

fn run(
    spec_path: &Path,
    ypath: &Path,
    opts: &SparseOptions,
    rep: &mut Map<String, Value>,
) -> Result<CertifiedObjective, CertError> {
    let t0 = Instant::now();
    if let Some(b) = opts.beta_override
        && !(b > 0.0 && b.is_finite() && b == (2.0f64).powi(b.log2().round() as i32))
    {
        return Err(CertError::Meta(
            "beta must be a positive power of two".into(),
        ));
    }
    let spec_bytes = read(spec_path, "spec file")?;
    let y_bytes = read(ypath, "dual vector file")?;
    rep.insert(
        "inputs".into(),
        json!({
            "spec_sha256": sha256_hex(&spec_bytes),
            "y_sha256": sha256_hex(&y_bytes),
        }),
    );
    let spec = parse_sparse_spec(&spec_bytes)?;
    rep.insert(
        "sense".into(),
        json!({"scale": spec.dense.scale_text, "offset": spec.dense.offset_text}),
    );
    let m = spec.m();
    rep.insert("m".into(), json!(m));
    rep.insert("n_px".into(), json!(spec.n_px()));
    rep.insert("grid".into(), json!([spec.nx, spec.ny]));
    let y = parse_dual(ypath, &y_bytes)?;
    if y.len() != m {
        return Err(CertError::Dual(format!(
            "dual vector has {} entries, m is {m}",
            y.len()
        )));
    }
    rep.insert("identity_direction_index".into(), json!(m));
    let c_nu = rat(spec.dense.kappa)?;
    rep.insert("c_nu".into(), f(round_up(&c_nu)?));
    if c_nu.is_negative() {
        return Err(CertError::IdentityClaim(format!(
            "c_nu = kappa = {} < 0: raising y_nu lowers c^T y without bound",
            spec.dense.kappa
        )));
    }
    let y_nu = y[m - 1];
    let raw = &c_nu * rat(y_nu)?;
    rep.insert("raw_objective".into(), json_up(&raw)?);

    let mrows = helmholtz(&spec)?;
    log(opts, t0, "operator built");
    let mut fz = None;
    let mut coef = Vec::with_capacity(m + 1);
    coef.push(-1.0);
    coef.extend_from_slice(&y);
    let first = prove(&spec, &mrows, &coef, &mut fz, opts, t0)?;
    rep.insert("proof".into(), proof_json(&first));

    // Correction: raise y_nu until the direct proof at y' succeeds. t grows
    // by 16 from base 2^-30 until a proof succeeds, then bisects (in log
    // scale) toward the last t that failed. Every certified point is proven
    // directly; the search only chooses where to look.
    let mut y_nu_new = y_nu;
    let mut attempts = 0u32;
    let mut proof = first;
    if proof.proven().is_none() {
        let base = y_nu
            .abs()
            .max(spec.dense.kappa.abs().recip())
            .max(f64::MIN_POSITIVE);
        let mut try_t = |t: f64, attempts: &mut u32| -> Result<(f64, Option<Proof>), CertError> {
            *attempts += 1;
            let y2 = round_up(&(rat(y_nu)? + rat(t)?))?;
            let mut c2 = coef.clone();
            c2[m] = y2;
            log(
                opts,
                t0,
                &format!("correction attempt {attempts}: y_nu' = {y2:e}"),
            );
            let p = prove(&spec, &mrows, &c2, &mut fz, opts, t0)?;
            Ok((y2, p.proven().is_some().then_some(p)))
        };
        let mut lo_t = 0.0f64;
        let mut found: Option<(f64, f64, Proof)> = None;
        for i in 0..GROW_STEPS {
            let t = base * (2.0f64).powi(-30 + 4 * i);
            let (y2, p) = try_t(t, &mut attempts)?;
            if let Some(p) = p {
                found = Some((t, y2, p));
                break;
            }
            lo_t = t;
        }
        let Some((mut hi_t, mut hi_y, mut hi_p)) = found else {
            return Err(CertError::Verification(format!(
                "no shift proved F(y') positive definite on null(L) after {attempts} corrections"
            )));
        };
        if lo_t > 0.0 {
            for _ in 0..BISECT_T {
                let mid = (lo_t * hi_t).sqrt();
                if !(mid > lo_t && mid < hi_t) {
                    break;
                }
                let (y2, p) = try_t(mid, &mut attempts)?;
                match p {
                    Some(p) => {
                        hi_t = mid;
                        hi_y = y2;
                        hi_p = p;
                    }
                    None => lo_t = mid,
                }
            }
        }
        y_nu_new = hi_y;
        proof = hi_p;
        rep.insert("corrected_proof".into(), proof_json(&proof));
    }
    let ok = proof
        .proven()
        .ok_or_else(|| CertError::Verification("no proof".into()))?;
    rep.insert("shift".into(), f(ok.sigma));
    rep.insert("proof_error_bound".into(), f(ok.total_err));
    let t_exact = rat(y_nu_new)? - rat(y_nu)?;
    rep.insert(
        "correction".into(),
        json!({
            "applied": !t_exact.is_zero(),
            "attempts": attempts,
            "t": round_up(&t_exact)?,
            "y_nu_raw": y_nu,
            "y_nu_corrected": y_nu_new,
            "objective_increase": json_up(&(&c_nu * &t_exact))?,
        }),
    );
    let cert = CertifiedObjective::proven(&raw + &c_nu * &t_exact);
    if *cert.exact() < raw {
        return Err(CertError::Verification(
            "certified objective below raw objective".into(),
        ));
    }
    rep.insert("certified_objective".into(), json_up(cert.exact())?);
    // Row nu is the normalization of the instance, so no trace bound enters.
    rep.insert(
        "r_dependence".into(),
        r_dependence(Some(RowNuRole::Constraint), &(&c_nu * rat(y_nu_new)?), None)?,
    );
    let phys: BigRational = &spec.dense.scale * cert.exact() + &spec.dense.offset;
    let dirn = spec.dense.direction();
    let phys_json = match dirn {
        Direction::Upper => json_up(&phys)?,
        Direction::Lower => json_down(&phys)?,
    };
    rep.insert("certified_physical_bound".into(), phys_json);
    rep.insert("physical_bound_direction".into(), json!(dirn.as_str()));
    rep.insert(
        "method".into(),
        json!(
            "sparse-ldos: field form z = (u, P, s) with L z = 0; F(y) proven positive definite on \
             null(L) from the inertia of [[F + beta (E^H L + L^H E), L^H], [L, 0]]: double-double LDL^H witness of \
             K - sigma I, at most rows(L) negative pivots, verified residual plus assembly error below sigma"
        ),
    );
    rep.insert("rigor".into(), json!(RIGOR));
    log(opts, t0, "done");
    Ok(cert)
}
