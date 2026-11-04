//! sparse-ldos mode: agreement with dense-ldos on the same physics, planted
//! bad duals cross-checked by dense-ldos, refusals and determinism.
//!
//! The instance is a small LDOS grid (34 x 34, 8 PML cells, a 4 x 4 design
//! square). The test builds the sparse spec, then the dense spec and G from
//! the same operator by sparse LU, so the two modes describe one problem.

#![allow(clippy::type_complexity)]

mod common;

use std::path::{Path, PathBuf};

use assertables::{assert_contains, assert_ge, assert_starts_with};
use certify::certify::Outcome;
use certify::dense_certify::{DenseOptions, certify_dense};
use certify::sparse_certify::{SparseOptions, certify_sparse};
use certify::sparse_input::{helmholtz, parse_sparse_spec};
use faer::c64;
use faer::linalg::solvers::Solve;
use faer::sparse::{SparseColMat, Triplet};
use serde_json::Value;

use common::{Lcg, scratch_dir, sha256_hex, y_text};

const NX: usize = 34;
const NY: usize = 34;
const NPML: usize = 8;
const H: f64 = 0.025;
const X0: usize = 17;
const Y0: usize = 15;
const LX: usize = 4;
const LY: usize = 4;
const SRC: (usize, usize) = (13, 17);

fn profile(n: usize, half: bool) -> Vec<(f64, f64)> {
    let omega = 2.0 * std::f64::consts::PI;
    let smax = -(3.0 + 1.0) * (1e-8f64).ln() / (2.0 * NPML as f64 * H);
    (0..n)
        .map(|i| {
            let pos = i as f64 + if half { 0.5 } else { 0.0 };
            let depth = ((NPML as f64 - pos).max(0.0) + (pos - (n - 1 - NPML) as f64).max(0.0))
                / NPML as f64;
            let d = depth.clamp(0.0, 1.0);
            // 1 / (1 + i a) = (1 - i a) / (1 + a^2)
            let a = smax * d * d * d / omega;
            (1.0 / (1.0 + a * a), -a / (1.0 + a * a))
        })
        .collect()
}

fn carr(v: &[(f64, f64)]) -> String {
    let re: Vec<String> = v.iter().map(|x| format!("{:?}", x.0)).collect();
    let im: Vec<String> = v.iter().map(|x| format!("{:?}", x.1)).collect();
    format!("{{\"re\":[{}],\"im\":[{}]}}", re.join(","), im.join(","))
}

struct Inst {
    dir: PathBuf,
    n_px: usize,
}

impl Inst {
    fn sparse(&self) -> PathBuf {
        self.dir.join("sparse.json")
    }
    fn dense(&self) -> PathBuf {
        self.dir.join("dense.json")
    }
    fn g(&self) -> PathBuf {
        self.dir.join("G.bin")
    }
}

/// Writes the sparse spec, then G, E_inc, g_src and rho_vac from the same
/// operator, and the dense spec.
fn build(chi_im: f64, kappa: f64) -> Inst {
    let dir = scratch_dir("sparse");
    let omega = 2.0 * std::f64::consts::PI;
    let w2 = omega * omega;
    let inv_h2 = 1.0 / (H * H);
    let n_px = LX * LY;
    // Grid part of the spec first, to build M with the certifier's own reader.
    let grid = format!(
        "\"grid\":{{\"nx\":{NX},\"ny\":{NY},\"inv_h2\":{inv_h2:?},\"omega_sq\":{w2:?},\
\"inv_s_x_int\":{},\"inv_s_x_half\":{},\"inv_s_y_int\":{},\"inv_s_y_half\":{}}},\
\"design\":{{\"x0\":{X0},\"y0\":{Y0},\"lx\":{LX},\"ly\":{LY}}},\"source\":{{\"ix\":{},\"iy\":{}}}",
        carr(&profile(NX, false)),
        carr(&profile(NX, true)),
        carr(&profile(NY, false)),
        carr(&profile(NY, true)),
        SRC.0,
        SRC.1
    );
    let zeros = carr(&vec![(0.0, 0.0); n_px]);
    let probe = format!(
        "{{\"format\":\"sparse-ldos-v1\",{grid},\"chi\":{{\"re\":5,\"im\":{chi_im:?}}},\
\"incident_field\":{zeros},\"rho_vac\":1,\"normalization\":{{\"w_re\":0,\"w_im\":1,\"kappa\":{kappa:?}}},\
\"sense\":{{\"scale\":1,\"offset\":1}}}}"
    );
    let spec = parse_sparse_spec(probe.as_bytes()).expect("probe spec");
    let rows = helmholtz(&spec).expect("operator");
    let ng = NX * NY;
    let mut trip = Vec::new();
    for (r, row) in rows.iter().enumerate() {
        for &(c, re, im) in row {
            trip.push(Triplet::new(r, c, c64::new(re, im)));
        }
    }
    let m = SparseColMat::<usize, c64>::try_new_from_triplets(ng, ng, &trip).expect("M");
    let lu = m.sp_lu().expect("LU");
    let pix: Vec<usize> = (0..n_px).map(|k| spec.pix(k)).collect();
    let src = SRC.0 * NY + SRC.1;
    let solve = |idx: usize, v: c64| -> Vec<c64> {
        let mut rhs = faer::Mat::<c64>::zeros(ng, 1);
        rhs[(idx, 0)] = v;
        let x = lu.solve(&rhs);
        (0..ng).map(|i| x[(i, 0)]).collect()
    };
    let mut g = vec![c64::new(0.0, 0.0); n_px * n_px];
    let mut gsrc = vec![(0.0, 0.0); n_px];
    for c in 0..n_px {
        let x = solve(pix[c], c64::new(1.0, 0.0));
        for r in 0..n_px {
            g[r * n_px + c] = x[pix[r]] * w2;
        }
        let v = x[src] * w2;
        gsrc[c] = (v.re, v.im);
    }
    let e = solve(src, c64::new(0.0, omega * inv_h2));
    let emax = pix.iter().map(|&p| e[p].norm()).fold(0.0f64, f64::max);
    let scale = 1.0 / emax;
    let ei: Vec<(f64, f64)> = pix
        .iter()
        .map(|&p| (e[p].re * scale, e[p].im * scale))
        .collect();
    let rho = -0.5 * e[src].re;
    assert_ge!(rho, 0.0);
    let tail = format!(
        "\"chi\":{{\"re\":5,\"im\":{chi_im:?}}},\"incident_field\":{},\"rho_vac\":{rho:?},\
\"normalization\":{{\"w_re\":0,\"w_im\":1,\"kappa\":{kappa:?}}},\"sense\":{{\"scale\":{scale:?},\"offset\":1}}",
        carr(&ei)
    );
    std::fs::write(
        dir.join("sparse.json"),
        format!("{{\"format\":\"sparse-ldos-v1\",{grid},{tail}}}"),
    )
    .expect("sparse spec");
    let mut gb = Vec::with_capacity(16 * n_px * n_px);
    for z in &g {
        gb.extend_from_slice(&z.re.to_le_bytes());
        gb.extend_from_slice(&z.im.to_le_bytes());
    }
    std::fs::write(dir.join("G.bin"), &gb).expect("G");
    std::fs::write(
        dir.join("dense.json"),
        format!(
            "{{\"format\":\"dense-ldos-v1\",\"n_px\":{n_px},\"g_sha256\":\"{}\",{tail},\"source_coupling\":{}}}",
            sha256_hex(&gb),
            carr(&gsrc)
        ),
    )
    .expect("dense spec");
    Inst { dir, n_px }
}

fn write_y(inst: &Inst, y: &[f64]) -> PathBuf {
    let p = inst
        .dir
        .join(format!("y-{}.txt", &sha256_hex(y_text(y).as_bytes())[..16]));
    std::fs::write(&p, y_text(y)).expect("y");
    p
}

fn sparse(inst: &Inst, y: &[f64], threads: usize) -> Outcome {
    let opts = SparseOptions {
        threads,
        ..SparseOptions::default()
    };
    certify_sparse(&inst.sparse(), &write_y(inst, y), &opts)
}

fn dense(inst: &Inst, y: &[f64]) -> Outcome {
    let opts = DenseOptions {
        threads: 1,
        verbose: false,
        ..DenseOptions::default()
    };
    certify_dense(&inst.dense(), &inst.g(), &write_y(inst, y), &opts)
}

fn applied(o: &Outcome) -> bool {
    o.json["correction"]["applied"] == Value::Bool(true)
}

fn y_corrected(o: &Outcome, y: &[f64]) -> Vec<f64> {
    let mut v = y.to_vec();
    let n = v.len();
    v[n - 1] = o.json["correction"]["y_nu_corrected"]
        .as_f64()
        .expect("y_nu");
    v
}

/// A strictly feasible dual: small pixel multipliers and the smallest
/// power-of-two y_m that dense-ldos certifies with no correction.
fn strict_dual(inst: &Inst, seed: u64) -> Vec<f64> {
    let mut rng = Lcg(seed);
    let m = 2 * inst.n_px + 1;
    let mut y: Vec<f64> = (0..m).map(|_| (rng.next_f64() - 0.5) * 1e-3).collect();
    y[m - 1] = 1.0 / 1024.0;
    for _ in 0..40 {
        let o = dense(inst, &y);
        if o.status() == "certified" && !applied(&o) {
            return y;
        }
        y[m - 1] *= 2.0;
    }
    panic!("no strictly feasible y_m found");
}

#[test]
fn sparse_matches_dense_on_strict_duals() {
    let inst = build(0.01, 1100.0);
    for seed in [1, 2, 3] {
        let y = strict_dual(&inst, seed);
        let d = dense(&inst, &y);
        let s = sparse(&inst, &y, 1);
        assert_eq!(s.status(), "certified", "seed {seed}: {}", s.status());
        assert!(!applied(&s), "seed {seed}: sparse applied a correction");
        assert_eq!(s.json["certified_objective"], d.json["certified_objective"]);
        assert_eq!(
            s.json["certified_physical_bound"],
            d.json["certified_physical_bound"]
        );
        assert_eq!(s.json["r_dependence"]["r_free"], Value::Bool(true));
    }
}

/// Planted bad duals: y_m far below the feasible range, and random
/// perturbations at scales 1e-15 to 1. A sparse certificate at y' must be
/// one that dense-ldos proves directly (no correction) at the same y', and
/// a dual that dense-ldos estimates to be infeasible must not certify
/// unchanged.
#[test]
fn planted_bad_duals_are_rejected_or_corrected_soundly() {
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 7);
    let m = y0.len();
    let mut cases: Vec<Vec<f64>> = Vec::new();
    for f in [0.5, 0.1, 1e-3, 0.0, -1.0] {
        let mut y = y0.clone();
        y[m - 1] *= f;
        cases.push(y);
    }
    let mut rng = Lcg(11);
    for k in 0..24 {
        let s = 10f64.powi(-(k % 16));
        cases.push(y0.iter().map(|v| v + (rng.next_f64() - 0.5) * s).collect());
    }
    cases.push(y0.iter().map(|v| -v).collect());
    let mut certified = 0;
    let mut infeasible_seen = 0;
    let mut corrected = 0;
    for (c, y) in cases.iter().enumerate() {
        let d0 = dense(&inst, y);
        let infeasible = d0.json["lambda_min_estimate"]
            .as_f64()
            .is_some_and(|e| e < -1e-6);
        infeasible_seen += usize::from(infeasible);
        let s = sparse(&inst, y, 1);
        if s.status() != "certified" {
            assert_starts_with!(s.status(), "refused: ", "case {c}");
            continue;
        }
        certified += 1;
        corrected += usize::from(applied(&s));
        if infeasible {
            assert!(applied(&s), "case {c}: infeasible dual certified unchanged");
        }
        let yc = y_corrected(&s, y);
        let d = dense(&inst, &yc);
        assert_eq!(d.status(), "certified", "case {c}");
        assert!(
            !applied(&d),
            "case {c}: dense-ldos needs a correction at the sparse y'"
        );
        assert_eq!(s.json["certified_objective"], d.json["certified_objective"]);
    }
    eprintln!(
        "planted: {} cases, {certified} certified, {corrected} corrected, {infeasible_seen} infeasible",
        cases.len()
    );
    assert_ge!(certified, 10);
    assert_ge!(infeasible_seen, 5);
    assert_ge!(corrected, 5);
}

#[test]
fn deterministic_across_threads() {
    let inst = build(0.01, 1100.0);
    let y = strict_dual(&inst, 5);
    let a = certify::to_canonical_json(&sparse(&inst, &y, 1).json);
    let b = certify::to_canonical_json(&sparse(&inst, &y, 3).json);
    let c = certify::to_canonical_json(&sparse(&inst, &y, 1).json);
    assert_eq!(a, b);
    assert_eq!(a, c);
}

fn edit_spec(inst: &Inst, f: impl Fn(&mut Value)) -> PathBuf {
    let mut v: Value =
        serde_json::from_slice(&std::fs::read(inst.sparse()).expect("read")).expect("json");
    f(&mut v);
    let p = inst.dir.join(format!("edit-{}.json", rand_tag(&v)));
    std::fs::write(&p, v.to_string()).expect("write");
    p
}

fn rand_tag(v: &Value) -> String {
    sha256_hex(v.to_string().as_bytes())[..12].to_owned()
}

fn run_spec(spec: &Path, y: &Path) -> Outcome {
    certify_sparse(spec, y, &SparseOptions::default())
}

#[test]
fn refusals() {
    let inst = build(0.01, 1100.0);
    let y = strict_dual(&inst, 1);
    let yp = write_y(&inst, &y);
    let short = write_y(&inst, &y[..y.len() - 1]);
    let o = run_spec(&inst.sparse(), &short);
    assert_contains!(o.status(), "dual vector has");
    let nan = inst.dir.join("nan.txt");
    std::fs::write(&nan, y_text(&y).replacen("\n", "\nnan\n", 1)).expect("nan");
    assert_starts_with!(run_spec(&inst.sparse(), &nan).status(), "refused: ");
    let cases: Vec<(Box<dyn Fn(&mut Value)>, &str)> = vec![
        (Box::new(|v| v["format"] = "dense-ldos-v1".into()), "format"),
        (
            Box::new(|v| v["design"]["x0"] = 32.into()),
            "inside the grid",
        ),
        (
            Box::new(|v| {
                v["source"]["ix"] = 18.into();
                v["source"]["iy"] = 16.into();
            }),
            "inside the design square",
        ),
        (Box::new(|v| v["rho_vac"] = 1.7e308.into()), "4 rho_vac"),
        (
            Box::new(|v| v["rho_vac"] = 0.into()),
            "rho_vac must be positive",
        ),
        (
            Box::new(|v| {
                v["grid"]["inv_s_x_half"]["re"]
                    .as_array_mut()
                    .expect("array")
                    .pop();
            }),
            "inv_s_x_half.re has 33 entries",
        ),
        (
            Box::new(|v| {
                v["incident_field"]["im"]
                    .as_array_mut()
                    .expect("array")
                    .pop();
            }),
            "incident_field.im has",
        ),
        (
            Box::new(|v| v["identity_direction_index"] = 3.into()),
            "identity_direction_index",
        ),
        (Box::new(|v| v["grid"]["inv_h2"] = 1e308.into()), "overflow"),
    ];
    for (f, needle) in cases {
        let p = edit_spec(&inst, f);
        let o = run_spec(&p, &yp);
        assert_contains!(o.status(), needle);
    }
}

/// The 0.5 lambda G4 Green's function from instances/dense against the
/// field form's operator, column by column; and the conformance run.
/// Needs the repository's instance and run files.
#[test]
#[ignore]
fn real_l0p5_operator_matches_dense_g() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let spec_p = root.join("runs/20261102T200000Z-desktop-sparse-cert/specs/L0p5-imchi2.json");
    let spec = parse_sparse_spec(&std::fs::read(&spec_p).expect("spec")).expect("parse");
    let rows = helmholtz(&spec).expect("op");
    let ng = spec.n_grid();
    let mut trip = Vec::new();
    for (r, row) in rows.iter().enumerate() {
        for &(c, re, im) in row {
            trip.push(Triplet::new(r, c, c64::new(re, im)));
        }
    }
    let m = SparseColMat::<usize, c64>::try_new_from_triplets(ng, ng, &trip).expect("M");
    let lu = m.sp_lu().expect("LU");
    let gb = std::fs::read(root.join("instances/dense/g4-ldos-L0p5-imchi4.G.c128")).expect("G");
    let n = spec.n_px();
    let mut worst = 0.0f64;
    for c in [0, n / 2, n - 1] {
        let mut rhs = faer::Mat::<c64>::zeros(ng, 1);
        rhs[(spec.pix(c), 0)] = c64::new(1.0, 0.0);
        let x = lu.solve(&rhs);
        let mut num = 0.0f64;
        let mut den = 0.0f64;
        for r in 0..n {
            let k = 16 * (r * n + c);
            let re = f64::from_le_bytes(gb[k..k + 8].try_into().expect("8"));
            let im = f64::from_le_bytes(gb[k + 8..k + 16].try_into().expect("8"));
            let mine = x[(spec.pix(r), 0)] * spec.omega_sq;
            num = num.max((mine - c64::new(re, im)).norm());
            den = den.max(c64::new(re, im).norm());
        }
        worst = worst.max(num / den);
    }
    assert!(worst < 1e-13, "G column mismatch {worst:e}");
}

/// dense-ldos's eigenvalue estimate of the G-form matrix at y with y_m = t
/// (faer eigvalsh at this size; an oracle, not a proof).
fn lambda_est(inst: &Inst, y: &[f64], t: f64) -> f64 {
    let mut v = y.to_vec();
    let m = v.len();
    v[m - 1] = t;
    dense(inst, &v).json["lambda_min_estimate"]
        .as_f64()
        .expect("estimate")
}

/// Duals on both sides of the feasibility threshold in y_m, found by
/// bisection on dense-ldos's eigenvalue estimate. Every dual estimated
/// infeasible by more than the estimate's tolerance must not certify
/// unchanged; duals feasible by a clear margin must certify unchanged; at
/// the threshold itself (near-singular F on null(L)) any unchanged
/// certificate must sit where the estimate is not clearly negative.
#[test]
fn threshold_duals_just_inside_and_outside() {
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 7);
    let m = y0.len();
    let (mut lo, mut hi) = (y0[m - 1] / 1024.0, y0[m - 1]);
    assert!(
        lambda_est(&inst, &y0, lo) < 0.0,
        "start below the threshold"
    );
    assert!(
        lambda_est(&inst, &y0, hi) > 0.0,
        "start above the threshold"
    );
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) {
            break;
        }
        if lambda_est(&inst, &y0, mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let t_star = hi;
    // The estimate's own error: the spread of the estimate across one ulp
    // step of y_m, padded.
    let scale = lambda_est(&inst, &y0, y0[m - 1]).abs();
    let tol = 1e-12 * scale.max(1.0);
    let mut inside_ok = 0;
    for k in 2..=13 {
        let rel = 10f64.powi(-k);
        for (side, t) in [
            ("outside", t_star * (1.0 - rel)),
            ("inside", t_star * (1.0 + rel)),
        ] {
            let mut y = y0.clone();
            y[m - 1] = t;
            let est = lambda_est(&inst, &y0, t);
            let s = sparse(&inst, &y, 2);
            let unchanged = s.status() == "certified" && !applied(&s);
            eprintln!(
                "{side} rel {rel:.0e}: estimate {est:.3e}, status {}, corrected {}, shift {}, error {}",
                s.status(),
                applied(&s),
                s.json["shift"],
                s.json["proof_error_bound"]
            );
            if est < -tol {
                assert!(
                    !unchanged,
                    "{side} rel {rel:e}: infeasible dual certified unchanged"
                );
            }
            if unchanged {
                assert!(
                    est >= -tol,
                    "{side} rel {rel:e}: certified where the estimate is {est:e}"
                );
            }
            if s.status() == "certified" && applied(&s) {
                let yc = y_corrected(&s, &y);
                let ec = lambda_est(&inst, &y0, yc[m - 1]);
                assert!(
                    ec >= -tol,
                    "{side} rel {rel:e}: corrected y' has estimate {ec:e}"
                );
            }
            if side == "inside" && est > 1e-6 * scale {
                assert!(
                    unchanged,
                    "inside rel {rel:e}: feasible by {est:e} but not certified unchanged"
                );
                inside_ok += 1;
            }
        }
    }
    for t in [t_star, lo] {
        let mut y = y0.clone();
        y[m - 1] = t;
        let s = sparse(&inst, &y, 2);
        let est = lambda_est(&inst, &y0, t);
        if s.status() == "certified" && !applied(&s) {
            assert!(
                est >= -tol,
                "threshold dual certified unchanged at estimate {est:e}"
            );
        }
    }
    assert_ge!(inside_ok, 3);
}

/// The double-double witness against a matrix it does not factor: the
/// residual bound must see a diagonal change of delta.
#[test]
fn dd_residual_sees_a_shifted_matrix() {
    use certify::dense_assemble::Coefs;
    use certify::sparse_bound::{
        Factorizer, HermCsc, Layout, assemble, equilibrate, residual_bound_dd, shifted,
    };
    let inst = build(0.01, 1100.0);
    let y = strict_dual(&inst, 3);
    let spec = parse_sparse_spec(&std::fs::read(inst.sparse()).expect("spec")).expect("parse");
    let mrows = helmholtz(&spec).expect("operator");
    let mut coef = vec![-1.0];
    coef.extend_from_slice(&y);
    let co = Coefs::new(&spec.dense, &coef).expect("coefs");
    let mut sad = assemble(&spec, &mrows, &co, 0.0625).expect("assemble");
    equilibrate(&mut sad).expect("equilibrate");
    let lay = Layout {
        ng: sad.ng,
        nd: sad.nd,
    };
    let fz1 = Factorizer::new(&sad.k, &lay, &sad.pix_of, 1).expect("symbolic");
    let fz4 = Factorizer::new(&sad.k, &lay, &sad.pix_of, 4).expect("symbolic");
    let sigma = sad.scale * (2.0f64).powi(-30);
    let (val, _) = shifted(&sad.k, sigma).expect("shift");
    let w = fz1.factor_dd(&val).expect("dd");
    let w4 = fz4.factor_dd(&val).expect("dd");
    assert_eq!(w.d, w4.d, "dd pivots depend on the thread count");
    assert_eq!(w.d_lo, w4.d_lo);
    assert_eq!(w.x.val, w4.x.val);
    assert_eq!(w.x_lo, w4.x_lo);
    let h = |v: Vec<c64>| HermCsc {
        n: sad.k.n,
        col_ptr: sad.k.col_ptr.clone(),
        row: sad.k.row.clone(),
        val: v,
    };
    let r0 = residual_bound_dd(&h(val.clone()), &w, 2).expect("residual");
    for delta in [1e-13, 1e-10, 1e-6] {
        let (v2, _) = shifted(&sad.k, sigma + delta * sad.scale).expect("shift");
        let r = residual_bound_dd(&h(v2), &w, 2).expect("residual");
        eprintln!("delta {delta:e}: residual {r:e} (unshifted {r0:e})");
        assert!(
            r >= 0.99 * delta * sad.scale,
            "delta {delta:e}: residual {r:e} misses the shift"
        );
    }
}

#[test]
fn badly_scaled_and_extreme_duals_are_refused_or_sound() {
    // Every sparse certificate must carry a y' that dense-ldos certifies with
    // no correction and the same objective; a dual that dense-ldos sees as
    // infeasible must be corrected.
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 5);
    let m = y0.len();
    let mut cases: Vec<Vec<f64>> = Vec::new();
    for k in [-60, -20, 20, 60] {
        cases.push(y0.iter().map(|v| v * 2f64.powi(k)).collect());
        let mut y = y0.clone();
        y[m - 1] *= 2f64.powi(k);
        cases.push(y);
    }
    for (pos, v) in [
        (0usize, 1e200),
        (3, -1e200),
        (1, -1e3),
        (m - 2, 1e3),
        (2, 5e-324),
    ] {
        let mut y = y0.clone();
        y[pos] = v;
        cases.push(y);
    }
    cases.push(y0.iter().map(|v| v * 5e-324).collect());
    let (mut corrected, mut refused) = (0, 0);
    let mut certified = 0;
    for (c, y) in cases.iter().enumerate() {
        let s = sparse(&inst, y, 2);
        if s.status() != "certified" {
            assert_starts_with!(s.status(), "refused: ", "case {c}");
            refused += 1;
            continue;
        }
        certified += 1;
        corrected += usize::from(applied(&s));
        let d0 = dense(&inst, y);
        if d0.json["lambda_min_estimate"]
            .as_f64()
            .is_some_and(|e| e < -1e-6)
        {
            assert!(applied(&s), "case {c}: infeasible dual certified unchanged");
        }
        let yc = y_corrected(&s, y);
        let d = dense(&inst, &yc);
        assert_eq!(d.status(), "certified", "case {c}");
        assert!(
            !applied(&d),
            "case {c}: dense-ldos needs a correction at y'"
        );
        assert_eq!(
            s.json["certified_objective"], d.json["certified_objective"],
            "case {c}"
        );
    }
    eprintln!(
        "extreme duals: {} cases, {certified} certified, {corrected} corrected, {refused} refused",
        cases.len()
    );
    assert_ge!(certified, 6);
    for bad in ["inf", "-inf"] {
        let p = inst.dir.join(format!("{bad}.txt"));
        std::fs::write(&p, y_text(&y0).replacen("\n", &format!("\n{bad}\n"), 1)).expect("y");
        assert_starts_with!(run_spec(&inst.sparse(), &p).status(), "refused: ");
    }
}

/// An infeasible dual ends the shift search at the double-double count of
/// the smallest shift, before any beta sweep; the correction then certifies
/// a y' that dense-ldos proves directly. A strict dual never reports it.
#[test]
fn inertia_excess_ends_the_shift_search() {
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 7);
    let s0 = sparse(&inst, &y0, 1);
    assert_eq!(s0.status(), "certified");
    assert!(s0.json["proof"].get("inertia_excess").is_none());
    let mut y = y0.clone();
    let m = y.len();
    y[m - 1] *= 0.5;
    let s = sparse(&inst, &y, 1);
    assert_eq!(s.status(), "certified", "{}", s.status());
    assert!(applied(&s));
    let ex = &s.json["proof"]["inertia_excess"];
    let n = ex["negative_pivots"]
        .as_u64()
        .expect("inertia_excess recorded");
    assert_eq!(ex["beta"], Value::from(0.0625));
    assert_eq!(s.json["proof"]["shifts"], Value::Array(vec![]));
    assert!(s.json["corrected_proof"].get("inertia_excess").is_none());
    let d = dense(&inst, &y_corrected(&s, &y));
    assert_eq!(d.status(), "certified");
    assert!(!applied(&d));
    assert_eq!(s.json["certified_objective"], d.json["certified_objective"]);
    eprintln!("excess: {n} negative pivots at the smallest shift");
}

/// The double-double shift search picks a shift whose double-double count
/// passes, within a factor 2 of a larger one that fails, and a proof at it
/// succeeds. The duals are scaled in y_m to just inside the feasibility
/// threshold, so the search bisects. On this small instance binary64 and
/// double-double counts agree, so the binary64 search lands within a factor
/// 4 of it.
#[test]
fn double_double_shift_search_matches_the_binary64_one() {
    use certify::dense_assemble::Coefs;
    use certify::sparse_bound::{
        Factorizer, Layout, Saddle, assemble, attempt, equilibrate, negatives_dd,
    };
    use certify::sparse_certify::{shift_b64, shift_dd};
    let inst = build(0.01, 1100.0);
    let spec = parse_sparse_spec(&std::fs::read(inst.sparse()).expect("spec")).expect("parse");
    let mrows = helmholtz(&spec).expect("operator");
    let saddle = |y: &[f64], f: f64| -> (Saddle, Factorizer) {
        let mut coef = vec![-1.0];
        coef.extend_from_slice(y);
        let last = coef.len() - 1;
        coef[last] *= f;
        let co = Coefs::new(&spec.dense, &coef).expect("coefs");
        let mut sad = assemble(&spec, &mrows, &co, 0.0625).expect("assemble");
        equilibrate(&mut sad).expect("equilibrate");
        let lay = Layout {
            ng: sad.ng,
            nd: sad.nd,
        };
        let fz = Factorizer::new(&sad.k, &lay, &sad.pix_of, 1).expect("symbolic");
        (sad, fz)
    };
    let sigma_min = |sad: &Saddle| sad.scale * (2.0f64).powi(-52);
    let passes = |sad: &Saddle, fz: &Factorizer, s: f64| {
        negatives_dd(sad, fz, s)
            .expect("dd")
            .is_some_and(|n| n <= sad.m_c)
    };
    for seed in [3, 5] {
        let y = strict_dual(&inst, seed);
        // f = 1 passes and f = 0.25 does not; bisect y_m toward the threshold.
        let (mut lo, mut hi) = (0.25f64, 1.0f64);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let (sad, fz) = saddle(&y, mid);
            if passes(&sad, &fz, sigma_min(&sad)) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        // Step back inside until the chosen shift is well above the proof
        // error and below the largest grid shift.
        let mut found = None;
        for k in (2..=9).rev() {
            let f = hi * (1.0 + 10f64.powi(-k));
            let (sad, fz) = saddle(&y, f);
            let sd = shift_dd(&sad, &fz, sigma_min(&sad))
                .expect("dd search")
                .expect("a shift");
            if sd > 1e4 * sigma_min(&sad) && sd < sad.scale * (2.0f64).powi(-20) {
                found = Some((f, sad, fz, sd));
                break;
            }
        }
        let (hi, sad, fz, sd) = found.expect("no dual with a bisected shift");
        let sb = shift_b64(&sad, &fz).expect("b64 search").expect("a shift");
        assert!(passes(&sad, &fz, sd), "seed {seed}: chosen shift fails");
        assert!(
            !passes(&sad, &fz, 2.0 * sd),
            "seed {seed}: {sd:e} not within 2x"
        );
        assert!(
            sb / sd < 4.0 && sd / sb < 4.0,
            "seed {seed}: dd {sd:e}, b64 {sb:e}"
        );
        let a = attempt(&sad, &fz, sd, true)
            .expect("attempt")
            .expect("factors");
        eprintln!(
            "seed {seed}, y_m x {hi}: dd {sd:e}, b64 {sb:e}, error {:e}, proven {}",
            a.total_err, a.proven
        );
        assert!(a.proven, "seed {seed}: no proof at {sd:e}");
    }
}

/// The assembled, equilibrated saddle matrix at congruence weight `beta`
/// with y_m set to `ym`, and its factorizer. None when equilibration
/// refuses the matrix.
fn saddle_at(
    inst: &Inst,
    y: &[f64],
    ym: f64,
    beta: f64,
) -> Option<(
    certify::sparse_bound::Saddle,
    certify::sparse_bound::Factorizer,
)> {
    use certify::dense_assemble::Coefs;
    use certify::sparse_bound::{Factorizer, Layout, assemble, equilibrate};
    let spec = parse_sparse_spec(&std::fs::read(inst.sparse()).expect("spec")).expect("parse");
    let mrows = helmholtz(&spec).expect("operator");
    let mut coef = vec![-1.0];
    coef.extend_from_slice(y);
    let last = coef.len() - 1;
    coef[last] = ym;
    let co = Coefs::new(&spec.dense, &coef).expect("coefs");
    let mut sad = assemble(&spec, &mrows, &co, beta).expect("assemble");
    equilibrate(&mut sad).ok()?;
    let lay = Layout {
        ng: sad.ng,
        nd: sad.nd,
    };
    let fz = Factorizer::new(&sad.k, &lay, &sad.pix_of, 2).expect("symbolic");
    Some((sad, fz))
}

/// Eigenvalues of the assembled K~, ascending, by dense eigvalsh: an
/// oracle independent of both factorizations, accurate to about n u ||K~||.
fn saddle_eigenvalues(sad: &certify::sparse_bound::Saddle) -> Vec<f64> {
    let n = sad.k.n;
    let mut a = faer::Mat::<c64>::zeros(n, n);
    for c in 0..n {
        for q in sad.k.col_ptr[c]..sad.k.col_ptr[c + 1] {
            let r = sad.k.row[q];
            let v = sad.k.val[q];
            a[(r, c)] = v;
            a[(c, r)] = v.conj();
        }
    }
    let mut ev = a
        .self_adjoint_eigenvalues(faer::Side::Lower)
        .expect("eigvalsh");
    ev.sort_by(f64::total_cmp);
    ev
}

/// y_m at the feasibility threshold of y0, by bisection on dense-ldos's
/// eigenvalue estimate.
fn threshold_ym(inst: &Inst, y0: &[f64]) -> f64 {
    let m = y0.len();
    let (mut lo, mut hi) = (y0[m - 1] / 1024.0, y0[m - 1]);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) {
            break;
        }
        if lambda_est(inst, y0, mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    hi
}

const ALL_BETAS: [f64; 5] = [0.0625, 0.25, 0.015625, 1.0, 0.00390625];

/// The trust boundary, independent of how the shift search chooses: for
/// duals whose K~ has more than rows(L) clearly negative eigenvalues (dense
/// eigvalsh), no congruence weight and no shift, from far below the
/// smallest grid shift to far above the largest, gives a proven attempt.
/// For a strict dual, every proven attempt is above the assembly error, so
/// skipping shifts at or below it never skips a proof.
#[test]
fn no_shift_or_beta_proves_an_infeasible_dual() {
    use certify::sparse_bound::attempt;
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 7);
    let m = y0.len();
    let t_star = threshold_ym(&inst, &y0);
    let mut infeasible = 0;
    let mut disagree = 0;
    for rel in [0.5, 1e-3, 1e-7] {
        let ym = t_star * (1.0 - rel);
        for beta in ALL_BETAS {
            let (sad, fz) = saddle_at(&inst, &y0, ym, beta).expect("equilibrated");
            let ev = saddle_eigenvalues(&sad);
            let tol = 1e-11 * sad.scale;
            if ev[sad.m_c] >= -tol {
                eprintln!(
                    "rel {rel:e}, beta {beta}: extra eigenvalue {:e} not clear",
                    ev[sad.m_c]
                );
                continue;
            }
            infeasible += 1;
            let sigma_min = sad.scale * (2.0f64).powi(-52);
            let mut shifts: Vec<f64> = (4..=64)
                .step_by(2)
                .map(|e| sad.scale * (2.0f64).powi(-e))
                .collect();
            shifts.extend([
                sigma_min,
                sigma_min / 16.0,
                sad.err_norm,
                sad.err_norm * (1.0 + 1e-6),
                -ev[sad.m_c],
                -ev[sad.m_c] * 0.999,
                -ev[sad.m_c] * 1.001,
            ]);
            for s in shifts {
                let dd = attempt(&sad, &fz, s, true).expect("attempt");
                let b64 = attempt(&sad, &fz, s, false).expect("attempt");
                if let (Some(d), Some(b)) = (&dd, &b64)
                    && (d.negatives <= sad.m_c) != (b.negatives <= sad.m_c)
                {
                    disagree += 1;
                }
                assert!(
                    !dd.as_ref().is_some_and(|a| a.proven),
                    "rel {rel:e}, beta {beta}: proven at sigma {s:e} with extra eigenvalue {:e}",
                    ev[sad.m_c]
                );
            }
        }
    }
    eprintln!(
        "infeasible (rel, beta) pairs: {infeasible}; binary64 and dd count disagreements: {disagree}"
    );
    assert_ge!(infeasible, 12);
    for seed in [1, 3, 5] {
        let y = strict_dual(&inst, seed);
        for beta in ALL_BETAS {
            let (sad, fz) = saddle_at(&inst, &y, y[m - 1], beta).expect("equilibrated");
            let mut proven = 0;
            for e in (4..=64).step_by(2) {
                let s = sad.scale * (2.0f64).powi(-e);
                if let Some(a) = attempt(&sad, &fz, s, true).expect("attempt")
                    && a.proven
                {
                    proven += 1;
                    assert!(
                        s > sad.err_norm,
                        "seed {seed}: proven at {s:e} <= assembly error"
                    );
                    assert!(a.total_err >= sad.err_norm);
                }
            }
            assert_ge!(proven, 1);
        }
    }
}

/// The early stop: the double-double count at the smallest grid shift
/// equals dense eigvalsh's count of eigenvalues of K~ below that shift,
/// whenever no eigenvalue sits within eigvalsh's tolerance of it. So the
/// stop fires on duals with a clear extra negative eigenvalue and never on
/// duals that are clearly feasible at that beta. The assembly error exceeds
/// the smallest shift, so an extra eigenvalue in [0, sigma_min) could not
/// be proven at that beta either.
#[test]
fn early_stop_count_matches_dense_inertia() {
    use certify::sparse_bound::negatives_dd;
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 7);
    let m = y0.len();
    let t_star = threshold_ym(&inst, &y0);
    let (mut stops, mut passes) = (0, 0);
    let mut yms: Vec<f64> = vec![y0[m - 1], 0.5 * y0[m - 1], 0.0, -y0[m - 1]];
    for k in [1, 4, 8] {
        yms.push(t_star * (1.0 - 10f64.powi(-k)));
        yms.push(t_star * (1.0 + 10f64.powi(-k)));
    }
    for ym in yms {
        for beta in [0.0625, 1.0] {
            let Some((sad, fz)) = saddle_at(&inst, &y0, ym, beta) else {
                eprintln!("y_m {ym:e}, beta {beta}: equilibration refused");
                continue;
            };
            let sigma_min = sad.scale * (2.0f64).powi(-52);
            assert!(
                sad.err_norm > sigma_min,
                "assembly error {:e} below the smallest shift {sigma_min:e}",
                sad.err_norm
            );
            let ev = saddle_eigenvalues(&sad);
            let tol = 1e-11 * sad.scale;
            if ev.iter().any(|&x| (x - sigma_min).abs() < tol) {
                eprintln!(
                    "y_m {ym:e}, beta {beta}: eigenvalue within {tol:e} of sigma_min, skipped"
                );
                continue;
            }
            let below = ev.iter().filter(|&&x| x < sigma_min).count();
            let n = negatives_dd(&sad, &fz, sigma_min)
                .expect("dd")
                .expect("dd factors");
            assert_eq!(n, below, "y_m {ym:e}, beta {beta}");
            if n > sad.m_c {
                stops += 1;
            } else {
                passes += 1;
            }
        }
    }
    eprintln!("early stop: {stops} clear excesses, {passes} clear passes");
    assert_ge!(stops, 6);
    assert_ge!(passes, 4);
}

/// Extreme y_nu values, all infeasible, pushed through the early stop and
/// the correction: each is refused, or certified through a correction at a
/// y' that dense-ldos proves directly with the same objective.
#[test]
fn extreme_y_nu_through_the_early_stop() {
    let inst = build(0.01, 1100.0);
    let y0 = strict_dual(&inst, 5);
    let m = y0.len();
    let (mut certified, mut refused) = (0, 0);
    let t_star = threshold_ym(&inst, &y0);
    let cases = [
        t_star * 1e-3,
        t_star * 1e-9,
        t_star * (2.0f64).powi(-60),
        -t_star,
        -1e3 * t_star,
        0.0,
        -0.0,
        5e-324,
        -1e200,
    ];
    for ym in cases {
        let mut y = y0.clone();
        y[m - 1] = ym;
        let s = sparse(&inst, &y, 2);
        if s.status() != "certified" {
            assert_starts_with!(s.status(), "refused: ", "y_nu {ym:e}");
            eprintln!("y_nu {ym:e}: {}", s.status());
            refused += 1;
            continue;
        }
        certified += 1;
        assert!(applied(&s), "y_nu {ym:e}: certified unchanged");
        assert!(
            s.json["proof"].get("inertia_excess").is_some(),
            "y_nu {ym:e}: no early stop on an infeasible dual"
        );
        let yc = y_corrected(&s, &y);
        let d = dense(&inst, &yc);
        assert_eq!(d.status(), "certified", "y_nu {ym:e}");
        assert!(
            !applied(&d),
            "y_nu {ym:e}: dense-ldos needs a correction at y'"
        );
        assert_eq!(
            s.json["certified_objective"], d.json["certified_objective"],
            "y_nu {ym:e}"
        );
    }
    eprintln!("extreme y_nu: {certified} certified, {refused} refused");
    assert_ge!(certified, 3);
}
