//! Experiments for docs/ml-systems-tricks.md (ignored; run by hand).
//!
//! E1: per-attempt cost of the file mode (sequential factor + scalar
//! residual on the real embedding) against the dense mode (threaded complex
//! factor + tiled residual) at complex size n.
//!   E1_N="1000 2000 4000" E1_THREADS=16 cargo test --release --test dense_experiments e1 -- --ignored --nocapture
//!
//! E2: R = kappa / lambda_min(F_nu) at theta = 0 and the proof's slack terms on
//! the builder's dense instances (instances/dense/*.spec.json).
//!   E2_DIR=../instances/dense E2_NAMES="g4-ldos-L0p5-imchi4 ldos-L1-imchi4 ldos-L2-imchi4" \
//!   cargo test --release --test dense_experiments e2 -- --ignored --nocapture

mod synth;

use std::time::Instant;

use certify::assemble::LowerCsc;
use certify::bound::residual_bound;
use certify::dense_assemble::{Coefs, fill};
use certify::dense_bound::{Ctx, factor, lambda_min_lower, residual};
use certify::dense_input::{CVec, DenseSpec, Green, parse_spec};
use faer::{Mat, Par, Side, c64};
use num_rational::BigRational;

fn env_list(k: &str, d: &str) -> Vec<String> {
    std::env::var(k)
        .unwrap_or_else(|_| d.to_owned())
        .split_whitespace()
        .map(str::to_owned)
        .collect()
}

fn synth_spec(n_px: usize) -> (DenseSpec, Green, Vec<f64>) {
    let s = synth::build(n_px, 7, false);
    let spec = parse_spec(synth::spec_json(&s, &"0".repeat(64), None).as_bytes()).expect("spec");
    (
        spec,
        Green {
            n: n_px,
            v: s.g.clone(),
        },
        s.y.clone(),
    )
}

#[test]
#[ignore]
fn e1() {
    let threads: usize = std::env::var("E1_THREADS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(16);
    let current_max: usize = std::env::var("E1_CURRENT_MAX")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(2000);
    faer::set_global_parallelism(Par::Seq);
    eprintln!(
        "n_complex | dense factor 1t | dense factor {threads}t | dense residual 1t | dense residual {threads}t | file factor (seq, real 2n+1) | file residual (scalar, real 2n+1)"
    );
    for ns in env_list("E1_N", "1000 2000 4000") {
        let n_px: usize = ns.parse().expect("n");
        let n = n_px + 1;
        let (spec, g, mut y) = synth_spec(n_px);
        y[2 * n_px] -= 1e-9;
        let mut coef = vec![-1.0];
        coef.extend_from_slice(&y);
        let co = Coefs::new(&spec, &coef).expect("coefs");
        let mut out = Vec::new();
        for t in [1usize, threads] {
            let ctx = Ctx {
                spec: &spec,
                g: &g,
                threads: t,
                eig_max: 0,
                verbose: false,
                t0: Instant::now(),
            };
            let mut buf = vec![c64::new(0.0, 0.0); n * n];
            let s = -1e-6;
            fill(&spec, &g, &co, s, &mut buf, t).expect("fill");
            let par = if t == 1 { Par::Seq } else { Par::rayon(t) };
            let t0 = Instant::now();
            assert!(factor(&mut buf, n, par), "factor failed");
            let tf = t0.elapsed().as_secs_f64();
            let t1 = Instant::now();
            let r = residual(&ctx, &co, s, &buf).expect("residual");
            let tr = t1.elapsed().as_secs_f64();
            out.push((tf, tr, r.computed, r.rounding));
        }
        // File mode per attempt on the real embedding.
        let (mut ff, mut fr) = (f64::NAN, f64::NAN);
        if n_px <= current_max {
            let nr = 2 * n_px + 1;
            let mut buf = vec![c64::new(0.0, 0.0); n * n];
            fill(&spec, &g, &co, 0.0, &mut buf, threads).expect("fill");
            // Real embedding, ordering (Re z, Im z, s), lower triangle by column.
            let at = |r: usize, c: usize| -> f64 {
                // complex index and part of real coordinate
                let (ri, rim) = if r < n_px {
                    (r, false)
                } else if r < 2 * n_px {
                    (r - n_px, true)
                } else {
                    (n_px, false)
                };
                let (ci, cim) = if c < n_px {
                    (c, false)
                } else if c < 2 * n_px {
                    (c - n_px, true)
                } else {
                    (n_px, false)
                };
                let h = if ri >= ci {
                    buf[ci * n + ri]
                } else {
                    buf[ri * n + ci].conj()
                };
                match (rim, cim) {
                    (false, false) | (true, true) => h.re,
                    (true, false) => h.im,
                    (false, true) => -h.im,
                }
            };
            let mut col_ptr = vec![0usize];
            let mut row = Vec::new();
            let mut val = Vec::new();
            for c in 0..nr {
                for r in c..nr {
                    row.push(r);
                    val.push(at(r, c) - if r == c { -1e-6 } else { 0.0 });
                }
                col_ptr.push(row.len());
            }
            let h = LowerCsc {
                n: nr,
                col_ptr,
                row,
                val,
            };
            let mut m = Mat::<f64>::zeros(nr, nr);
            for c in 0..nr {
                for (r, v) in h.col(c) {
                    m[(r, c)] = v;
                    m[(c, r)] = v;
                }
            }
            let t0 = Instant::now();
            let llt = m.llt(Side::Lower).expect("real llt");
            ff = t0.elapsed().as_secs_f64();
            let lf = llt.L();
            let mut col_ptr = vec![0usize];
            let mut row = Vec::new();
            let mut val = Vec::new();
            for j in 0..nr {
                for i in j..nr {
                    row.push(i);
                    val.push(lf[(i, j)]);
                }
                col_ptr.push(row.len());
            }
            let l = LowerCsc {
                n: nr,
                col_ptr,
                row,
                val,
            };
            let t1 = Instant::now();
            let _ = residual_bound(&h, None, &l).expect("residual_bound");
            fr = t1.elapsed().as_secs_f64();
        }
        eprintln!(
            "{n} | {:.3} | {:.3} | {:.3} | {:.3} | {ff:.3} | {fr:.3}   (residual computed {:.2e}, rounding bound {:.2e})",
            out[0].0, out[1].0, out[0].1, out[1].1, out[1].2, out[1].3
        );
    }
}

/// Reads a builder spec (instances/dense/NAME.spec.json and its .c128 files)
/// into a DenseSpec with normalization weights (w_re, w_im) = (sin t, cos t).
fn builder_instance(dir: &str, name: &str, theta: f64, kappa: f64) -> (DenseSpec, Green) {
    let js: serde_json::Value =
        serde_json::from_slice(&std::fs::read(format!("{dir}/{name}.spec.json")).expect("spec"))
            .expect("json");
    let n_px = js["G"]["shape"][0].as_u64().expect("shape") as usize;
    let rd = |f: &str| -> Vec<f64> {
        let b = std::fs::read(format!("{dir}/{f}")).expect("c128");
        b.as_chunks::<8>()
            .0
            .iter()
            .map(|c| f64::from_le_bytes(*c))
            .collect()
    };
    let split = |v: Vec<f64>| CVec {
        re: v.iter().step_by(2).copied().collect(),
        im: v.iter().skip(1).step_by(2).copied().collect(),
    };
    let g = rd(js["G"]["file"].as_str().expect("G file"));
    assert_eq!(g.len(), 2 * n_px * n_px);
    let scale = js["scale"].as_f64().expect("scale");
    let q = |x: f64| BigRational::from_float(x).expect("finite");
    let spec = DenseSpec {
        n_px,
        g_sha256: String::new(),
        chi_re: js["chi"][0].as_f64().expect("chi"),
        chi_im: std::env::var("E2_IMCHI")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or_else(|| js["chi"][1].as_f64().expect("chi")),
        incident: split(rd(js["E_i"]["file"].as_str().expect("Ei"))),
        source: split(rd(js["g_src"]["file"].as_str().expect("gsrc"))),
        rho_vac: js["rho_vac"].as_f64().expect("rho"),
        w_re: theta.sin(),
        w_im: theta.cos(),
        w_rows: None,
        kappa,
        scale: q(scale),
        offset: q(1.0),
        scale_text: format!("{scale:?}"),
        offset_text: "1.0".into(),
    };
    (spec, Green { n: n_px, v: g })
}

#[test]
#[ignore]
fn e2() {
    let dir = std::env::var("E2_DIR").unwrap_or_else(|_| "../instances/dense".into());
    let threads: usize = std::env::var("E2_THREADS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(16);
    let theta: f64 = std::env::var("E2_THETA")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(0.0);
    faer::set_global_parallelism(Par::Seq);
    for name in env_list(
        "E2_NAMES",
        "g4-ldos-L0p5-imchi4 ldos-L1-imchi4 ldos-L2-imchi4",
    ) {
        let mut best: Option<(f64, f64, f64)> = None;
        let logs: Vec<f64> = env_list("E2_LOGK", "2 3 4 5 6 7 8 9 10")
            .iter()
            .map(|s| s.parse().expect("logk"))
            .collect();
        for lk in logs {
            let kappa = 10f64.powf(lk);
            let (spec, g) = builder_instance(&dir, &name, theta, kappa);
            let n = spec.n_px + 1;
            let m = spec.m();
            let ctx = Ctx {
                spec: &spec,
                g: &g,
                threads,
                eig_max: 0,
                verbose: false,
                t0: Instant::now(),
            };
            let mut e = vec![0.0f64; m + 1];
            e[m] = 1.0;
            let co = Coefs::new(&spec, &e).expect("coefs");
            let mut buf = vec![c64::new(0.0, 0.0); n * n];
            let t0 = Instant::now();
            match lambda_min_lower(&ctx, &co, &mut buf) {
                Ok(b) => {
                    let r = kappa / b.lower;
                    eprintln!(
                        "{name} n={n} theta={theta} kappa=1e{lk}: lambda_min(F_nu) est {:.4e} proven {:.4e} R {:.3e} | scale {:.3e} gap {:.2e} asm {:.2e} resid {:.2e} round {:.2e} ({:.1} s)",
                        b.estimate,
                        b.lower,
                        r,
                        b.scale,
                        b.estimate - b.parts.shift,
                        b.parts.assembly,
                        b.parts.residual_computed,
                        b.parts.residual_rounding,
                        t0.elapsed().as_secs_f64()
                    );
                    if b.lower > 0.0 && best.is_none_or(|x| r < x.0) {
                        best = Some((r, kappa, b.lower));
                    }
                }
                Err(err) => eprintln!("{name} kappa=1e{lk}: {err}"),
            }
        }
        if let Some((r, k, d)) = best {
            eprintln!("{name}: best R {r:.3e} at kappa {k:.1e}, d {d:.3e}");
        }
    }
}

/// Smallest provable margin: for a strictly feasible dual (y_nu raised by
/// 1e-6 relative) at each n, the proof's slack with the current gap policy,
/// and the smallest shift gap at which the Cholesky witness still succeeds.
/// eps_plain = gap + assembly + shift rounding + computed residual + fp64
/// rounding bound; eps_exact drops the rounding bound (an error-free residual
/// such as Ozaki's leaves a few u per entry, below the computed residual).
///   E3_N="1000 2000 4000 8000 16000" E3_THREADS=16 cargo test --release --test dense_experiments e3 -- --ignored --nocapture
#[test]
#[ignore]
fn e3() {
    let threads: usize = std::env::var("E3_THREADS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(16);
    let ladder_max: usize = std::env::var("E3_LADDER_MAX")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(8000);
    faer::set_global_parallelism(Par::Seq);
    eprintln!(
        "n | scale | est | gap(policy) | assembly | shift_rnd | resid_computed | resid_rounding | eps_plain/scale | gap_min | eps_floor_plain/scale | eps_floor_exact/scale | proof s"
    );
    for ns in env_list("E3_N", "1000 2000 4000 8000") {
        let n_px: usize = ns.parse().expect("n");
        let n = n_px + 1;
        let t0 = Instant::now();
        let (spec, g, mut y) = synth_spec(n_px);
        y[2 * n_px] += 1e-6 * y[2 * n_px].abs();
        let mut coef = vec![-1.0];
        coef.extend_from_slice(&y);
        let co = Coefs::new(&spec, &coef).expect("coefs");
        let ctx = Ctx {
            spec: &spec,
            g: &g,
            threads,
            eig_max: 0,
            verbose: false,
            t0: Instant::now(),
        };
        let mut buf = vec![c64::new(0.0, 0.0); n * n];
        let tp = Instant::now();
        let b = lambda_min_lower(&ctx, &co, &mut buf).expect("bound");
        let tproof = tp.elapsed().as_secs_f64();
        let p = b.parts;
        let gap = b.estimate - p.shift;
        let eps_plain = b.estimate - b.lower;
        let par = if threads == 1 {
            Par::Seq
        } else {
            Par::rayon(threads)
        };
        let mut gmin = f64::NAN;
        if n_px <= ladder_max {
            let mut gg = b.scale * (2.0f64).powi(-52);
            for _ in 0..16 {
                fill(&spec, &g, &co, b.estimate - gg, &mut buf, threads).expect("fill");
                if factor(&mut buf, n, par) {
                    gmin = gg;
                    break;
                }
                gg *= 4.0;
            }
        }
        let rest_exact = p.assembly + p.shift_rounding + p.residual_computed;
        let floor_plain = gmin + rest_exact + p.residual_rounding;
        let floor_exact = gmin + rest_exact;
        eprintln!(
            "{n} | {:.3e} | {:.6e} | {gap:.2e} | {:.2e} | {:.2e} | {:.2e} | {:.2e} | {:.2e} | {gmin:.2e} | {:.2e} | {:.2e} | {tproof:.1} (total {:.1} s)",
            b.scale,
            b.estimate,
            p.assembly,
            p.shift_rounding,
            p.residual_computed,
            p.residual_rounding,
            eps_plain / b.scale,
            floor_plain / b.scale,
            floor_exact / b.scale,
            t0.elapsed().as_secs_f64()
        );
    }
}

/// rho(|L||L|^H) by power iteration on the witness in `buf` (estimate), and
/// ||L||_F^2: how much a Collatz-Wielandt bound would tighten the rounding term.
fn cw_ratio(buf: &[c64], n: usize) -> (f64, f64) {
    let mut lf2 = 0.0;
    for j in 0..n {
        for i in j..n {
            lf2 += buf[j * n + i].norm_sqr();
        }
    }
    let mut x = vec![1.0f64; n];
    let mut rho = 0.0;
    for _ in 0..60 {
        // u = |L|^T x, v = |L| u
        let mut u = vec![0.0f64; n];
        for k in 0..n {
            let col = &buf[k * n..(k + 1) * n];
            u[k] = (k..n).map(|i| col[i].norm() * x[i]).sum();
        }
        let mut v = vec![0.0f64; n];
        for k in 0..n {
            let col = &buf[k * n..(k + 1) * n];
            for i in k..n {
                v[i] += col[i].norm() * u[k];
            }
        }
        rho = (0..n).map(|i| v[i] / x[i]).fold(0.0f64, f64::max);
        let m = v.iter().cloned().fold(0.0f64, f64::max);
        x = v.iter().map(|a| a / m + 1e-300).collect();
    }
    (rho, lf2)
}

/// E3 plus the Collatz-Wielandt ratio on any spec + G + y (set E4_SPEC, E4_G, E4_Y)
/// or on synthetic instances (E4_N).
#[test]
#[ignore]
fn e4() {
    faer::set_global_parallelism(Par::Seq);
    let threads = 16;
    let mut runs: Vec<(String, DenseSpec, Green, Vec<f64>)> = Vec::new();
    if let (Ok(sp), Ok(gp), Ok(yp)) = (
        std::env::var("E4_SPEC"),
        std::env::var("E4_G"),
        std::env::var("E4_Y"),
    ) {
        let spec = parse_spec(&std::fs::read(&sp).expect("spec")).expect("spec");
        let (g, _) =
            certify::dense_input::read_green(std::path::Path::new(&gp), spec.n_px).expect("G");
        let y =
            certify::inputs::parse_dual(std::path::Path::new(&yp), &std::fs::read(&yp).expect("y"))
                .expect("y");
        runs.push((sp, spec, g, y));
    }
    for ns in env_list("E4_N", "") {
        let n_px: usize = ns.parse().expect("n");
        let (spec, g, y) = synth_spec(n_px);
        runs.push((format!("synth {n_px}"), spec, g, y));
    }
    for (name, spec, g, y) in runs {
        let n = spec.n_px + 1;
        let mut coef = vec![-1.0];
        coef.extend_from_slice(&y);
        let co = Coefs::new(&spec, &coef).expect("coefs");
        let ctx = Ctx {
            spec: &spec,
            g: &g,
            threads,
            eig_max: 0,
            verbose: false,
            t0: Instant::now(),
        };
        let mut buf = vec![c64::new(0.0, 0.0); n * n];
        let b = lambda_min_lower(&ctx, &co, &mut buf).expect("bound");
        let (rho, lf2) = cw_ratio(&buf, n);
        eprintln!(
            "{name}: n {n} scale {:.3e} residual_rounding {:.2e} computed {:.2e} | ||L||_F^2 {lf2:.3e} rho(|L||L|^H) {rho:.3e} ratio {:.1}",
            b.scale,
            b.parts.residual_rounding,
            b.parts.residual_computed,
            lf2 / rho
        );
    }
}
