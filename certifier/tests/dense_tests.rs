//! Dense LDOS mode: known answers, planted bad duals, agreement with the file
//! mode on the same exact instance, refusals and determinism.

mod common;
mod synth;

use std::path::PathBuf;

use assertables::{assert_ge, assert_le, assert_starts_with};
use certify::certify::{Outcome, certify};
use certify::dense_certify::{DenseOptions, certify_dense};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{Signed, ToPrimitive, Zero};

use common::{Lcg, certified_value, npy_bytes, scratch_dir, sha256_hex, y_text};
use synth::{Synth, g_bytes, q64, spec_json};

struct Inst {
    s: Synth,
    opt: BigRational,
    dir: PathBuf,
}

fn inst(n_px: usize, seed: u64) -> Inst {
    let s = synth::build(n_px, seed, true);
    let opt = synth::check_exact(&s, seed);
    let dir = scratch_dir("dense");
    let gb = g_bytes(&s);
    std::fs::write(dir.join("G.bin"), &gb).expect("write G");
    std::fs::write(dir.join("spec.json"), spec_json(&s, &sha256_hex(&gb), None)).expect("spec");
    Inst { s, opt, dir }
}

fn opts(threads: usize, eig_max: usize) -> DenseOptions {
    DenseOptions {
        threads,
        eig_max,
        verbose: false,
        margin: certify::dense_certify::Margin::File,
    }
}

fn run(i: &Inst, y: &[f64], o: &DenseOptions) -> Outcome {
    let yp = i
        .dir
        .join(format!("y-{}.txt", sha256_hex(y_text(y).as_bytes())));
    std::fs::write(&yp, y_text(y)).expect("write y");
    certify_dense(&i.dir.join("spec.json"), &i.dir.join("G.bin"), &yp, o)
}

/// The invariant: a certified value is never below the exact optimum.
fn check_sound(i: &Inst, label: &str, y: &[f64], o: &DenseOptions) -> bool {
    let out = run(i, y, o);
    match certified_value(&out) {
        Some(v) => {
            assert_ge!(
                v,
                i.opt.clone(),
                "n_px {} / {label}: certified below optimum",
                i.s.n_px
            );
            true
        }
        None => {
            assert_starts_with!(out.status(), "refused: ");
            false
        }
    }
}

/// Instances: the eigensolver path (n_px 8 and 40) and the inverse-iteration
/// path (n_px 40, forced).
fn cases() -> Vec<(Inst, DenseOptions)> {
    vec![
        (inst(8, 11), opts(2, 2048)),
        (inst(40, 12), opts(4, 2048)),
        (inst(40, 13), opts(4, 0)),
    ]
}

#[test]
fn known_answers_at_optimal_dual() {
    for (i, o) in cases() {
        let out = run(&i, &i.s.y, &o);
        assert_eq!(
            out.status(),
            "certified",
            "n_px {}: {}",
            i.s.n_px,
            out.status()
        );
        let v = certified_value(&out).unwrap_or_else(BigRational::zero);
        assert_ge!(v.clone(), i.opt.clone());
        let rel = ((&v - &i.opt) / i.opt.abs())
            .to_f64()
            .unwrap_or(f64::INFINITY);
        eprintln!(
            "n_px {} eig_max {}: certified - optimum = {rel:e} relative",
            i.s.n_px, o.eig_max
        );
        assert_le!(rel, 1e-6);
    }
}

#[test]
fn planted_bad_duals_never_certify_below_optimum() {
    let mut total = 0;
    let mut certified = 0;
    for (i, o) in cases() {
        let m = 2 * i.s.n_px + 1;
        let y0 = i.s.y.clone();
        let nu = m - 1;
        let mut planted: Vec<(String, Vec<f64>)> = Vec::new();
        for d in [1e-3, 1e-9, 1e-14] {
            let mut y = y0.clone();
            y[nu] -= d * y0[nu].abs();
            planted.push((format!("y_nu -{d:e} rel"), y));
        }
        for d in [10.0, 1e6] {
            let mut y = y0.clone();
            y[nu] -= d;
            planted.push((format!("y_nu -{d:e}"), y));
        }
        let mut y = y0.clone();
        y[nu] = y[nu].next_down();
        planted.push(("one ulp below".into(), y));
        planted.push(("negated".into(), y0.iter().map(|x| -x).collect()));
        planted.push(("times 1e300".into(), y0.iter().map(|x| x * 1e300).collect()));
        let mut rng = Lcg(0x5eed ^ i.s.n_px as u64);
        for k in 0..12 {
            let scale = 10f64.powf(-15.0 + 15.0 * k as f64 / 11.0);
            let y: Vec<f64> = y0
                .iter()
                .map(|x| x + scale * (2.0 * rng.next_f64() - 1.0) * x.abs().max(1.0))
                .collect();
            planted.push((format!("random perturbation {scale:e}"), y));
        }
        for (label, y) in &planted {
            total += 1;
            if check_sound(&i, label, y, &o) {
                certified += 1;
            }
        }
    }
    eprintln!("planted cases: {total}, certified (all at or above the optimum): {certified}");
    assert_ge!(total, 20);
}

/// Exact decimal text of a finite binary64 number.
fn exact_decimal(x: f64) -> String {
    let q = q64(x);
    let (num, den) = (q.numer().clone(), q.denom().clone());
    let mut k = 0u32;
    let mut d = den.clone();
    while d > BigInt::from(1) {
        d /= 2;
        k += 1;
    }
    let scaled = num * BigInt::from(5).pow(k);
    let neg = scaled.is_negative();
    let mut s = scaled.abs().to_string();
    let k = k as usize;
    if k > 0 {
        if s.len() <= k {
            s = format!("{}{s}", "0".repeat(k + 1 - s.len()));
        }
        s.insert(s.len() - k, '.');
    }
    if neg { format!("-{s}") } else { s }
}

/// Writes the SDPA real embedding of the dense instance (exact entries).
fn sdpa_of(i: &Inst) -> String {
    let np = i.s.n_px;
    let m = 2 * np + 1;
    let nr = 2 * np + 1;
    let sp = certify::dense_input::parse_spec(
        std::fs::read(i.dir.join("spec.json"))
            .expect("spec")
            .as_slice(),
    )
    .expect("spec");
    let g = certify::dense_input::Green {
        n: np,
        v: i.s.g.clone(),
    };
    let mut out = format!("\"dense instance n_px {np}\n{m}\n1\n{nr}\n");
    let c: Vec<String> = (0..m)
        .map(|k| {
            if k + 1 == m {
                exact_decimal(i.s.kappa)
            } else {
                "0".into()
            }
        })
        .collect();
    out.push_str(&c.join(" "));
    out.push('\n');
    for mat in 0..=m {
        let mut coef = vec![0.0f64; m + 1];
        coef[mat] = 1.0;
        let co = certify::dense_assemble::Coefs::new(&sp, &coef).expect("coefs");
        let mut put = |r: usize, cc: usize, v: f64| {
            if v != 0.0 {
                let (a, b) = if r <= cc { (r, cc) } else { (cc, r) };
                // F_0 enters F(y) with coefficient -1 in SDPA, +1 here.
                out.push_str(&format!(
                    "{mat} 1 {} {} {}\n",
                    a + 1,
                    b + 1,
                    exact_decimal(v)
                ));
            }
        };
        let s = 2 * np;
        for cc in 0..=np {
            for r in cc..=np {
                let e = co.entry(&sp, &g, r, cc);
                if r < np {
                    put(r, cc, e.re);
                    if r != cc {
                        put(np + r, np + cc, e.re);
                        put(np + r, cc, e.im);
                        put(np + cc, r, -e.im);
                    } else {
                        put(np + r, np + r, e.re);
                    }
                } else if cc < np {
                    put(s, cc, e.re);
                    put(s, np + cc, -e.im);
                } else {
                    put(s, s, e.re);
                }
            }
        }
    }
    out
}

#[test]
fn agrees_with_file_mode_on_the_same_exact_instance() {
    let i = inst(8, 21);
    let text = sdpa_of(&i);
    let meta = format!(
        "{{\"identity_direction_index\": {}, \"sense\": {{\"scale\": 1, \"offset\": 0}}, \"sdpa_sha256\": \"{}\"}}",
        2 * i.s.n_px + 1,
        sha256_hex(text.as_bytes())
    );
    for (label, dy) in [("optimal", 0.0), ("y_nu low", -1e-6)] {
        let mut y = i.s.y.clone();
        let nu = y.len() - 1;
        y[nu] += dy * y[nu].abs();
        let f = common::write_files(&text, &meta, "y.txt", y_text(&y).as_bytes());
        let fo = certify(&f.sdpa, &f.meta, &f.y);
        let dn = run(&i, &y, &opts(2, 2048));
        assert_eq!(fo.status(), "certified", "file: {}", fo.status());
        assert_eq!(dn.status(), "certified", "dense: {}", dn.status());
        let a = certified_value(&fo).expect("file value");
        let b = certified_value(&dn).expect("dense value");
        assert_ge!(a.clone(), i.opt.clone());
        assert_ge!(b.clone(), i.opt.clone());
        assert_eq!(fo.json["raw_objective"], dn.json["raw_objective"]);
        let rel = ((&a - &b) / i.opt.abs())
            .to_f64()
            .unwrap_or(f64::INFINITY)
            .abs();
        eprintln!(
            "{label}: file {} dense {} (relative difference {rel:e})",
            fo.json["certified_objective"], dn.json["certified_objective"]
        );
        assert_le!(rel, 1e-8);
        let (la, lb) = (
            fo.json["lambda_min_estimate"].as_f64().unwrap_or(f64::NAN),
            dn.json["lambda_min_estimate"].as_f64().unwrap_or(f64::NAN),
        );
        assert_le!(
            (la - lb).abs(),
            1e-12 * i.s.kappa,
            "estimates of the same matrix"
        );
    }
}

fn refuses(o: &Outcome, needle: &str) {
    assert_starts_with!(o.status(), "refused: ");
    assert!(
        o.status().contains(needle),
        "status '{}' lacks '{needle}'",
        o.status()
    );
    assert!(o.json["certified_objective"].is_null());
}

#[test]
fn refusals() {
    let i = inst(8, 31);
    let o = opts(2, 2048);
    let mut y = i.s.y.clone();
    y.pop();
    refuses(&run(&i, &y, &o), "entries, m is 17");
    let mut y = i.s.y.clone();
    y[3] = f64::NAN;
    let yp = i.dir.join("nan.txt");
    std::fs::write(&yp, "1 nan 2").expect("y");
    refuses(
        &certify_dense(&i.dir.join("spec.json"), &i.dir.join("G.bin"), &yp, &o),
        "not a finite decimal",
    );
    let yp = i.dir.join("nan.npy");
    std::fs::write(&yp, npy_bytes(&y)).expect("y");
    refuses(
        &certify_dense(&i.dir.join("spec.json"), &i.dir.join("G.bin"), &yp, &o),
        "not finite",
    );

    // Hash mismatch: a different G with the old spec.
    let d = scratch_dir("dense-hash");
    let mut gb = g_bytes(&i.s);
    gb[0] ^= 1;
    std::fs::write(d.join("G.bin"), &gb).expect("G");
    std::fs::copy(i.dir.join("spec.json"), d.join("spec.json")).expect("spec");
    std::fs::write(d.join("y.txt"), y_text(&i.s.y)).expect("y");
    refuses(
        &certify_dense(&d.join("spec.json"), &d.join("G.bin"), &d.join("y.txt"), &o),
        "sha256 mismatch",
    );

    // Non-finite G with a matching hash.
    let mut gb = g_bytes(&i.s);
    gb[8 * 5..8 * 6].copy_from_slice(&f64::INFINITY.to_le_bytes());
    std::fs::write(d.join("G.bin"), &gb).expect("G");
    std::fs::write(d.join("spec.json"), spec_json(&i.s, &sha256_hex(&gb), None)).expect("spec");
    refuses(
        &certify_dense(&d.join("spec.json"), &d.join("G.bin"), &d.join("y.txt"), &o),
        "not finite",
    );

    // Wrong G size.
    std::fs::write(d.join("G.bin"), &gb[..gb.len() - 16]).expect("G");
    refuses(
        &certify_dense(&d.join("spec.json"), &d.join("G.bin"), &d.join("y.txt"), &o),
        "bytes",
    );

    // Indefinite normalization direction: flipped weights.
    let gb = g_bytes(&i.s);
    std::fs::write(d.join("G.bin"), &gb).expect("G");
    std::fs::write(
        d.join("spec.json"),
        spec_json(&i.s, &sha256_hex(&gb), Some((1.0, -1.0))),
    )
    .expect("spec");
    refuses(
        &certify_dense(&d.join("spec.json"), &d.join("G.bin"), &d.join("y.txt"), &o),
        "identity direction claim failed",
    );

    // Malformed spec.
    std::fs::write(d.join("spec.json"), "{\"format\": \"other\"}").expect("spec");
    refuses(
        &certify_dense(&d.join("spec.json"), &d.join("G.bin"), &d.join("y.txt"), &o),
        "format",
    );
}

#[test]
fn text_and_npy_agree_and_output_is_identical_across_runs_and_thread_counts() {
    let i = inst(40, 41);
    let mut y = i.s.y.clone();
    let nu = y.len() - 1;
    y[nu] -= 1e-9 * y[nu].abs();
    let to_text = |o: &Outcome| certify::to_canonical_json(&o.json);
    let base = to_text(&run(&i, &y, &opts(1, 0)));
    assert!(base.contains("\"status\": \"certified\""), "{base}");
    for t in [1usize, 3, 8] {
        assert_eq!(to_text(&run(&i, &y, &opts(t, 0))), base, "threads {t}");
    }
    let yp = i.dir.join("y.npy");
    std::fs::write(&yp, npy_bytes(&y)).expect("npy");
    let o = certify_dense(
        &i.dir.join("spec.json"),
        &i.dir.join("G.bin"),
        &yp,
        &opts(4, 0),
    );
    let mut a: serde_json::Value = serde_json::from_str(&base).expect("json");
    let mut b = o.json.clone();
    a["inputs"]["y_sha256"] = serde_json::Value::Null;
    b["inputs"]["y_sha256"] = serde_json::Value::Null;
    assert_eq!(a, b);
}

#[test]
fn strictly_feasible_dual_certifies_c_dot_y_with_no_correction() {
    for (i, o) in cases() {
        let mut y = i.s.y.clone();
        let nu = y.len() - 1;
        y[nu] += 1e-6 * y[nu].abs();
        let out = run(&i, &y, &o);
        assert_eq!(out.status(), "certified", "{}", out.status());
        assert_eq!(out.json["correction"]["applied"], serde_json::json!(false));
        assert_eq!(out.json["correction"]["t"], serde_json::json!(0.0));
        assert_eq!(out.json["certified_objective"], out.json["raw_objective"]);
        assert!(out.json["lambda_min_lower_bound"].as_f64().unwrap_or(-1.0) > 0.0);
        let exact = q64(i.s.kappa) * q64(y[nu]);
        assert_ge!(certified_value(&out).expect("value"), exact);
    }
}

/// On the dense eigenvalue path the gap below the estimate stays within a small
/// multiple of the proof's own rounding terms, so a margin far below 2^-40 of the
/// scale certifies without a correction.
#[test]
fn eig_path_gap_stays_near_the_rounding_terms() {
    let mut n_checked = 0;
    for (i, o) in cases() {
        if i.s.n_px + 1 > o.eig_max {
            continue;
        }
        let mut y = i.s.y.clone();
        let nu = y.len() - 1;
        y[nu] += 1e-6 * y[nu].abs();
        let out = run(&i, &y, &o);
        assert_eq!(out.status(), "certified", "{}", out.status());
        for b in out.json["blocks"].as_array().expect("blocks") {
            let p = &b["slack_parts"];
            let f = |k: &str| p[k].as_f64().unwrap_or(f64::NAN);
            let rounding = f("assembly")
                + f("residual_computed")
                + f("residual_rounding")
                + f("shift_rounding");
            assert_le!(
                f("gap"),
                16.0 * rounding,
                "n_px {}: gap {:e} against rounding {rounding:e}",
                i.s.n_px,
                f("gap")
            );
            n_checked += 1;
        }
    }
    assert_ge!(n_checked, 1);
}

#[test]
fn tight_margin_is_sound_and_tighter() {
    let mut n_cases = 0;
    for (i, o) in cases() {
        let tight = DenseOptions {
            margin: certify::dense_certify::Margin::Tight,
            ..o
        };
        let file = run(&i, &i.s.y, &o);
        let t = run(&i, &i.s.y, &tight);
        assert_eq!(t.status(), "certified", "{}", t.status());
        let (vf, vt) = (
            certified_value(&file).expect("file"),
            certified_value(&t).expect("tight"),
        );
        assert_ge!(vt.clone(), i.opt.clone());
        assert_le!(vt.clone(), vf.clone());
        eprintln!(
            "n_px {}: certified - optimum, file margin {:e}, tight margin {:e} (relative)",
            i.s.n_px,
            ((&vf - &i.opt) / i.opt.abs()).to_f64().unwrap_or(f64::NAN),
            ((&vt - &i.opt) / i.opt.abs()).to_f64().unwrap_or(f64::NAN)
        );
        let mut rng = Lcg(0xfeed ^ i.s.n_px as u64);
        for k in 0..8 {
            let scale = 10f64.powf(-14.0 + 13.0 * k as f64 / 7.0);
            let y: Vec<f64> =
                i.s.y
                    .iter()
                    .map(|x| x + scale * (2.0 * rng.next_f64() - 1.0) * x.abs().max(1.0))
                    .collect();
            check_sound(&i, &format!("tight, perturbation {scale:e}"), &y, &tight);
            n_cases += 1;
        }
    }
    assert_ge!(n_cases, 20);
}
