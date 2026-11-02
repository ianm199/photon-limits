//! The certifier issues found by docs/correctness-audit.md (issues 4 to 8),
//! each with the audit's reproduction from audit/certifier-repros/, and the
//! trace-bound proof for row nu.

mod common;

use assertables::{assert_contains, assert_ge, assert_le, assert_starts_with};
use certify::certify::{FileOptions, Outcome, certify_with};
use certify::dense_certify::{DenseOptions, certify_dense};
use num_rational::BigRational;
use serde_json::Value;

use common::{
    Lcg, block_lp_lp_binding, decimal_lp, max_eig_dense, meta_json, q, qd, run_case, run_raw,
    scratch_dir, sha256_hex, write_files, y_text,
};

/// Exact value of a JSON number as printed.
fn printed(o: &Outcome, pointer: &str) -> BigRational {
    match o.json.pointer(pointer) {
        Some(Value::Number(n)) => qd(&n.to_string()),
        other => panic!("{pointer} is not a number: {other:?}"),
    }
}

fn status(o: &Outcome) -> &str {
    o.status()
}

// Issue 4: a decimal below the normal range parses with an absolute error
// that the product with a large y_i magnifies.
const SUB_SDPA: &str = "2\n3\n-1 -1 -1\n-1e-324 1\n1 1 1 1 -2e-324\n2 1 1 1 1\n1 2 1 1 -1\n\
2 2 1 1 1\n0 2 1 1 -1e301\n1 3 1 1 1\n2 3 1 1 1\n";

#[test]
fn subnormal_decimal_is_refused() {
    let meta = meta_json(SUB_SDPA, 2);
    let o = run_raw(SUB_SDPA, &meta, "y.txt", b"1e300 0\n");
    assert_starts_with!(status(&o), "refused: ");
    assert_contains!(status(&o), "below the normal range");
    // A nonzero decimal that rounds to zero is refused too.
    let mut t = max_eig_dense().sdpa;
    t.entries.push((1, 1, 1, 2, "1e-400".into()));
    let text = t.text();
    let o = run_raw(&text, &meta_json(&text, 1), "y.txt", b"3.5\n");
    assert_contains!(status(&o), "below the normal range");
    // Exact zeros and the smallest normal number are accepted.
    let mut t = max_eig_dense().sdpa;
    t.entries.push((1, 1, 1, 2, "-0.000e-400".into()));
    t.entries
        .push((1, 1, 2, 3, "2.2250738585072014e-308".into()));
    let text = t.text();
    let o = run_raw(&text, &meta_json(&text, 1), "y.txt", b"3.5\n");
    assert_eq!(status(&o), "certified");
}

// Issue 5: a c vector short by five numbers swallowed the next entry line.
const SHORTC_SDPA: &str =
    "6\n1\n-1\n1\n0 1 1 1 5\n1 1 1 1 1\n2 1 1 1 1\n3 1 1 1 1\n4 1 1 1 1\n5 1 1 1 1\n6 1 1 1 1\n";

#[test]
fn short_c_vector_is_refused() {
    let o = run_raw(
        SHORTC_SDPA,
        &meta_json(SHORTC_SDPA, 6),
        "y.txt",
        b"0 0 0 0 0 0\n",
    );
    assert_contains!(status(&o), "c vector has 1 entries on line 4, m is 6");
    // c split over lines is refused: the format puts c on one line.
    let mut s = common::block_lp_lp_binding().sdpa;
    s.c = vec!["1\n0.5".into()];
    let text = s.text();
    let o = run_raw(&text, &meta_json(&text, 1), "y.txt", b"4.75 -2.5\n");
    assert_contains!(status(&o), "c vector has 1 entries on line");
}

// Issue 8: the printed bound sat below the proven one.
#[test]
fn printed_bounds_never_below_proven() {
    let sdpa = "1\n1\n-1\n1\n1 1 1 1 1\n";
    let meta = format!(
        "{{\"identity_direction_index\":1,\"sense\":{{\"scale\":1,\"offset\":\"0.3000000000000000401\"}},\"sdpa_sha256\":\"{}\"}}",
        sha256_hex(sdpa.as_bytes())
    );
    for y in ["0\n", "1\n"] {
        let o = run_raw(sdpa, &meta, "y.txt", y.as_bytes());
        assert_eq!(status(&o), "certified");
        let exact =
            o.certified.as_ref().expect("certified").exact().clone() + qd("0.3000000000000000401");
        assert_ge!(printed(&o, "/certified_physical_bound"), exact);
    }
    // Every printed upper bound sits at or above its exact value, and parses
    // back to the binary64 value the certifier computed.
    let mut rng = Lcg(7);
    for c in [max_eig_dense(), block_lp_lp_binding(), decimal_lp()] {
        for k in 0..20 {
            let y: Vec<f64> = c
                .y_opt
                .iter()
                .map(|v| v + (rng.next_f64() - 0.5) * 10f64.powi(-(k % 15)))
                .collect();
            let o = run_case(&c, &y);
            let Some(cert) = o.certified.as_ref() else {
                continue;
            };
            let p = printed(&o, "/certified_objective");
            assert_ge!(p.clone(), cert.exact().clone());
            let as_f64: f64 = o.json["certified_objective"]
                .to_string()
                .parse()
                .expect("f64");
            assert_eq!(as_f64, cert.rounded_up().expect("round"));
            // c_nu = 1 in these cases.
            let y_nu = BigRational::from_float(
                o.json["correction"]["y_nu_corrected"]
                    .as_f64()
                    .expect("y_nu"),
            )
            .expect("finite");
            assert_ge!(printed(&o, "/r_dependence/c_nu_y_nu"), y_nu);
        }
    }
    // A lower physical bound is printed at or below its exact value.
    let c = decimal_lp();
    let text = c.sdpa.text();
    let meta = format!(
        "{{\"identity_direction_index\": {}, \"sense\": {{\"scale\": \"-0.1\", \"offset\": \"0.3\"}}, \"sdpa_sha256\": \"{}\"}}",
        c.nu,
        sha256_hex(text.as_bytes())
    );
    let o = run_raw(&text, &meta, "y.txt", y_text(&c.y_opt).as_bytes());
    let exact = qd("-0.1") * o.certified.as_ref().expect("certified").exact() + qd("0.3");
    assert_le!(printed(&o, "/certified_physical_bound"), exact);
}

/// A miniature of the G1 layout. Blocks [2, -2]; rows: 1 a pixel inequality
/// tr(A X) <= 0 with LP slack 1, 2 the normalization tr(X) = 1, 3 = nu, the
/// identity on both blocks with c_nu = R. A = diag(1, -1), F_0 = diag(1, 0).
/// Without row 3 the optimum is 1/2 and the largest tr(F_nu X) is 2, so
/// R >= 2 is a valid trace bound.
fn trace_text(r: &str, extra_lp: bool) -> String {
    let mut s = format!("3\n2\n2 -2\n0 1 {r}\n0 1 1 1 1\n1 1 1 1 1\n1 1 2 2 -1\n1 2 1 1 1\n");
    s.push_str("2 1 1 1 1\n2 1 2 2 1\n3 1 1 1 1\n3 1 2 2 1\n3 2 1 1 1\n3 2 2 2 1\n");
    if extra_lp {
        s.push_str("0 2 2 2 0\n");
    }
    s
}

fn trace_meta(text: &str, role: Option<&str>) -> String {
    let role = role
        .map(|r| format!(", \"identity_direction_role\": \"{r}\""))
        .unwrap_or_default();
    format!(
        "{{\"identity_direction_index\": 3, \"sense\": {{\"scale\": 1, \"offset\": 0}}, \"sdpa_sha256\": \"{}\"{role}}}",
        sha256_hex(text.as_bytes())
    )
}

fn run_trace(text: &str, meta: &str, y: &[f64], z: Option<&[f64]>) -> Outcome {
    let f = write_files(text, meta, "y.txt", y_text(y).as_bytes());
    let opts = FileOptions {
        trace_dual: z.map(|z| {
            let p = f.dir.join("z.txt");
            std::fs::write(&p, y_text(z)).expect("write z");
            p
        }),
    };
    certify_with(&f.sdpa, &f.meta, &f.y, &opts)
}

fn r_field<'a>(o: &'a Outcome, key: &str) -> &'a Value {
    o.json
        .pointer(&format!("/r_dependence/{key}"))
        .unwrap_or(&Value::Null)
}

// Issue 6: the R dependence was not visible in the output.
#[test]
fn r_term_is_reported_and_r_free_is_earned() {
    let text = trace_text("2", false);
    let meta = trace_meta(&text, None);
    // F(y) = diag(0.05, 0.05) (+) diag(0.75, 0.25): strictly feasible, so no
    // correction, yet the bound carries c_nu y_nu = 1/2 and depends on R.
    let o = run_trace(&text, &meta, &[0.5, 0.3, 0.25], None);
    assert_eq!(status(&o), "certified");
    assert_eq!(o.json["correction"]["applied"], Value::Bool(false));
    assert_eq!(printed(&o, "/r_dependence/c_nu_y_nu"), q(1, 2));
    assert_eq!(r_field(&o, "r_free"), &Value::Bool(false));
    assert_eq!(
        r_field(&o, "row_nu_role"),
        &Value::String("undeclared".into())
    );
    assert_eq!(
        r_field(&o, "trace_bound").pointer("/status"),
        Some(&Value::String("not checked".into()))
    );
    // y_nu = 0: R-free.
    let o = run_trace(&text, &meta, &[0.5, 0.55, 0.0], None);
    assert_eq!(status(&o), "certified");
    assert_eq!(printed(&o, "/r_dependence/c_nu_y_nu"), q(0, 1));
    assert_eq!(r_field(&o, "r_free"), &Value::Bool(true));
    // Row nu declared a constraint of the instance: no R exists.
    let meta_c = trace_meta(&text, Some("constraint"));
    let o = run_trace(&text, &meta_c, &[0.5, 0.3, 0.25], None);
    assert_eq!(status(&o), "certified");
    assert_eq!(r_field(&o, "r_free"), &Value::Bool(true));
    assert_eq!(
        r_field(&o, "row_nu_role"),
        &Value::String("constraint".into())
    );
    // Declared a trace bound but not checked: R-dependent.
    let meta_t = trace_meta(&text, Some("trace_bound"));
    let o = run_trace(&text, &meta_t, &[0.5, 0.3, 0.25], None);
    assert_eq!(r_field(&o, "r_free"), &Value::Bool(false));
    // An unknown role is refused.
    let meta_bad = trace_meta(&text, Some("other"));
    let o = run_trace(&text, &meta_bad, &[0.5, 0.3, 0.25], None);
    assert_contains!(status(&o), "identity_direction_role");
}

#[test]
fn trace_dual_proves_r() {
    let text = trace_text("4", false);
    let meta = trace_meta(&text, Some("trace_bound"));
    let y = [0.5, 0.3, 0.25];
    // z = (1.5, 3, 0): z_1 F_1 + z_2 F_2 - F_nu = diag(3.5, 0.5) (+) (0.5),
    // so tr(F_nu X) <= c^T z = 3 with no repair.
    let o = run_trace(&text, &meta, &y, Some(&[1.5, 3.0, 0.0]));
    assert_eq!(status(&o), "certified");
    let tb = r_field(&o, "trace_bound");
    assert_eq!(tb["status"], Value::String("verified".into()));
    assert_eq!(printed(&o, "/r_dependence/trace_bound/r_proven"), q(3, 1));
    // R is proven, but the bound still carries c_nu y_nu: not R-free.
    assert_eq!(r_field(&o, "r_free"), &Value::Bool(false));
    // Slightly infeasible z: the F_nu scaling repairs it, and R_proven stays
    // at or above the true largest trace, 2.
    let o = run_trace(&text, &meta, &y, Some(&[1.0, 2.0 - 1e-9, 0.0]));
    assert_eq!(status(&o), "certified");
    let r = printed(&o, "/r_dependence/trace_bound/r_proven");
    assert_ge!(r.clone(), q(2, 1));
    assert_le!(r, q(2, 1) + qd("1e-8"));
    // An explicit zero in F_0 at the row-nu slack keeps it a slack position.
    let t2 = trace_text("4", true);
    let o = run_trace(&t2, &trace_meta(&t2, None), &y, Some(&[1.5, 3.0, 0.0]));
    assert_eq!(
        o.json.pointer("/r_dependence/trace_bound/status"),
        Some(&Value::String("verified".into()))
    );
    // Planted bad trace duals never prove less than the true trace bound 2.
    let big = trace_text("1000", false);
    let mut rng = Lcg(3);
    let mut verified = 0;
    for k in 0..60 {
        let z = [
            1.0 + (rng.next_f64() - 0.5) * 10f64.powi(-(k % 12)),
            2.0 + (rng.next_f64() - 0.7) * 10f64.powi(-(k % 12)),
            0.0,
        ];
        let o = run_trace(&big, &trace_meta(&big, None), &y, Some(&z));
        if status(&o) == "certified" {
            verified += 1;
            assert_ge!(
                printed(&o, "/r_dependence/trace_bound/r_proven"),
                q(2, 1),
                "z = {z:?}"
            );
        } else {
            assert_contains!(status(&o), "refused: trace bound not proven");
        }
    }
    assert_ge!(verified, 30);
    // c_nu below the proven trace bound: the file's R is not proven valid.
    let bad = trace_text("1.5", false);
    let o = run_trace(
        &bad,
        &trace_meta(&bad, None),
        &[0.5, 0.55, 0.0],
        Some(&[1.5, 3.0, 0.0]),
    );
    assert_contains!(status(&o), "refused: trace bound not proven");
    // z_nu must be zero, and z must have m entries.
    let o = run_trace(&text, &meta, &y, Some(&[1.5, 3.0, 1.0]));
    assert_contains!(status(&o), "trace dual entry nu");
    let o = run_trace(&text, &meta, &y, Some(&[1.5, 3.0]));
    assert_contains!(status(&o), "trace dual has 2 entries, m is 3");
    // A trace dual contradicts a row declared to be a constraint.
    let o = run_trace(
        &text,
        &trace_meta(&text, Some("constraint")),
        &y,
        Some(&[1.5, 3.0, 0.0]),
    );
    assert_contains!(status(&o), "identity_direction_role");
    // No repair is possible when z gives nothing.
    let o = run_trace(&text, &meta, &y, Some(&[0.0, 0.0, 0.0]));
    assert_contains!(status(&o), "refused: trace bound not proven");
}

// Issue 7: 4 rho_vac overflowed to infinity and dropped the objective term.
#[test]
fn dense_rho_overflow_is_refused() {
    let dir = scratch_dir("rho");
    let g = [0u8; 16];
    std::fs::write(dir.join("G.bin"), g).expect("G");
    let spec = |rho: &str, src: &str| {
        format!(
            "{{\"format\":\"dense-ldos-v1\",\"n_px\":1,\"g_sha256\":\"{}\",\"chi\":{{\"re\":1,\"im\":0}},\
\"incident_field\":{{\"re\":[0],\"im\":[0]}},\"source_coupling\":{{\"re\":[{src}],\"im\":[0]}},\
\"rho_vac\":{rho},\"normalization\":{{\"w_re\":-1,\"w_im\":0,\"kappa\":1}},\"sense\":{{\"scale\":1,\"offset\":0}}}}",
            sha256_hex(&g)
        )
    };
    std::fs::write(dir.join("y.txt"), "1 0 0\n").expect("y");
    let opts = DenseOptions {
        threads: 1,
        verbose: false,
        ..DenseOptions::default()
    };
    for (rho, src, needle) in [
        ("1e308", "1e308", "4 rho_vac"),
        ("1.7e308", "1", "4 rho_vac"),
        ("1e-320", "1", "refused: "),
        ("1", "1.7e308", "refused: "),
    ] {
        std::fs::write(dir.join("S.json"), spec(rho, src)).expect("spec");
        let o = certify_dense(
            &dir.join("S.json"),
            &dir.join("G.bin"),
            &dir.join("y.txt"),
            &opts,
        );
        assert_contains!(status(&o), needle, "rho {rho} source {src}");
    }
    // A normal instance of the same shape certifies, and row nu is the
    // normalization, so the bound is R-free.
    std::fs::write(dir.join("S.json"), spec("1", "1")).expect("spec");
    std::fs::write(dir.join("y.txt"), "1 0 1\n").expect("y");
    let o = certify_dense(
        &dir.join("S.json"),
        &dir.join("G.bin"),
        &dir.join("y.txt"),
        &opts,
    );
    assert_eq!(status(&o), "certified");
    assert_eq!(r_field(&o, "r_free"), &Value::Bool(true));
}
