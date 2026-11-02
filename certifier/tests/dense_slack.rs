//! Proof slack of dense-ldos on the low-loss duals it limited
//! (docs/l1-ldos-route.md, "The certifier, not the solver, now limits
//! low-loss bounds"). Needs the repository's instance and run files.

use std::path::Path;

use certify::dense_certify::{DenseOptions, certify_dense};

/// The 2λ Im χ 1e-4 interior-point dual was solved for F(y) >= 1.5e-9 I.
/// The proof must come within 1e-10 of that margin, with a rounding term
/// near 1e-11.
#[test]
#[ignore]
fn l2_imchi4_slack_near_the_rounding_term() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let run = root.join("runs/20261102T201500Z-H100SXM-l1route-L2-imchi4-eps1.5e-9-x1e5-ipm-gpu");
    let opts = DenseOptions {
        threads: 16,
        verbose: true,
        ..DenseOptions::default()
    };
    let out = certify_dense(
        &root.join("ipm/specs/ldos-L2-imchi4-k.json"),
        &root.join("instances/dense/ldos-L2.G.c128"),
        &run.join("y.npy"),
        &opts,
    );
    assert_eq!(out.status(), "certified", "{}", out.status());
    assert_eq!(out.json["correction"]["applied"], serde_json::json!(false));
    let lower = out.json["lambda_min_lower_bound"].as_f64().expect("lower");
    let rounding = out.json["blocks"][0]["slack_parts"]["residual_rounding"]
        .as_f64()
        .expect("rounding");
    eprintln!("lambda_min >= {lower:e}, residual rounding {rounding:e}");
    assert!(lower >= 1.4e-9, "proven lambda_min {lower:e}");
    assert!(rounding <= 1e-11, "rounding term {rounding:e}");
}
