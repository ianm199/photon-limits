mod common;

use std::process::Command;
use std::time::Instant;

use assertables::{assert_contains, assert_ge, assert_lt};
use common::*;

const BIN: &str = env!("CARGO_BIN_EXE_certify");

fn run_cli(f: &Files) -> (Vec<u8>, i32) {
    let out = Command::new(BIN)
        .args(["--sdpa"])
        .arg(&f.sdpa)
        .arg("--meta")
        .arg(&f.meta)
        .arg("--y")
        .arg(&f.y)
        .output()
        .expect("run certify");
    (out.stdout, out.status.code().unwrap_or(-1))
}

fn files_for(c: &Case, y: &[f64]) -> Files {
    let text = c.sdpa.text();
    write_files(
        &text,
        &meta_json(&text, c.nu),
        "y.txt",
        y_text(y).as_bytes(),
    )
}

#[test]
fn byte_identical_across_runs() {
    for (c, shift) in [
        (block_lp_lp_binding(), -1e-4),
        (sparse_pairs(), -1e-6),
        (decimal_lp(), 0.0),
    ] {
        let mut y = c.y_opt.clone();
        y[0] += shift;
        let f = files_for(&c, &y);
        let (a, ca) = run_cli(&f);
        let (b, cb) = run_cli(&f);
        assert_eq!(ca, 0, "{}", String::from_utf8_lossy(&a));
        assert_eq!(ca, cb);
        assert_eq!(a, b, "{}: output differs between runs", c.name);
    }
    // Refusals are deterministic too.
    let c = max_eig_dense();
    let text = c.sdpa.text();
    let f = write_files(&text, &meta_json(&text, 1), "y.txt", b"nan\n");
    let (a, ca) = run_cli(&f);
    let (b, _) = run_cli(&f);
    assert_eq!(ca, 2);
    assert_eq!(a, b);
}

#[test]
fn output_has_required_fields() {
    let c = block_lp_dense_binding();
    let mut y = c.y_opt.clone();
    y[0] -= 1e-3;
    let (out, code) = run_cli(&files_for(&c, &y));
    assert_eq!(code, 0);
    let v: serde_json::Value = serde_json::from_slice(&out).unwrap_or_default();
    for k in [
        "inputs",
        "m",
        "block_sizes",
        "raw_objective",
        "lambda_min_estimate",
        "lambda_min_lower_bound",
        "delta",
        "d",
        "correction",
        "certified_objective",
        "certified_physical_bound",
        "method",
        "rigor",
        "status",
    ] {
        assertables::assert_some!(v.get(k), "missing {k}");
    }
    for k in ["sdpa_sha256", "meta_sha256", "y_sha256"] {
        assertables::assert_some!(v.pointer(&format!("/inputs/{k}")), "missing inputs.{k}");
    }
}

fn sandwich(result: &std::path::Path, fom: &str) -> (String, i32) {
    let out = Command::new(BIN)
        .args(["sandwich", "--result"])
        .arg(result)
        .args(["--fom", fom])
        .output()
        .expect("run sandwich");
    (
        String::from_utf8_lossy(&out.stdout).into_owned() + &String::from_utf8_lossy(&out.stderr),
        out.status.code().unwrap_or(-1),
    )
}

#[test]
fn sandwich_fails_loudly_above_bound() {
    let c = max_eig_dense();
    let f = files_for(&c, &[3.5 - 1e-6]);
    let (out, code) = run_cli(&f);
    assert_eq!(code, 0);
    let result = f.dir.join("result.json");
    std::fs::write(&result, &out).expect("write result");
    let (msg, code) = sandwich(&result, "3.4");
    assert_eq!(code, 0, "{msg}");
    let (msg, code) = sandwich(&result, "3.5");
    assert_eq!(code, 0, "{msg}");
    let (msg, code) = sandwich(&result, "3.6");
    assert_eq!(code, 3);
    assert_contains!(msg, "VIOLATION");
    // A refused result never sandwiches.
    let g = write_files(
        &c.sdpa.text(),
        &meta_json(&c.sdpa.text(), 1),
        "y.txt",
        b"nan\n",
    );
    let (out, _) = run_cli(&g);
    let refused = g.dir.join("result.json");
    std::fs::write(&refused, &out).expect("write result");
    let (msg, code) = sandwich(&refused, "0");
    assert_eq!(code, 3);
    assert_contains!(msg, "not certified");
}

/// n = 20,022 sparse block (2D grid Laplacian, 141 x 142). Run with
/// `cargo test --release -- --nocapture scale` to see the timing.
#[test]
fn scale_sparse_20k() {
    let (s, lam) = grid_laplacian(141, 142);
    let text = s.text();
    for (label, y) in [("infeasible", lam - 1e-6), ("feasible", lam + 1e-6)] {
        let f = write_files(
            &text,
            &meta_json(&text, 1),
            "y.txt",
            y_text(&[y]).as_bytes(),
        );
        let t0 = Instant::now();
        let (out, code) = run_cli(&f);
        let secs = t0.elapsed().as_secs_f64();
        let v: serde_json::Value = serde_json::from_slice(&out).unwrap_or_default();
        eprintln!(
            "scale n=20022 {label}: {secs:.2} s, status {}, certified {}, closed-form optimum {lam}",
            v["status"], v["certified_objective"]
        );
        assert_eq!(code, 0, "{}", String::from_utf8_lossy(&out));
        let cert = v["certified_objective"].as_f64().unwrap_or(f64::NAN);
        // The closed form is accurate to a few ulps; the certificate's
        // correction margin is far larger.
        assert_ge!(cert, lam * (1.0 + 1e-14));
        assert_lt!(cert - lam, 1e-5);
        assert_lt!(secs, 120.0);
    }
}
