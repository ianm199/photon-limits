mod common;

use assertables::{assert_ge, assert_gt, assert_le, assert_starts_with};
use common::*;
use num_rational::BigRational;

fn cases() -> Vec<Case> {
    vec![
        max_eig_dense(),
        block_lp_dense_binding(),
        block_lp_lp_binding(),
        decimal_lp(),
        sparse_pairs(),
    ]
}

/// The invariant: a certified value is never below the true optimum.
fn check_sound(c: &Case, label: &str, y: &[f64]) -> bool {
    let o = run_case(c, y);
    match certified_value(&o) {
        Some(v) => {
            assert_ge!(
                v,
                c.opt.clone(),
                "{} / {label}: certified below optimum; y = {y:?}",
                c.name
            );
            true
        }
        None => {
            assert_starts_with!(o.status(), "refused: ");
            false
        }
    }
}

#[test]
fn known_answers_at_optimal_dual() {
    for c in cases() {
        let o = run_case(&c, &c.y_opt);
        let v = certified_value(&o);
        assert_eq!(o.status(), "certified", "{}: {}", c.name, o.status());
        let v = v.unwrap_or_else(|| BigRational::from_integer(0.into()));
        assert_ge!(v.clone(), c.opt.clone());
        // Tight: within 1e-6 relative of the exact optimum.
        let gap = num_traits::ToPrimitive::to_f64(&(&v - &c.opt)).unwrap_or(f64::INFINITY);
        let rel = gap
            / num_traits::ToPrimitive::to_f64(&c.opt)
                .unwrap_or(1.0)
                .abs()
                .max(1.0);
        eprintln!(
            "{}: certified - optimum = {gap:e} (relative {rel:e})",
            c.name
        );
        assert_le!(rel, 1e-8, "{}: certified {v} too loose", c.name);
    }
}

#[test]
fn decimal_optimum_is_corrected_upward() {
    // 0.3 parses to a binary64 number below 3/10, so y = 0.3 is infeasible
    // for the exact instance and must be corrected.
    let c = decimal_lp();
    let o = run_case(&c, &[0.3]);
    assert_eq!(o.status(), "certified");
    let applied = o
        .json
        .pointer("/correction/applied")
        .and_then(|v| v.as_bool());
    assert_eq!(applied, Some(true));
    assert_ge!(certified_value(&o).unwrap_or_default(), q(3, 10));
}

#[test]
fn feasible_dual_needs_no_correction() {
    for c in cases() {
        let mut y = c.y_opt.clone();
        y[0] += 1e-3;
        let o = run_case(&c, &y);
        assert_eq!(o.status(), "certified", "{}", c.name);
        let applied = o
            .json
            .pointer("/correction/applied")
            .and_then(|v| v.as_bool());
        assert_eq!(applied, Some(false), "{}", c.name);
        assert_eq!(
            o.json["certified_objective"], o.json["raw_objective"],
            "{}",
            c.name
        );
        assert_gt!(certified_value(&o).unwrap_or_default(), c.opt.clone());
    }
}

#[test]
fn planted_bad_duals_never_certify_below_optimum() {
    let mut planted = 0usize;
    let mut certified = 0usize;
    for c in cases() {
        let opt = num_traits::ToPrimitive::to_f64(&c.opt).unwrap_or(1.0);
        let mag = opt.abs().max(1.0);
        let shifts: [(&str, f64); 6] = [
            ("below by 1e-3", -1e-3 * mag),
            ("below by 1e-9", -1e-9 * mag),
            ("below by 1e-14", -1e-14 * mag),
            ("below by 10", -10.0 * mag),
            ("below by 1e6", -1e6 * mag),
            ("one ulp below", 0.0),
        ];
        for (label, s) in shifts {
            let mut y = c.y_opt.clone();
            y[0] = if s == 0.0 { y[0].next_down() } else { y[0] + s };
            planted += 1;
            certified += check_sound(&c, label, &y) as usize;
        }
        // Wrong sign of the whole vector.
        let y: Vec<f64> = c.y_opt.iter().map(|x| -x).collect();
        planted += 1;
        certified += check_sound(&c, "negated", &y) as usize;
        // Random perturbations of every component, magnitudes 1e-15 .. 1.
        let mut rng = Lcg(0x5eed ^ c.name.len() as u64);
        let trials = if c.name == "sparse_pairs" { 6 } else { 30 };
        for t in 0..trials {
            let y: Vec<f64> = c
                .y_opt
                .iter()
                .map(|x| {
                    let e = 10f64.powf(-15.0 * rng.next_f64());
                    x + (2.0 * rng.next_f64() - 1.0) * e * mag
                })
                .collect();
            planted += 1;
            certified += check_sound(&c, &format!("random {t}"), &y) as usize;
        }
        // Huge value in the identity direction.
        let mut y = c.y_opt.clone();
        y[0] = 1e300;
        planted += 1;
        certified += check_sound(&c, "huge", &y) as usize;
    }
    eprintln!("planted bad duals: {planted}, certified (all >= optimum): {certified}");
    assert_ge!(planted, 20);
    assert_gt!(certified, planted / 2);
}

#[test]
fn second_variable_wrong_is_corrected_through_identity_direction() {
    // s far too low violates block 2; the correction raises t instead.
    let c = block_lp_dense_binding();
    for s in [-100.0, -1.3, f64::from_bits(1)] {
        let y = vec![c.y_opt[0], s];
        let certified = check_sound(&c, "s wrong", &y);
        assertables::assert_ge!(u8::from(certified), 1, "s = {s}: expected a certificate");
    }
}

fn refuses(o: &certify::certify::Outcome, needle: &str) {
    assert_starts_with!(o.status(), "refused: ");
    assertables::assert_contains!(o.status(), needle);
    assertables::assert_none!(o.certified.as_ref());
    assert_eq!(
        o.json.get("certified_objective"),
        Some(&serde_json::Value::Null)
    );
}

#[test]
fn refuses_non_finite_duals() {
    let c = max_eig_dense();
    let text = c.sdpa.text();
    let meta = meta_json(&text, 1);
    refuses(
        &run_raw(&text, &meta, "y.txt", b"nan\n"),
        "not a finite decimal",
    );
    refuses(
        &run_raw(&text, &meta, "y.txt", b"inf\n"),
        "not a finite decimal",
    );
    refuses(&run_raw(&text, &meta, "y.txt", b"1e400\n"), "not finite");
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        refuses(
            &run_raw(&text, &meta, "y.npy", &npy_bytes(&[bad])),
            "not finite",
        );
        refuses(
            &run_raw(&text, &meta, "y.mat", &mat_bytes("dual", &[bad])),
            "not finite",
        );
    }
}

#[test]
fn refuses_wrong_length() {
    let c = block_lp_dense_binding();
    let text = c.sdpa.text();
    let meta = meta_json(&text, 1);
    refuses(
        &run_raw(&text, &meta, "y.txt", y_text(&[3.5]).as_bytes()),
        "has 1 entries, m is 2",
    );
    refuses(
        &run_raw(&text, &meta, "y.txt", y_text(&[3.5, 1.0, 2.0]).as_bytes()),
        "has 3 entries",
    );
    refuses(&run_raw(&text, &meta, "y.txt", b""), "has 0 entries");
}

#[test]
fn refuses_bogus_identity_direction() {
    // F_s is the identity on block 2 only: zero on blocks 1 and 3.
    let c = block_lp_dense_binding();
    let text = c.sdpa.text();
    refuses(
        &run_raw(
            &text,
            &meta_json(&text, 2),
            "y.txt",
            y_text(&c.y_opt).as_bytes(),
        ),
        "identity direction claim failed",
    );
    refuses(
        &run_raw(
            &text,
            &meta_json(&text, 0),
            "y.txt",
            y_text(&c.y_opt).as_bytes(),
        ),
        "outside 1..=2",
    );
    refuses(
        &run_raw(
            &text,
            &meta_json(&text, 3),
            "y.txt",
            y_text(&c.y_opt).as_bytes(),
        ),
        "outside 1..=2",
    );

    // F_1 = diag(1, -1): indefinite.
    let s = Sdpa {
        m: 1,
        sizes: vec![2],
        c: vec!["1".into()],
        entries: vec![
            (1, 1, 1, 1, "1".into()),
            (1, 1, 2, 2, "-1".into()),
            (0, 1, 1, 2, "0.5".into()),
        ],
    };
    let t = s.text();
    refuses(
        &run_raw(&t, &meta_json(&t, 1), "y.txt", b"3\n"),
        "identity direction claim failed",
    );

    // c_nu < 0 makes the instance unbounded.
    let mut neg = max_eig_dense().sdpa;
    neg.c = vec!["-1".into()];
    let t = neg.text();
    refuses(&run_raw(&t, &meta_json(&t, 1), "y.txt", b"3.5\n"), "c_nu");
}

#[test]
fn refuses_hash_mismatch_and_missing_hash() {
    let c = max_eig_dense();
    let text = c.sdpa.text();
    let other = decimal_lp().sdpa.text();
    refuses(
        &run_raw(&text, &meta_json(&other, 1), "y.txt", b"3.5\n"),
        "sha256 mismatch",
    );
    let no_hash = "{\"identity_direction_index\": 1, \"sense\": {\"scale\": 1, \"offset\": 0}}";
    refuses(&run_raw(&text, no_hash, "y.txt", b"3.5\n"), "sdpa_sha256");
    let no_sense = format!(
        "{{\"identity_direction_index\": 1, \"sdpa_sha256\": \"{}\"}}",
        sha256_hex(text.as_bytes())
    );
    refuses(&run_raw(&text, &no_sense, "y.txt", b"3.5\n"), "sense");
}

#[test]
fn refuses_malformed_sdpa() {
    let base = max_eig_dense().sdpa;
    let mut dup = base.clone();
    dup.entries.push(dup.entries[0].clone());
    let mut lp_off = decimal_lp().sdpa;
    lp_off.entries.push((0, 1, 1, 2, "1".into()));
    let mut bad_blk = base.clone();
    bad_blk.entries.push((0, 2, 1, 1, "1".into()));
    let mut bad_val = base.clone();
    bad_val.entries.push((0, 1, 1, 2, "nan".into()));
    let mut bad_mat = base.clone();
    bad_mat.entries.push((2, 1, 1, 1, "1".into()));
    let mut short_c = base.clone();
    short_c.m = 2;
    for (s, needle) in [
        (dup, "duplicate entry"),
        (lp_off, "off-diagonal entry"),
        (bad_blk, "block number 2"),
        (bad_val, "not a finite decimal"),
        (bad_mat, "matrix number 2"),
        (short_c, "line"),
    ] {
        let t = s.text();
        refuses(&run_raw(&t, &meta_json(&t, 1), "y.txt", b"3.5\n"), needle);
    }
}

#[test]
fn npy_mat_and_text_agree() {
    let c = block_lp_lp_binding();
    let text = c.sdpa.text();
    let meta = meta_json(&text, 1);
    let mut y = c.y_opt.clone();
    y[0] -= 1e-7;
    let a = run_raw(&text, &meta, "y.txt", y_text(&y).as_bytes());
    let b = run_raw(&text, &meta, "y.npy", &npy_bytes(&y));
    let m = run_raw(&text, &meta, "y.mat", &mat_bytes("dual", &y));
    assert_eq!(a.status(), "certified");
    assert_eq!(certified_value(&a), certified_value(&b));
    assert_eq!(certified_value(&a), certified_value(&m));
    refuses(
        &run_raw(&text, &meta, "y.mat", &mat_bytes("other", &y)),
        "named 'dual'",
    );
}

#[test]
fn negative_scale_gives_lower_physical_bound() {
    let c = decimal_lp();
    let text = c.sdpa.text();
    let meta = format!(
        "{{\"identity_direction_index\": 1, \"sense\": {{\"scale\": -2, \"offset\": \"0.1\"}}, \"sdpa_sha256\": \"{}\"}}",
        sha256_hex(text.as_bytes())
    );
    let o = run_raw(&text, &meta, "y.txt", b"0.3\n");
    assert_eq!(o.status(), "certified");
    assert_eq!(
        o.json
            .get("physical_bound_direction")
            .and_then(|v| v.as_str()),
        Some("lower")
    );
    let pb = o
        .json
        .get("certified_physical_bound")
        .and_then(|v| v.as_f64())
        .unwrap_or(f64::NAN);
    // -2 * (>= 0.3) + 0.1 <= -0.5, rounded down.
    assert_le!(BigRational::from_float(pb).unwrap_or_default(), qd("-0.5"));
}

/// A wrong Cholesky witness can only weaken the bound: with H = M
/// (eigenvalues d/4, smallest -3) and L = 2 I, the residual bound must be at
/// least ||4 I - M||_2 = 7, so -bound <= lambda_min(M).
#[test]
fn wrong_witness_never_overstates() {
    use certify::assemble::LowerCsc;
    use certify::bound::residual_bound;
    let d = [-12i64, 4, 5, 8, 14, 0, -1, 13];
    let n = d.len();
    let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (_, _, i, j, v) in hadamard_entries(0, 1, &d) {
        let x: f64 = v.parse().unwrap_or(f64::NAN);
        cols[i - 1].push((j - 1, x));
    }
    let mut col_ptr = vec![0];
    let (mut row, mut val) = (Vec::new(), Vec::new());
    for c in &mut cols {
        c.sort_by_key(|e| e.0);
        for &(r, x) in c.iter() {
            row.push(r);
            val.push(x);
        }
        col_ptr.push(row.len());
    }
    let h = LowerCsc {
        n,
        col_ptr,
        row,
        val,
    };
    let l = LowerCsc {
        n,
        col_ptr: (0..=n).collect(),
        row: (0..n).collect(),
        val: vec![2.0; n],
    };
    let b = residual_bound(&h, None, &l).unwrap_or(0.0);
    assert_ge!(b, 7.0);
    // A reversed permutation must not help either.
    let rev: Vec<usize> = (0..n).rev().collect();
    let b2 = residual_bound(&h, Some(&rev), &l).unwrap_or(0.0);
    assert_ge!(b2, 7.0);
}
