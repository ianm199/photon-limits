use std::path::Path;

use assertables::*;
use faer::c64;
use solver::factors::Factors;
use solver::fdfd::{LdosGeometry, LdosGreen};
use solver::ldos::LdosSdp;
use solver::operator::{SdpOperator, SparseOperator};
use solver::profile::Profile;
use solver::rng::Rng;
use solver::types::BlockIdx;

fn vrel(a: &[f64], b: &[f64]) -> f64 {
    let n: f64 = a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt();
    n / b.iter().map(|y| y * y).sum::<f64>().sqrt().max(1e-300)
}

/// The FDFD-built LDOS operator equals the builder's G4 SDPA file: source
/// scale, row scales, A(UVᵀ), S(w)·V and λ_min.
#[test]
fn ldos_sdp_matches_g4_file() {
    let base = Path::new(env!("CARGO_MANIFEST_DIR")).join("../instances/g4-ldos-L0p5-imchi4");
    let file = base.with_extension("dat-s");
    if !file.exists() {
        eprintln!("skipped: {} not present", file.display());
        return;
    }
    let meta: serde_json::Value =
        serde_json::from_slice(&std::fs::read(base.with_extension("json")).unwrap_or_default()).unwrap_or_default();
    let theta = meta["formulation"]["theta"].as_f64().unwrap_or(f64::NAN);
    let kappa = meta["formulation"]["kappa"].as_f64().unwrap_or(f64::NAN);
    let scale = meta["sense"]["scale"].as_f64().unwrap_or(f64::NAN);
    let green = LdosGreen::build(LdosGeometry::new(20), 128).unwrap_or_else(|e| unreachable!("{e}"));
    eprintln!("scale {} vs file {}", green.scale, scale);
    assert_le!((green.scale - scale).abs(), 1e-12 * scale);
    let op = LdosSdp::new(green, c64::new(5.0, 1e-4), theta, kappa, true).unwrap_or_else(|e| unreachable!("{e}"));
    let p = solver::sdpa::read(&file).unwrap_or_else(|e| unreachable!("{e}"));
    let model = solver::model::build(&p, false);
    let sp = SparseOperator::<f64>::new(&model, true).unwrap_or_else(|e| unreachable!("{e}"));
    let srow = &SdpOperator::<f64>::scaling(&sp).row;
    eprintln!(
        "row scale rel diff {:.2e}, obj {} vs {}",
        vrel(&op.scaling().row, srow),
        op.scaling().obj,
        SdpOperator::<f64>::scaling(&sp).obj
    );
    assert_le!(vrel(&op.scaling().row, srow), 1e-10);
    assert_le!((op.scaling().obj - SdpOperator::<f64>::scaling(&sp).obj).abs(), 1e-10 * op.scaling().obj);
    assert_le!(vrel(op.rhs(), SdpOperator::<f64>::rhs(&sp)), 1e-12);
    let layout = op.layout().clone();
    let mut rng = Rng::new(17);
    let u = Factors::<f64>::random(&layout, &[6], &mut rng);
    let v = Factors::<f64>::random(&layout, &[6], &mut rng);
    let m = layout.m;
    let mut prof = Profile::default();
    for cross in [None, Some(&v)] {
        let (mut a, mut b) = (vec![0.0; m + 1], vec![0.0; m + 1]);
        op.apply_a(&u, cross, &mut a, &mut prof);
        sp.apply_a(&u, cross, &mut b, &mut prof);
        eprintln!("apply_a rel diff {:.2e}", vrel(&a, &b));
        assert_le!(vrel(&a, &b), 1e-10);
    }
    let w: Vec<f64> = (0..=m).map(|_| rng.normal()).collect();
    let (mut sa, mut sb) = (v.zeros_like(), v.zeros_like());
    op.apply_s(&w, &v, &mut sa, &mut prof);
    sp.apply_s(&w, &v, &mut sb, &mut prof);
    eprintln!("apply_s rel diff {:.2e}", vrel(sa.data(), sb.data()));
    assert_le!(vrel(sa.data(), sb.data()), 1e-10);
    let e1 = op.min_eig(&w, BlockIdx::new(0), &mut prof).unwrap_or_else(|e| unreachable!("{e}"));
    let e2 = sp.min_eig(&w, BlockIdx::new(0), &mut prof).unwrap_or_else(|e| unreachable!("{e}"));
    eprintln!("lambda_min {} vs {}", e1.value, e2.value);
    assert_le!((e1.value - e2.value).abs(), 1e-8 * (1.0 + e2.value.abs()));
}
