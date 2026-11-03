use std::path::{Path, PathBuf};

use assertables::*;
use faer::c64;
use solver::green::{GreenData, GreenOp, read_c64};
use solver::rng::Rng;

fn dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures/green/n60")
}

fn rel(a: &[c64], b: &[c64]) -> f64 {
    let num: f64 = a.iter().zip(b).map(|(x, y)| (x - y).norm_sqr()).sum::<f64>().sqrt();
    let den: f64 = b.iter().map(|y| y.norm_sqr()).sum::<f64>().sqrt();
    num / den.max(1e-300)
}

fn matvec(m: &[c64], rows: usize, cols: usize, x: &[c64], transpose: bool) -> Vec<c64> {
    if transpose {
        (0..cols).map(|j| (0..rows).map(|i| m[i * cols + j] * x[i]).sum()).collect()
    } else {
        (0..rows).map(|i| (0..cols).map(|j| m[i * cols + j] * x[j]).sum()).collect()
    }
}

/// The matrix-free operator reproduces the builder's dense Schur complements.
#[test]
fn matrix_free_matches_dense_g1() {
    let d = dir();
    let data = GreenData::load(&d).unwrap_or_else(|e| unreachable!("{e}"));
    let op = GreenOp::new(data).unwrap_or_else(|e| unreachable!("{e}"));
    let (nd, nt) = (op.n_design(), op.n_target());
    let gd = read_c64(&d.join("G_design.bin"), nd * nd).unwrap_or_else(|e| unreachable!("{e}"));
    let gt = read_c64(&d.join("G_target.bin"), nt * nd).unwrap_or_else(|e| unreachable!("{e}"));
    let bd = read_c64(&d.join("b_design.bin"), nd).unwrap_or_else(|e| unreachable!("{e}"));
    let bt = read_c64(&d.join("b_target.bin"), nt).unwrap_or_else(|e| unreachable!("{e}"));
    assert_le!(rel(&op.bd, &bd), 1e-12);
    assert_le!(rel(&op.bt, &bt), 1e-12);
    let mut rng = Rng::new(42);
    for _ in 0..3 {
        let w: Vec<c64> = (0..nd).map(|_| c64::new(rng.normal(), rng.normal())).collect();
        let (fd, ft) = op.forward(&w).unwrap_or_else(|e| unreachable!("{e}"));
        eprintln!("forward err {:.2e} {:.2e}", rel(&fd, &matvec(&gd, nd, nd, &w, false)), rel(&ft, &matvec(&gt, nt, nd, &w, false)));
        assert_le!(rel(&fd, &matvec(&gd, nd, nd, &w, false)), 1e-12);
        assert_le!(rel(&ft, &matvec(&gt, nt, nd, &w, false)), 1e-12);
        let b: Vec<c64> = (0..nt).map(|_| c64::new(rng.normal(), rng.normal())).collect();
        let adj = op.adjoint(&w, &b).unwrap_or_else(|e| unreachable!("{e}"));
        let want: Vec<c64> = matvec(&gd, nd, nd, &w, true)
            .iter()
            .zip(matvec(&gt, nt, nd, &b, true))
            .map(|(x, y)| x + y)
            .collect();
        assert_le!(rel(&adj, &want), 1e-12);
    }
}

/// The GMRES background path agrees with the dense LU path.
#[test]
fn gmres_matches_lu() {
    let data = GreenData::load(&dir()).unwrap_or_else(|e| unreachable!("{e}"));
    let lu = GreenOp::new(data.clone()).unwrap_or_else(|e| unreachable!("{e}"));
    let gm = GreenOp::with_lu_max(data, 0).unwrap_or_else(|e| unreachable!("{e}"));
    assert!(lu.uses_lu() && !gm.uses_lu());
    assert_le!(rel(&gm.bd, &lu.bd), 1e-11);
    let mut rng = Rng::new(7);
    let w: Vec<c64> = (0..lu.n_design()).map(|_| c64::new(rng.normal(), rng.normal())).collect();
    let (a, _) = lu.forward(&w).unwrap_or_else(|e| unreachable!("{e}"));
    let _ = gm.take_stats();
    let (b, _) = gm.forward(&w).unwrap_or_else(|e| unreachable!("{e}"));
    let st = gm.take_stats();
    eprintln!("gmres iterations per solve: {}, rel diff {:.2e}", st.gmres_iters, rel(&b, &a));
    assert_le!(rel(&b, &a), 1e-11);
}

/// The matrix-free SDP equals the builder's SDPA file on G1: row scales,
/// A(UVᵀ) and S(w)·V for random factors.
#[test]
fn green_sdp_matches_sdpa_file() {
    use solver::factors::Factors;
    use solver::green_op::GreenSdp;
    use solver::operator::{SdpOperator, SparseOperator};
    use solver::profile::Profile;
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../instances/g1-modeconv-60x96.dat-s");
    if !file.exists() {
        eprintln!("skipped: {} not present", file.display());
        return;
    }
    let p = solver::sdpa::read(&file).unwrap_or_else(|e| unreachable!("{e}"));
    let model = solver::model::build(&p, false);
    let sp = SparseOperator::<f64>::new(&model, true).unwrap_or_else(|e| unreachable!("{e}"));
    let g = GreenOp::new(GreenData::load(&dir()).unwrap_or_else(|e| unreachable!("{e}"))).unwrap_or_else(|e| unreachable!("{e}"));
    let gs = GreenSdp::new(g, true, 10_000).unwrap_or_else(|e| unreachable!("{e}"));
    let vrel = |a: &[f64], b: &[f64]| {
        let n: f64 = a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt();
        n / b.iter().map(|y| y * y).sum::<f64>().sqrt().max(1e-300)
    };
    let srow = &SdpOperator::<f64>::scaling(&sp).row;
    let grow = &gs.scaling().row;
    eprintln!("row scale rel diff {:.2e}, obj {} vs {}", vrel(grow, srow), gs.scaling().obj, SdpOperator::<f64>::scaling(&sp).obj);
    assert_le!(vrel(grow, srow), 1e-10);
    assert_le!((gs.scaling().obj - SdpOperator::<f64>::scaling(&sp).obj).abs(), 1e-10 * gs.scaling().obj);
    assert_le!(vrel(gs.rhs(), SdpOperator::<f64>::rhs(&sp)), 1e-12);
    let mut rng = Rng::new(3);
    let layout = gs.layout().clone();
    let u = Factors::<f64>::random(&layout, &[5, 1], &mut rng);
    let v = Factors::<f64>::random(&layout, &[5, 1], &mut rng);
    let m = layout.m;
    let mut prof = Profile::default();
    for cross in [None, Some(&v)] {
        let (mut a, mut b) = (vec![0.0; m + 1], vec![0.0; m + 1]);
        gs.apply_a(&u, cross, &mut a, &mut prof);
        sp.apply_a(&u, cross, &mut b, &mut prof);
        eprintln!("apply_a rel diff {:.2e}", vrel(&a, &b));
        assert_le!(vrel(&a, &b), 1e-10);
    }
    let w: Vec<f64> = (0..=m).map(|_| rng.normal()).collect();
    let (mut sa, mut sb) = (v.zeros_like(), v.zeros_like());
    gs.apply_s(&w, &v, &mut sa, &mut prof);
    sp.apply_s(&w, &v, &mut sb, &mut prof);
    eprintln!("apply_s rel diff {:.2e}", vrel(sa.data(), sb.data()));
    assert_le!(vrel(sa.data(), sb.data()), 1e-10);
    let e1 = gs.min_eig(&w, solver::types::BlockIdx::new(0), &mut prof).unwrap_or_else(|e| unreachable!("{e}"));
    let e2 = sp.min_eig(&w, solver::types::BlockIdx::new(0), &mut prof).unwrap_or_else(|e| unreachable!("{e}"));
    eprintln!("lambda_min {} vs {}", e1.value, e2.value);
    assert_le!((e1.value - e2.value).abs(), 1e-8 * (1.0 + e2.value.abs()));
}
