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
    check_file("g4-ldos-L0p5-imchi4", 20, 1e-4);
}

/// The same at L = 1λ against the G5b dense-form file (1 GB; run with --ignored).
#[test]
#[ignore]
fn ldos_sdp_matches_g5b_l1_file() {
    check_file("g5b-ldos-L1-imchi2", 40, 1e-2);
}

fn check_file(name: &str, l_cells: usize, chi_im: f64) {
    let base = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../instances").join(name);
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
    let green = LdosGreen::build(LdosGeometry::new(l_cells), 128, true).unwrap_or_else(|e| unreachable!("{e}"));
    eprintln!("scale {} vs file {}", green.scale, scale);
    assert_le!((green.scale - scale).abs(), 1e-12 * scale);
    let op = LdosSdp::new(green, c64::new(5.0, chi_im), theta, kappa, true, 4).unwrap_or_else(|e| unreachable!("{e}"));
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

fn read_c128(path: &Path) -> Vec<c64> {
    let b = std::fs::read(path).unwrap_or_default();
    b.chunks_exact(16)
        .map(|c| {
            let f = |s: &[u8]| f64::from_le_bytes(s.try_into().unwrap_or([0; 8]));
            c64::new(f(&c[..8]), f(&c[8..]))
        })
        .collect()
}

/// The FDFD G, E_i and g_src at L = 1λ equal the builder's dense files
/// (instances/dense/ldos-L1.*.c128), which the dense certifier reads.
#[test]
fn fdfd_matches_builder_dense_l1() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../instances/dense");
    if !dir.join("ldos-L1.G.c128").exists() {
        eprintln!("skipped: builder dense L1 files not present");
        return;
    }
    let green = LdosGreen::build(LdosGeometry::new(40), 256, true).unwrap_or_else(|e| unreachable!("{e}"));
    let rel = |a: &[c64], b: &[c64]| {
        let d: f64 = a.iter().zip(b).map(|(x, y)| (x - y).norm_sqr()).sum();
        (d / b.iter().map(|y| y.norm_sqr()).sum::<f64>()).sqrt()
    };
    for (name, ours) in [("G", &green.g), ("Ei", &green.e_i), ("gsrc", &green.g_src)] {
        let theirs = read_c128(&dir.join(format!("ldos-L1.{name}.c128")));
        assert_eq!(theirs.len(), ours.len());
        let r = rel(ours, &theirs);
        eprintln!("{name}: rel diff {r:.2e}");
        assert_le!(r, 1e-12);
    }
}

/// Through the sparse LU, the operator equals the dense-G operator: pixel row
/// scales, A(UVᵀ) and S(w)·V (the normalization row scale is an estimate).
#[test]
fn ldos_lu_matches_dense() {
    let geom = LdosGeometry::new(20);
    let chi = c64::new(5.0, 1e-2);
    let mk = |dense: bool, threads: usize| {
        let g = LdosGreen::build(geom, 128, dense).unwrap_or_else(|e| unreachable!("{e}"));
        LdosSdp::new(g, chi, 0.0, 300.0, true, threads).unwrap_or_else(|e| unreachable!("{e}"))
    };
    let (d, l) = (mk(true, 1), mk(false, 3));
    let (sd, sl) = (&SdpOperator::<f64>::scaling(&d).row, &SdpOperator::<f64>::scaling(&l).row);
    let m = sd.len();
    let pr = vrel(&sl[..m - 1], &sd[..m - 1]);
    eprintln!("pixel row scales {pr:.2e}; normalization estimate / exact {:.4}", sl[m - 1] / sd[m - 1]);
    assert_le!(pr, 1e-12);
    let layout = SdpOperator::<f64>::layout(&d).clone();
    let r = 20;
    let mut rng = Rng::new(7);
    let mut u = Factors::<f64>::zeros(&layout, &[r]);
    for x in u.block_mut(BlockIdx::new(0)) {
        *x = rng.normal();
    }
    // Compare unscaled outputs: rescale by each operator's row scales.
    let (mut ad, mut al) = (vec![0.0; m + 1], vec![0.0; m + 1]);
    let mut prof = Profile::default();
    d.apply_a(&u, None, &mut ad, &mut prof);
    l.apply_a(&u, None, &mut al, &mut prof);
    let un = |a: &[f64], s: &[f64]| (0..m).map(|i| a[i + 1] * s[i]).collect::<Vec<_>>();
    let ra = vrel(&un(&al, sl), &un(&ad, sd));
    eprintln!("apply_a lu vs dense {ra:.2e}");
    assert_le!(ra, 1e-12);
    let mut w = vec![0.0; m + 1];
    w[0] = 1.0;
    for (i, x) in w.iter_mut().enumerate().skip(1) {
        *x = rng.normal() * sd[i - 1];
    }
    let wl: Vec<f64> = (0..=m).map(|i| if i == 0 { 1.0 } else { w[i] / sd[i - 1] * sl[i - 1] }).collect();
    let (mut od, mut ol) = (u.zeros_like(), u.zeros_like());
    d.apply_s(&w, &u, &mut od, &mut prof);
    l.apply_s(&wl, &u, &mut ol, &mut prof);
    let rs = vrel(ol.block(BlockIdx::new(0)), od.block(BlockIdx::new(0)));
    eprintln!("apply_s lu vs dense {rs:.2e}");
    assert_le!(rs, 1e-12);
}

/// Reciprocity: G is complex symmetric on the design region.
#[test]
fn fdfd_g_is_complex_symmetric() {
    let green = LdosGreen::build(LdosGeometry::new(40), 256, true).unwrap_or_else(|e| unreachable!("{e}"));
    let n = green.n;
    let (mut d, mut a) = (0.0f64, 0.0f64);
    for i in 0..n {
        for j in 0..i {
            d = d.max((green.g[i * n + j] - green.g[j * n + i]).norm());
            a = a.max(green.g[i * n + j].norm());
        }
    }
    eprintln!("max |G - G^T| / max |G| = {:.2e}", d / a);
    assert_le!(d / a, 1e-12);
}
