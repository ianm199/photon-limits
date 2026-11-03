use std::path::{Path, PathBuf};

use assertables::*;
use solver::alm::{self, IterRecordSink, Options, Status};
use solver::factors::Factors;
use solver::layout::BlockKind;
use solver::linesearch;
use solver::model;
use solver::operator::{SdpOperator, SparseOperator};
use solver::profile::Profile;
use solver::rng::Rng;
use solver::sdpa;
use solver::types::BlockIdx;

fn inst(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../instances").join(format!("{name}.dat-s"))
}

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("fixtures").join(format!("{name}.dat-s"))
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1.0)
}

fn solve<T: solver::scalar::Real>(path: &Path, complex: bool, opts: &Options) -> (alm::Solution, Vec<String>) {
    let p = sdpa::read(path).unwrap_or_else(|e| unreachable!("{e}"));
    let m = model::build(&p, complex);
    let op = SparseOperator::<T>::new(&m, false).unwrap_or_else(|e| unreachable!("{e}"));
    let mut sink = IterRecordSink::default();
    let sol = alm::solve::<T, _>(&op, opts, &mut sink).unwrap_or_else(|e| unreachable!("{e}"));
    (sol, sink.lines)
}

#[test]
fn sdpa_reader_refuses_bad_input() {
    let p = Path::new("x.dat-s");
    let ok = "1\n1\n2\n1.0\n0 1 1 1 1.0\n1 1 1 2 0.5\n";
    assert_ok!(sdpa::parse(p, ok));
    for bad in [
        "1\n1\n2\n1.0\n0 1 3 1 1.0\n",    // row out of range
        "1\n1\n2\n1.0\n2 1 1 1 1.0\n",    // matrix out of range
        "1\n1\n-2\n1.0\n0 1 1 2 1.0\n",   // LP off-diagonal
        "1\n1\n2\n1.0\n0 1 1 2 1\n0 1 2 1 2\n", // duplicate after symmetrization
        "1\n1\n2\nfoo\n",                  // c not a number
        "1\n1\n2\n1.0\n0 1 1 1 inf\n",     // non-finite
        "0\n1\n2\n",                       // m = 0
        "1\n1\n2\n1.0\n0 1 1\n",           // truncated entry
    ] {
        assert_err!(sdpa::parse(p, bad));
    }
}

#[test]
fn zero_row_with_nonzero_rhs_is_refused() {
    let p = sdpa::parse(Path::new("x"), "2\n1\n2\n1.0 1.0\n0 1 1 1 1.0\n1 1 1 1 1.0\n").unwrap_or_else(|e| unreachable!("{e}"));
    let m = model::build(&p, false);
    assert!(SparseOperator::<f64>::new(&m, false).is_err());
}

#[test]
fn bad_options_are_refused() {
    let p = sdpa::read(&inst("g0-maxeig-real")).unwrap_or_else(|e| unreachable!("{e}"));
    let m = model::build(&p, false);
    let op = SparseOperator::<f64>::new(&m, false).unwrap_or_else(|e| unreachable!("{e}"));
    let mut sink = IterRecordSink::default();
    let opts = Options { time_limit: Some(1.0), deterministic: true, ..Options::default() };
    assert_err!(alm::solve::<f64, _>(&op, &opts, &mut sink));
    let opts = Options { tol: -1.0, ..Options::default() };
    assert_err!(alm::solve::<f64, _>(&op, &opts, &mut sink));
}

#[test]
fn hermitian_block_is_recovered_exactly() {
    let p = sdpa::read(&inst("g0-maxeig-herm")).unwrap_or_else(|e| unreachable!("{e}"));
    let m = model::build(&p, true);
    assert_eq!(m.layout.blocks[0].kind, BlockKind::Herm);
    assert_eq!(m.layout.blocks[0].n, 6);
    let p = sdpa::read(&inst("g0-maxeig-real")).unwrap_or_else(|e| unreachable!("{e}"));
    let m = model::build(&p, true);
    assert_eq!(m.layout.blocks[0].kind, BlockKind::Sym);
    assert_not_empty!(m.conversions[0].note);
}

/// Σ wᵢ⟨Aᵢ, sym(UVᴴ)⟩ = Re⟨U, S(w)V⟩ for the real and Hermitian kernels.
#[test]
fn adjoint_identity_holds() {
    for (path, complex) in [(inst("g0-qcqp-shor"), false), (fixture("phase-50"), true), (fixture("phase-50"), false)] {
        let p = sdpa::read(&path).unwrap_or_else(|e| unreachable!("{e}"));
        let m = model::build(&p, complex);
        let op = SparseOperator::<f64>::new(&m, true).unwrap_or_else(|e| unreachable!("{e}"));
        let mut rng = Rng::new(7);
        let ranks: Vec<usize> = m.layout.blocks.iter().map(|_| 3).collect();
        let u = Factors::<f64>::random(&m.layout, &ranks, &mut rng);
        let v = Factors::<f64>::random(&m.layout, &ranks, &mut rng);
        let w: Vec<f64> = (0..=m.layout.m).map(|_| rng.normal()).collect();
        let mut prof = Profile::default();
        let mut a = vec![0.0; m.layout.m + 1];
        op.apply_a(&u, Some(&v), &mut a, &mut prof);
        let lhs: f64 = a.iter().zip(&w).map(|(x, y)| x * y).sum();
        let mut sv = v.zeros_like();
        op.apply_s(&w, &v, &mut sv, &mut prof);
        let mut su = u.zeros_like();
        op.apply_s(&w, &u, &mut su, &mut prof);
        // sym(UVᴴ) pairs with (⟨U, SV⟩ + ⟨V, SU⟩)/2.
        let rhs = 0.5 * (u.dot(&sv) + v.dot(&su));
        assert_le!(rel(lhs, rhs), 1e-12);
    }
}

/// The complex operator on V equals the embedded real operator on
/// [[Re V, −Im V], [Im V, Re V]].
#[test]
fn complex_matches_embedding() {
    let p = sdpa::read(&fixture("phase-50")).unwrap_or_else(|e| unreachable!("{e}"));
    let mc = model::build(&p, true);
    let mr = model::build(&p, false);
    let oc = SparseOperator::<f64>::new(&mc, false).unwrap_or_else(|e| unreachable!("{e}"));
    let or = SparseOperator::<f64>::new(&mr, false).unwrap_or_else(|e| unreachable!("{e}"));
    let (n, r) = (50, 4);
    let mut rng = Rng::new(11);
    let vc = Factors::<f64>::random(&mc.layout, &[r, 1], &mut rng);
    let mut vr = Factors::<f64>::zeros(&mr.layout, &[2 * r, 1]);
    {
        let src = vc.block(BlockIdx::new(0)).to_vec();
        let dst = vr.block_mut(BlockIdx::new(0));
        for i in 0..n {
            for k in 0..r {
                let (re, im) = (src[2 * (i * r + k)], src[2 * (i * r + k) + 1]);
                dst[i * 2 * r + k] = re;
                dst[i * 2 * r + r + k] = -im;
                dst[(i + n) * 2 * r + k] = im;
                dst[(i + n) * 2 * r + r + k] = re;
            }
        }
    }
    vr.block_mut(BlockIdx::new(1)).copy_from_slice(vc.block(BlockIdx::new(1)));
    let mut prof = Profile::default();
    let (mut ac, mut ar) = (vec![0.0; 52], vec![0.0; 52]);
    oc.apply_a(&vc, None, &mut ac, &mut prof);
    or.apply_a(&vr, None, &mut ar, &mut prof);
    for (x, y) in ac.iter().zip(&ar) {
        assert_le!((x - y).abs(), 1e-11 * (1.0 + y.abs()));
    }
}

#[test]
fn quartic_line_search_finds_the_minimum() {
    let mut rng = Rng::new(3);
    for _ in 0..200 {
        let c = [rng.normal(), rng.normal(), rng.normal(), rng.uniform() + 1e-3];
        let (t, f) = linesearch::argmin(&c, f64::INFINITY);
        let mut best = 0.0f64;
        for k in 0..20000 {
            best = best.min(linesearch::eval(&c, k as f64 * 1e-3));
        }
        assert_le!(f, best + 1e-9);
        assert_ge!(t, 0.0);
    }
}

#[test]
fn g0_known_answers_f64() {
    let opts = Options::default();
    for (name, want, complex) in [
        ("g0-maxeig-real", 3.2068061338948777, false),
        ("g0-maxeig-herm", 4.311033078616926, false),
        ("g0-maxeig-herm", 4.311033078616926, true),
        ("g0-lp-minimax", 2.375, false),
        ("g0-qcqp-shor", 29.836053144644644, false),
    ] {
        let (sol, _) = solve::<f64>(&inst(name), complex, &opts);
        assert_eq!(sol.status, Status::Converged, "{name}");
        assert_le!(rel(sol.last.dual_obj.0, want), 1e-6, "{name}");
        assert_le!(rel(sol.last.primal_obj.0, want), 1e-5, "{name}");
    }
}

#[test]
fn g0_f32_reaches_single_precision_accuracy() {
    let opts = Options { tol: 1e-4, ..Options::default() };
    for (name, want) in [("g0-maxeig-real", 3.2068061338948777), ("g0-qcqp-shor", 29.836053144644644)] {
        let (sol, _) = solve::<f32>(&inst(name), false, &opts);
        assert_le!(rel(sol.last.dual_obj.0, want), 1e-3, "{name}");
    }
}

#[test]
fn deterministic_traces_are_identical() {
    let opts = Options::default();
    let (_, a) = solve::<f64>(&fixture("maxcut-50"), false, &opts);
    let (_, b) = solve::<f64>(&fixture("maxcut-50"), false, &opts);
    assert_not_empty!(a);
    assert_eq!(a, b);
}

#[test]
fn rank_steps_raise_the_rank_when_started_too_low() {
    let opts = Options { rank_factor: 0.2, ..Options::default() };
    let (sol, lines) = solve::<f64>(&fixture("maxcut-50"), false, &opts);
    assert_eq!(sol.status, Status::Converged);
    assert_gt!(sol.last.rank[0], 1);
    assert_any!(lines.iter(), |l: &String| l.contains("\"grew\":true"));
}

#[test]
fn lanczos_agrees_with_dense() {
    let p = sdpa::read(&fixture("phase-50")).unwrap_or_else(|e| unreachable!("{e}"));
    for complex in [false, true] {
        let m = model::build(&p, complex);
        let op = SparseOperator::<f64>::new(&m, false).unwrap_or_else(|e| unreachable!("{e}"));
        let mut rng = Rng::new(5);
        let w: Vec<f64> = (0..=m.layout.m).map(|_| rng.normal()).collect();
        let mut prof = Profile::default();
        let dense = op.min_eig(&w, BlockIdx::new(0), &mut prof).unwrap_or_else(|e| unreachable!("{e}"));
        let lz = solver::eig::min_eig_lanczos(&op, &w, BlockIdx::new(0)).unwrap_or_else(|e| unreachable!("{e}"));
        assert_le!((dense.value - lz.value).abs(), 1e-8 * (1.0 + dense.value.abs()));
        assert_le!(dense.residual, 1e-9);
    }
}

#[test]
fn dense_path_matches_sparse_path() {
    let p = sdpa::read(&fixture("lowloss-2")).unwrap_or_else(|e| unreachable!("{e}"));
    let m = model::build(&p, false);
    let dense = SparseOperator::<f64>::with_dense_min_n(&m, true, 1).unwrap_or_else(|e| unreachable!("{e}"));
    let sparse = SparseOperator::<f64>::with_dense_min_n(&m, true, usize::MAX).unwrap_or_else(|e| unreachable!("{e}"));
    let mut rng = Rng::new(9);
    let u = Factors::<f64>::random(&m.layout, &[4, 1], &mut rng);
    let v = Factors::<f64>::random(&m.layout, &[4, 1], &mut rng);
    let w: Vec<f64> = (0..=m.layout.m).map(|_| rng.normal()).collect();
    let mut prof = Profile::default();
    for cross in [None, Some(&v)] {
        let (mut a, mut b) = (vec![0.0; 3], vec![0.0; 3]);
        dense.apply_a(&u, cross, &mut a, &mut prof);
        sparse.apply_a(&u, cross, &mut b, &mut prof);
        for (x, y) in a.iter().zip(&b) {
            assert_le!((x - y).abs(), 1e-12 * (1.0 + y.abs()));
        }
    }
    let (mut sa, mut sb) = (u.zeros_like(), u.zeros_like());
    dense.apply_s(&w, &u, &mut sa, &mut prof);
    sparse.apply_s(&w, &u, &mut sb, &mut prof);
    for (x, y) in sa.data().iter().zip(sb.data()) {
        assert_le!((x - y).abs(), 1e-12 * (1.0 + y.abs()));
    }
}

#[test]
fn dual_reader_handles_npy_and_text() {
    let npy = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../runs/20261102T003035Z-L4-g1-modeconv-60x96-culorads/y.npy");
    if npy.exists() {
        let y = solver::dualio::read_dual(&npy).unwrap_or_else(|e| unreachable!("{e}"));
        assert_eq!(y.len(), 802);
    }
    let dir = std::env::temp_dir().join(format!("solver-rs-dualio-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap_or_else(|e| unreachable!("{e}"));
    let p = dir.join("y.txt");
    let y = vec![1.5, -2.25e-7, 3.0];
    std::fs::write(&p, solver::certify::format_dual(&y)).unwrap_or_else(|e| unreachable!("{e}"));
    assert_eq!(solver::dualio::read_dual(&p).unwrap_or_else(|e| unreachable!("{e}")), y);
    std::fs::write(&p, "1.0 nan").unwrap_or_else(|e| unreachable!("{e}"));
    assert_err!(solver::dualio::read_dual(&p));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A warm start from a poor dual reaches the known answer, and the
/// predicted certified bound tracks the true optimum from above.
#[test]
fn warm_start_polishes_a_poor_dual() {
    let want = 1302.9643895346196;
    let path = fixture("lowloss-3");
    let p = sdpa::read(&path).unwrap_or_else(|e| unreachable!("{e}"));
    let y0 = vec![2000.0, 0.0];
    let opts = Options {
        warm_y: Some(y0),
        identity: Some(alm::Identity { index: 1, c_nu: p.c[1] }),
        patience: Some(20),
        ..Options::default()
    };
    let (sol, _) = solve::<f64>(&path, false, &opts);
    let best = sol.best.unwrap_or_else(|| unreachable!("no predicted bound"));
    assert_ge!(best.predicted, want * (1.0 - 1e-9));
    assert_le!(rel(best.predicted, want), 1e-5);
}

/// Polishing an already good dual never reports a worse predicted bound.
#[test]
fn polish_keeps_a_good_input() {
    let path = fixture("lowloss-2");
    let p = sdpa::read(&path).unwrap_or_else(|e| unreachable!("{e}"));
    let identity = Some(alm::Identity { index: 1, c_nu: p.c[1] });
    let cold = Options { identity, ..Options::default() };
    let (sol, _) = solve::<f64>(&path, false, &cold);
    let start = sol.best.unwrap_or_else(|| unreachable!("no predicted bound"));
    let warm = Options { identity, warm_y: Some(start.y.clone()), max_outer: 3, ..Options::default() };
    let (sol, _) = solve::<f64>(&path, false, &warm);
    let polished = sol.best.unwrap_or_else(|| unreachable!("no predicted bound"));
    assert_le!(polished.predicted, start.predicted * (1.0 + 1e-12));
}

/// From a converged primal factor alone (λ₀ = 0), least squares on S(λ)V = 0
/// recovers a dual with the known objective and S(λ) ⪰ 0 up to the solve
/// tolerance.
#[test]
fn dual_recovery_from_the_primal_factor() {
    for (name, want) in [("g0-maxeig-real", 3.2068061338948777), ("g0-qcqp-shor", 29.836053144644644)] {
        let p = sdpa::read(&inst(name)).unwrap_or_else(|e| unreachable!("{e}"));
        let m = model::build(&p, false);
        let op = SparseOperator::<f64>::new(&m, true).unwrap_or_else(|e| unreachable!("{e}"));
        let mut sink = IterRecordSink::default();
        let sol = alm::solve::<f64, _>(&op, &Options { tol: 1e-10, ..Options::default() }, &mut sink)
            .unwrap_or_else(|e| unreachable!("{e}"));
        let mut prof = Profile::default();
        let ropts = solver::recover::RecoverOptions { max_iter: 500, tol: 1e-14, shift: 0.0, fixed: Vec::new() };
        let (lambda, stats) = solver::recover::recover_dual(&op, &sol.v, &vec![0.0; m.layout.m], &ropts, &mut prof);
        assert_le!(stats.residual, 1e-8, "{name}");
        let sc = op.scaling();
        let cty: f64 = (0..m.layout.m).map(|i| -sc.obj * lambda[i] / sc.row[i] * p.c[i]).sum();
        assert_le!(rel(cty, want), 1e-7, "{name}");
        let mut w = vec![1.0; m.layout.m + 1];
        for i in 0..m.layout.m {
            w[i + 1] = -lambda[i];
        }
        for b in 0..m.layout.blocks.len() {
            let e = op.min_eig(&w, BlockIdx::new(b), &mut prof).unwrap_or_else(|e| unreachable!("{e}"));
            assert_ge!(sc.obj * e.value, -1e-6, "{name} block {}", b + 1);
        }
    }
}
