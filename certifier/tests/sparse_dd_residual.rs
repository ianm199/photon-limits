//! The double-double residual against exact rational arithmetic: for random
//! witnesses X = X_hi + X_lo, D = D_hi + D_lo and matrices H, every computed
//! entry of X D X^H - P H P^T must lie within its error bound of the exact
//! entry, and every entry left out must be exactly zero.

#![allow(clippy::needless_range_loop)]

use std::collections::HashMap;

use assertables::assert_le;
use certify::exact::rat;
use certify::sparse_bound::{HermCsc, WitnessDd, residual_bound_dd, residual_entries_dd};
use faer::c64;
use num_rational::BigRational;
use num_traits::{Signed, Zero};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn sym(&mut self) -> f64 {
        2.0 * self.next() - 1.0
    }
}

type Cq = (BigRational, BigRational);

fn cq(z: c64) -> Cq {
    (rat(z.re).unwrap(), rat(z.im).unwrap())
}
fn cadd(a: &Cq, b: &Cq) -> Cq {
    (&a.0 + &b.0, &a.1 + &b.1)
}
fn cmul(a: &Cq, b: &Cq) -> Cq {
    (&a.0 * &b.0 - &a.1 * &b.1, &a.0 * &b.1 + &a.1 * &b.0)
}
fn conj(a: &Cq) -> Cq {
    (a.0.clone(), -a.1.clone())
}

struct Case {
    h: HermCsc,
    w: WitnessDd,
}

/// Random case of size n. `lo_rel` scales the low parts against the high
/// parts (1e-16 is a normalized double-double; 0.5 is adversarial).
/// `near` makes H close to the permuted X D X^H so the residual is small.
fn make(seed: u64, n: usize, density: f64, lo_rel: f64, near: bool) -> Case {
    let mut g = Lcg(seed);
    // X strict lower pattern and values (permuted ordering).
    let mut col_ptr = vec![0usize];
    let mut row = Vec::new();
    let mut xv = Vec::new();
    let mut xl = Vec::new();
    for j in 0..n {
        for i in j + 1..n {
            if g.next() < density {
                row.push(i);
                let mag = 10f64.powf(3.0 * g.sym());
                let z = c64::new(mag * g.sym(), mag * g.sym());
                xv.push(z);
                xl.push(c64::new(lo_rel * z.re * g.sym(), lo_rel * z.im * g.sym()));
            }
        }
        col_ptr.push(row.len());
    }
    let d: Vec<f64> = (0..n)
        .map(|_| 10f64.powf(4.0 * g.sym()) * g.sym())
        .collect();
    let d_lo: Vec<f64> = d.iter().map(|&x| lo_rel * x * g.sym()).collect();
    // Random permutation inv_perm[old] = new.
    let mut fwd: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        let k = (g.next() * (i + 1) as f64) as usize % (i + 1);
        fwd.swap(i, k);
    }
    let mut inv = vec![0usize; n];
    for (new, &old) in fwd.iter().enumerate() {
        inv[old] = new;
    }
    let x = HermCsc {
        n,
        col_ptr,
        row,
        val: xv,
    };
    // H in the original ordering (lower triangle, diagonal first).
    let mut dense = vec![vec![c64::new(0.0, 0.0); n]; n];
    if near {
        // fl(X_hi D_hi X_hi^H) in the permuted ordering, perturbed.
        let mut xd = vec![vec![c64::new(0.0, 0.0); n]; n];
        for j in 0..n {
            xd[j][j] = c64::new(1.0, 0.0);
            for q in x.col_ptr[j]..x.col_ptr[j + 1] {
                xd[x.row[q]][j] = x.val[q];
            }
        }
        for i in 0..n {
            for j in 0..=i {
                let mut s = c64::new(0.0, 0.0);
                for k in 0..=j {
                    s += xd[i][k] * d[k] * xd[j][k].conj();
                }
                dense[fwd[i]][fwd[j]] = s * (1.0 + 1e-12 * g.sym());
            }
        }
    } else {
        for i in 0..n {
            for j in 0..=i {
                if i == j || g.next() < density {
                    dense[fwd[i]][fwd[j]] = c64::new(g.sym(), if i == j { 0.0 } else { g.sym() });
                }
            }
        }
    }
    let mut hc = vec![0usize];
    let mut hr = Vec::new();
    let mut hv = Vec::new();
    for c in 0..n {
        // diagonal first, then rows below
        for r in c..n {
            let (a, b) = if r >= c { (r, c) } else { (c, r) };
            let mut v = if fwd.iter().position(|&o| o == a).unwrap()
                >= fwd.iter().position(|&o| o == b).unwrap()
            {
                dense[a][b]
            } else {
                dense[b][a].conj()
            };
            if r == c {
                v.im = 0.0;
            }
            if r == c || v != c64::new(0.0, 0.0) {
                hr.push(r);
                hv.push(v);
            }
        }
        hc.push(hr.len());
    }
    let h = HermCsc {
        n,
        col_ptr: hc,
        row: hr,
        val: hv,
    };
    Case {
        h,
        w: WitnessDd {
            x,
            x_lo: xl,
            d,
            d_lo,
            inv_perm: inv,
        },
    }
}

/// Exact lower entries (permuted ordering) of X D X^H - P H P^T.
fn exact(c: &Case) -> HashMap<(usize, usize), Cq> {
    let n = c.h.n;
    let w = &c.w;
    let mut xe: Vec<HashMap<usize, Cq>> = vec![HashMap::new(); n]; // row -> (col -> x)
    for j in 0..n {
        xe[j].insert(j, (rat(1.0).unwrap(), BigRational::zero()));
        for q in w.x.col_ptr[j]..w.x.col_ptr[j + 1] {
            xe[w.x.row[q]].insert(j, cadd(&cq(w.x.val[q]), &cq(w.x_lo[q])));
        }
    }
    let dq: Vec<BigRational> = (0..n)
        .map(|k| rat(w.d[k]).unwrap() + rat(w.d_lo[k]).unwrap())
        .collect();
    let mut out: HashMap<(usize, usize), Cq> = HashMap::new();
    for i in 0..n {
        for j in 0..=i {
            let mut s: Cq = (BigRational::zero(), BigRational::zero());
            for (k, xik) in &xe[i] {
                if let Some(xjk) = xe[j].get(k) {
                    let t = cmul(xik, &conj(xjk));
                    s = cadd(&s, &(&t.0 * &dq[*k], &t.1 * &dq[*k]));
                }
            }
            if !s.0.is_zero() || !s.1.is_zero() {
                out.insert((i, j), s);
            }
        }
    }
    for c0 in 0..n {
        for q in c.h.col_ptr[c0]..c.h.col_ptr[c0 + 1] {
            let r0 = c.h.row[q];
            let (pr, pc) = (w.inv_perm[r0], w.inv_perm[c0]);
            let v = if pr >= pc {
                cq(c.h.val[q])
            } else {
                conj(&cq(c.h.val[q]))
            };
            let key = (pr.max(pc), pr.min(pc));
            let e = out
                .entry(key)
                .or_insert((BigRational::zero(), BigRational::zero()));
            *e = (&e.0 - &v.0, &e.1 - &v.1);
        }
    }
    out
}

fn check(c: &Case) {
    let ent = residual_entries_dd(&c.h, &c.w, 3).expect("residual");
    let ex = exact(c);
    let mut seen = HashMap::new();
    for e in &ent {
        seen.insert((e.i, e.j), ());
        let z = (BigRational::zero(), BigRational::zero());
        let r = ex.get(&(e.i, e.j)).unwrap_or(&z);
        let mut dre = r.0.clone() - rat(e.re).unwrap();
        let mut dim = r.1.clone() - rat(e.im).unwrap();
        if e.i == e.j {
            dim = BigRational::zero() - rat(0.0).unwrap() + (r.1.clone() - rat(e.im).unwrap());
        }
        dre = dre.abs();
        dim = dim.abs();
        let tot = dre + dim;
        assert!(
            tot <= rat(e.err).unwrap(),
            "entry ({}, {}): error {} above its bound {:e}",
            e.i,
            e.j,
            num_traits::ToPrimitive::to_f64(&tot).unwrap_or(f64::NAN),
            e.err
        );
    }
    for (k, v) in &ex {
        if !seen.contains_key(k) {
            assert!(
                v.0.is_zero() && v.1.is_zero(),
                "entry {k:?} left out but nonzero"
            );
        }
    }
}

#[test]
fn dd_residual_entries_within_their_bounds() {
    let mut cases = 0;
    for seed in 0..12u64 {
        for &(lo, near) in &[(1e-16, true), (1e-16, false), (0.5, true), (0.0, true)] {
            let n = 8 + (seed as usize % 5) * 4;
            check(&make(seed * 7 + 1, n, 0.35, lo, near));
            cases += 1;
        }
    }
    assert_le!(48, cases);
}

#[test]
fn dd_residual_bound_detects_a_wrong_low_part() {
    // A witness that factors H exactly in double-double, then one low part
    // changed: the residual bound must reflect the change.
    let c = make(99, 16, 0.4, 1e-16, true);
    let h0 = residual_bound_dd(&c.h, &c.w, 2).expect("bound");
    let mut c2 = make(99, 16, 0.4, 1e-16, true);
    let q = c2.w.x.val.len() / 2;
    c2.w.x_lo[q] = c64::new(c2.w.x.val[q].re * 1e-6, 0.0);
    let h1 = residual_bound_dd(&c2.h, &c2.w, 2).expect("bound");
    assert!(h1 > h0, "changed low part not seen: {h0:e} vs {h1:e}");
    check(&c2);
}

/// Largest |R_exact - R~|_1 - err over the computed entries; negative when
/// every entry is inside its bound.
fn max_excess(c: &Case) -> f64 {
    let ent = residual_entries_dd(&c.h, &c.w, 2).expect("residual");
    let ex = exact(c);
    let z = (BigRational::zero(), BigRational::zero());
    let mut worst = f64::NEG_INFINITY;
    for e in &ent {
        let r = ex.get(&(e.i, e.j)).unwrap_or(&z);
        let tot =
            (r.0.clone() - rat(e.re).unwrap()).abs() + (r.1.clone() - rat(e.im).unwrap()).abs();
        let d = tot - rat(e.err).unwrap();
        worst = worst.max(num_traits::ToPrimitive::to_f64(&d).unwrap_or(f64::NAN));
    }
    worst
}

/// A witness with the given strict lower entries (row, col, hi, lo), pivots
/// and identity permutation, against H = diag(h_diag).
fn handmade(n: usize, xs: &[(usize, usize, c64, c64)], d: &[(f64, f64)], h_diag: &[f64]) -> Case {
    let mut cols: Vec<Vec<(usize, c64, c64)>> = vec![Vec::new(); n];
    for &(i, j, h, l) in xs {
        cols[j].push((i, h, l));
    }
    let mut col_ptr = vec![0usize];
    let (mut row, mut xv, mut xl) = (Vec::new(), Vec::new(), Vec::new());
    for c in cols.iter_mut() {
        c.sort_by_key(|t| t.0);
        for &(i, h, l) in c.iter() {
            row.push(i);
            xv.push(h);
            xl.push(l);
        }
        col_ptr.push(row.len());
    }
    Case {
        h: HermCsc {
            n,
            col_ptr: (0..=n).collect(),
            row: (0..n).collect(),
            val: h_diag.iter().map(|&v| c64::new(v, 0.0)).collect(),
        },
        w: WitnessDd {
            x: HermCsc {
                n,
                col_ptr,
                row,
                val: xv,
            },
            x_lo: xl,
            d: d.iter().map(|p| p.0).collect(),
            d_lo: d.iter().map(|p| p.1).collect(),
            inv_perm: (0..n).collect(),
        },
    }
}

#[test]
fn dd_residual_low_parts_larger_than_high_parts() {
    // The derivation assumes nothing about the pairs: low parts above the
    // high parts, and high parts that are zero with nonzero low parts.
    for seed in 0..8u64 {
        for &lo in &[3.0, 1e3] {
            check(&make(seed * 13 + 5, 10 + seed as usize, 0.4, lo, true));
            check(&make(seed * 13 + 6, 10 + seed as usize, 0.4, lo, false));
        }
        let mut c = make(seed * 13 + 7, 12, 0.4, 1e-16, false);
        for q in (0..c.w.x.val.len()).step_by(2) {
            c.w.x_lo[q] = c.w.x.val[q];
            c.w.x.val[q] = c64::new(0.0, 0.0);
        }
        for k in (0..c.w.d.len()).step_by(3) {
            c.w.d_lo[k] = c.w.d[k];
            c.w.d[k] = 0.0;
        }
        check(&c);
    }
}

#[test]
fn dd_residual_extreme_but_normal_scales() {
    // Growth far beyond any real witness: factor entries near 1e130, pivots
    // near 1e-150 and 1e-100, so every two-factor product stays normal.
    for seed in 0..6u64 {
        for &(sx, sd) in &[(1e130, 1e-150), (1e-100, 1e-100), (1e60, 1e100)] {
            let mut c = make(seed * 17 + 3, 10, 0.45, 1e-16, false);
            for v in c.w.x.val.iter_mut().chain(c.w.x_lo.iter_mut()) {
                *v *= sx;
            }
            for v in c.w.d.iter_mut().chain(c.w.d_lo.iter_mut()) {
                *v *= sd;
            }
            check(&c);
        }
    }
}

#[test]
fn dd_residual_refuses_out_of_range_witnesses() {
    let base = || make(3, 10, 0.5, 1e-16, true);
    let refused = |c: &Case| residual_entries_dd(&c.h, &c.w, 2).is_err();
    for bad in [f64::NAN, f64::INFINITY, -f64::INFINITY, 1e280, -2e300] {
        let mut c = base();
        c.w.d[4] = bad;
        assert!(refused(&c), "d = {bad}");
        let mut c = base();
        c.w.d_lo[4] = bad;
        assert!(refused(&c), "d_lo = {bad}");
        let mut c = base();
        c.w.x.val[2].im = bad;
        assert!(refused(&c), "x = {bad}");
        let mut c = base();
        c.w.x_lo[2].re = bad;
        assert!(refused(&c), "x_lo = {bad}");
        let mut c = base();
        c.h.val[1].re = bad;
        assert!(refused(&c), "h = {bad}");
    }
    // Lengths that do not match the pattern.
    let mut c = base();
    c.w.x_lo.pop();
    assert!(refused(&c));
    let mut c = base();
    c.w.d_lo.pop();
    assert!(refused(&c));
    // A factor entry on or above the diagonal, out of range, or unsorted.
    let mut c = base();
    let q = c.w.x.col_ptr[1];
    c.w.x.row[q] = 1;
    assert!(refused(&c));
    let mut c = base();
    let q = c.w.x.col_ptr[1];
    c.w.x.row[q] = 10;
    assert!(refused(&c));
    let mut c = base();
    let (a, b) = (c.w.x.col_ptr[0], c.w.x.col_ptr[1]);
    assert!(b - a >= 2, "case needs two entries in column 0");
    c.w.x.row.swap(a, a + 1);
    assert!(refused(&c));
}

#[test]
fn dd_residual_refuses_overflow_inside_the_products() {
    // Each input is below the cap, but q = d conj(x) passes 2^996 (where the
    // split overflows) or x q overflows: refused, never a finite wrong value.
    let one = c64::new(1.0, 0.0);
    let z = c64::new(0.0, 0.0);
    for &(x10, x20, d0) in &[
        (1e20, 1.0, 1e279),
        (1e150, 1e200, 1e100),
        (1e5, 1e279, 1e279),
    ] {
        let c = handmade(
            3,
            &[(1, 0, one * x10, z), (2, 0, one * x20, z)],
            &[(d0, 0.0), (1.0, 0.0), (1.0, 0.0)],
            &[0.0, 0.0, 0.0],
        );
        assert!(
            residual_entries_dd(&c.h, &c.w, 1).is_err(),
            "x10 {x10:e} x20 {x20:e} d0 {d0:e} accepted"
        );
    }
}

#[test]
fn dd_residual_bound_sees_a_witness_for_a_different_matrix() {
    // X, D and H are small integers, so X D X^H = H exactly and R = 0. Then
    // H changes by eps in one entry: ||R||_2 = eps, and the bound must cover it.
    let n = 6;
    let one = c64::new(1.0, 0.0);
    let z = c64::new(0.0, 0.0);
    let xs = [
        (1, 0, c64::new(2.0, -1.0), z),
        (3, 0, c64::new(-1.0, 3.0), z),
        (2, 1, c64::new(1.0, 1.0), z),
        (3, 1, c64::new(0.0, -2.0), z),
        (3, 2, one, z),
        (5, 3, c64::new(-3.0, 0.0), z),
        (5, 4, c64::new(1.0, -1.0), z),
    ];
    let d = [
        (2.0, 0.0),
        (-1.0, 0.0),
        (3.0, 0.0),
        (1.0, 0.0),
        (-2.0, 0.0),
        (4.0, 0.0),
    ];
    let mut dense = vec![vec![c64::new(0.0, 0.0); n]; n];
    let mut xd = vec![vec![c64::new(0.0, 0.0); n]; n];
    for i in 0..n {
        xd[i][i] = one;
    }
    for &(i, j, v, _) in &xs {
        xd[i][j] = v;
    }
    for i in 0..n {
        for j in 0..=i {
            for k in 0..=j {
                dense[i][j] += xd[i][k] * d[k].0 * xd[j][k].conj();
            }
        }
    }
    let build = |eps_at: Option<(usize, usize, f64)>| -> Case {
        let mut c = handmade(n, &xs, &d, &vec![0.0; n]);
        let (mut hc, mut hr, mut hv) = (vec![0usize], Vec::new(), Vec::new());
        for j in 0..n {
            for i in j..n {
                let mut v = dense[i][j];
                if let Some((a, b, e)) = eps_at
                    && (a, b) == (i, j)
                {
                    v.re += e;
                }
                if i == j || v != c64::new(0.0, 0.0) {
                    hr.push(i);
                    hv.push(v);
                }
            }
            hc.push(hr.len());
        }
        c.h = HermCsc {
            n,
            col_ptr: hc,
            row: hr,
            val: hv,
        };
        c
    };
    let exact_case = build(None);
    check(&exact_case);
    let r0 = residual_bound_dd(&exact_case.h, &exact_case.w, 1).expect("bound");
    assert_le!(r0, 1e-20);
    for &(a, b) in &[(0usize, 0usize), (3, 1), (5, 2), (4, 4)] {
        // Powers of two, so H + eps is exact for entries below 2^6.
        for &eps in &[2f64.powi(-45), 2f64.powi(-30), 2f64.powi(-10)] {
            let c = build(Some((a, b, eps)));
            check(&c);
            let r = residual_bound_dd(&c.h, &c.w, 1).expect("bound");
            assert!(
                r >= eps,
                "({a}, {b}) eps {eps:e}: bound {r:e} below the true norm"
            );
            assert_le!(r, 4.0 * eps);
        }
    }
}

#[test]
fn dd_negatives_match_the_exact_sign_of_each_pivot() {
    let sub = f64::from_bits(1);
    let pairs = [
        (1.0, -1.0),
        (1.0, -1.0 - f64::EPSILON),
        (-1.0, 1.0 + f64::EPSILON),
        (sub, -2.0 * sub),
        (-sub, sub),
        (3.0 * sub, -sub),
        (0.0, -0.0),
        (-0.0, 0.0),
        (1e-300, -1e-300),
        (1e-300, -1.0000000000000002e-300),
        (0.0, -sub),
        (f64::NAN, 1.0),
    ];
    let n = pairs.len();
    let w = WitnessDd {
        x: HermCsc {
            n,
            col_ptr: vec![0; n + 1],
            row: Vec::new(),
            val: Vec::new(),
        },
        x_lo: Vec::new(),
        d: pairs.iter().map(|p| p.0).collect(),
        d_lo: pairs.iter().map(|p| p.1).collect(),
        inv_perm: (0..n).collect(),
    };
    let expect = pairs
        .iter()
        .filter(|&&(h, l)| h.is_nan() || rat(h).unwrap() + rat(l).unwrap() < BigRational::zero())
        .count();
    assert_eq!(w.negatives(), expect);
}

#[test]
fn dd_residual_underflow_inside_a_factor_stays_within_its_bound() {
    // When q = d_k conj(x_jk) or a product in b underflows, its error of a
    // few 2^-1074 is multiplied by x_ik (up to 1e280). Every entry must still
    // be inside its bound, checked in exact arithmetic.
    let z = c64::new(0.0, 0.0);
    let mut worst = f64::NEG_INFINITY;
    let mut g = Lcg(11);
    for t in 0..192 {
        let x10 = c64::new(3e-10 * (1.0 + g.next()), -2e-10 * g.next());
        let x20 = c64::new(9e279 * g.sym(), 9e279 * g.sym());
        let d0 = 7e-301 * (1.0 + g.next());
        // Low parts that put b and the omitted dl conj(xl) near underflow too.
        let (x10l, x20l, d0l) = match t % 3 {
            0 => (z, z, 0.0),
            1 => (c64::new(1e-26 * g.sym(), 1e-26 * g.sym()), c64::new(9e263 * g.sym(), 0.0), 0.0),
            _ => (z, c64::new(9e263 * g.sym(), 9e263 * g.sym()), 3e-317 * g.sym()),
        };
        let c = handmade(
            3,
            &[(1, 0, x10, x10l), (2, 0, x20, x20l)],
            &[(d0, d0l), (1.0, 0.0), (1.0, 0.0)],
            &[0.0, 0.0, 0.0],
        );
        check(&c);
        worst = worst.max(max_excess(&c));
    }
    eprintln!("largest excess over the entry bound: {worst:e}");
    assert_le!(worst, 0.0);
}

#[test]
fn dd_residual_refuses_a_repeated_permutation_index() {
    let mut c = make(5, 12, 0.4, 1e-16, true);
    let n = c.w.inv_perm.len();
    c.w.inv_perm[n - 1] = c.w.inv_perm[0];
    assert!(residual_entries_dd(&c.h, &c.w, 2).is_err());
    c.w.inv_perm[n - 1] = n;
    assert!(residual_entries_dd(&c.h, &c.w, 2).is_err());
    c.w.inv_perm.pop();
    assert!(residual_entries_dd(&c.h, &c.w, 2).is_err());
}

#[test]
fn floating_point_environment_is_the_one_the_bounds_assume() {
    assert!(certify::exact::check_fp_env().is_ok());
}
