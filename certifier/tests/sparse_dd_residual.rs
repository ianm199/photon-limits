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
