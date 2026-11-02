use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::llt::factor::{
    LltRegularization, cholesky_in_place, cholesky_in_place_scratch,
};
use faer::{Mat, Par, c64};

fn fac(a: &Mat<c64>, par: Par) -> (Vec<u64>, f64) {
    let mut m = a.clone();
    let n = m.nrows();
    let req = cholesky_in_place_scratch::<c64>(n, par, Default::default());
    let mut mem = MemBuffer::new(req);
    let t = std::time::Instant::now();
    cholesky_in_place(
        m.as_mut(),
        LltRegularization::default(),
        par,
        MemStack::new(&mut mem),
        Default::default(),
    )
    .unwrap();
    let dt = t.elapsed().as_secs_f64();
    let mut v = Vec::new();
    for j in 0..n {
        for i in j..n {
            v.push(m[(i, j)].re.to_bits() ^ m[(i, j)].im.to_bits().rotate_left(7));
        }
    }
    (v, dt)
}

#[test]
#[ignore]
fn faer_llt_bits_vs_threads() {
    let n: usize = std::env::var("N")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(1500);
    let mut st = 1u64;
    let mut r = || {
        st = st
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((st >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    };
    let mut a = Mat::<c64>::zeros(n, n);
    for j in 0..n {
        for i in j..n {
            let v = if i == j {
                c64::new(n as f64, 0.0)
            } else {
                c64::new(r(), r())
            };
            a[(i, j)] = v;
            a[(j, i)] = v.conj();
        }
    }
    let (s, ts) = fac(&a, Par::Seq);
    eprintln!("n={n} seq {ts:.2}s");
    for k in [2usize, 4, 8, 16] {
        let (p, tp) = fac(&a, Par::rayon(k));
        let same = p == s;
        eprintln!("rayon({k}) {tp:.2}s identical_to_seq={same}");
    }
}
