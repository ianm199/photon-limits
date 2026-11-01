//! Test-instance builders. Every instance here is built from scratch with an
//! exactly known optimum.
#![allow(dead_code)]

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

use certify::certify::{Outcome, certify};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::Signed;
use sha2::{Digest, Sha256};

static COUNTER: AtomicUsize = AtomicUsize::new(0);

pub fn scratch_dir(tag: &str) -> PathBuf {
    let n = COUNTER.fetch_add(1, Ordering::SeqCst);
    let d =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("{tag}-{}-{n}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("create scratch dir");
    d
}

/// Exact decimal text of num / 2^pow2.
pub fn dyadic(num: i64, pow2: u32) -> String {
    let neg = num < 0;
    let digits = BigInt::from(num.unsigned_abs()) * BigInt::from(5u32).pow(pow2);
    let mut s = digits.to_string();
    let p = pow2 as usize;
    if s.len() <= p {
        s = format!("{}{s}", "0".repeat(p + 1 - s.len()));
    }
    let (int, frac) = s.split_at(s.len() - p);
    let body = if p == 0 {
        int.to_owned()
    } else {
        format!("{int}.{frac}")
    };
    if neg { format!("-{body}") } else { body }
}

pub fn q(num: i64, den: i64) -> BigRational {
    BigRational::new(BigInt::from(num), BigInt::from(den))
}

pub fn qd(s: &str) -> BigRational {
    certify::exact::parse_decimal(s).expect("decimal")
}

/// An SDPA instance under construction. Entries are (mat, blk, i, j, value)
/// with 1-based indices.
#[derive(Clone)]
pub struct Sdpa {
    pub m: usize,
    pub sizes: Vec<i64>,
    pub c: Vec<String>,
    pub entries: Vec<(usize, usize, usize, usize, String)>,
}

impl Sdpa {
    pub fn text(&self) -> String {
        let mut s = String::new();
        s.push_str("\"built by certifier tests\n");
        s.push_str(&format!(
            "{} =mdim\n{} =nblocks\n",
            self.m,
            self.sizes.len()
        ));
        s.push_str(
            &self
                .sizes
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(" "),
        );
        s.push('\n');
        s.push_str(&self.c.join(" "));
        s.push('\n');
        for (a, b, i, j, v) in &self.entries {
            s.push_str(&format!("{a} {b} {i} {j} {v}\n"));
        }
        s
    }

    /// Adds `scale * I` for matrix `mat` on block `blk` of size n.
    pub fn identity(&mut self, mat: usize, blk: usize, n: usize, v: &str) {
        for i in 1..=n {
            self.entries.push((mat, blk, i, i, v.to_owned()));
        }
    }
}

/// Sylvester Hadamard entry H_ij for n a power of two.
fn had(i: usize, j: usize) -> i64 {
    if (i & j).count_ones().is_multiple_of(2) {
        1
    } else {
        -1
    }
}

/// Upper-triangle entries of M = (1/n) H diag(d/4) H^T, whose eigenvalues
/// are exactly d_l / 4. Every entry is a dyadic rational, exact in decimal.
pub fn hadamard_entries(
    mat: usize,
    blk: usize,
    d_quarters: &[i64],
) -> Vec<(usize, usize, usize, usize, String)> {
    let n = d_quarters.len();
    assertables::assert_in_range!(n.count_ones(), 1..=1);
    let pow2 = n.trailing_zeros() + 2;
    let mut out = Vec::new();
    for i in 0..n {
        for j in i..n {
            let num: i64 = (0..n).map(|l| had(i, l) * had(j, l) * d_quarters[l]).sum();
            if num != 0 {
                out.push((mat, blk, i + 1, j + 1, dyadic(num, pow2)));
            }
        }
    }
    out
}

/// A test case: instance, its exact optimum, an optimal dual, and the
/// identity direction.
#[derive(Clone)]
pub struct Case {
    pub name: &'static str,
    pub sdpa: Sdpa,
    pub opt: BigRational,
    pub y_opt: Vec<f64>,
    pub nu: u64,
}

/// min t s.t. t I - M PSD, M 8x8 with eigenvalues d/4; optimum 7/2.
pub fn max_eig_dense() -> Case {
    let d = [-12, 4, 5, 8, 14, 0, -1, 13];
    let mut s = Sdpa {
        m: 1,
        sizes: vec![8],
        c: vec!["1".into()],
        entries: vec![],
    };
    s.identity(1, 1, 8, "1");
    s.entries.extend(hadamard_entries(0, 1, &d));
    Case {
        name: "max_eig_dense",
        sdpa: s,
        opt: q(7, 2),
        y_opt: vec![3.5],
        nu: 1,
    }
}

/// Blocks [8, 4, -3]. Variables (t, s): F_t = I on every block, F_s = I on
/// block 2. Constraints t >= max(lambda_max(M1), max lp) =: a and
/// t + s >= lambda_max(M2) =: b. Objective t + s/2, optimum (a + b)/2.
pub fn block_lp(lp: [&str; 3], a: BigRational, b: BigRational) -> Case {
    let d1 = [-12, 4, 5, 8, 14, 0, -1, 13];
    let d2 = [8, -24, 9, 4];
    let mut s = Sdpa {
        m: 2,
        sizes: vec![8, 4, -3],
        c: vec!["1".into(), "0.5".into()],
        entries: vec![],
    };
    s.identity(1, 1, 8, "1");
    s.identity(1, 2, 4, "1");
    s.identity(1, 3, 3, "1");
    s.identity(2, 2, 4, "1");
    s.entries.extend(hadamard_entries(0, 1, &d1));
    s.entries.extend(hadamard_entries(0, 2, &d2));
    for (i, v) in lp.iter().enumerate() {
        s.entries.push((0, 3, i + 1, i + 1, (*v).to_owned()));
    }
    let opt = (&a + &b) / q(2, 1);
    let ta = num_traits::ToPrimitive::to_f64(&a).expect("f64");
    let tb = num_traits::ToPrimitive::to_f64(&b).expect("f64");
    Case {
        name: "block_lp",
        sdpa: s,
        opt,
        y_opt: vec![ta, tb - ta],
        nu: 1,
    }
}

/// Dense block binding: a = 7/2 from M1, b = 9/4 from M2.
pub fn block_lp_dense_binding() -> Case {
    let mut c = block_lp(["0.5", "3.25", "-1"], q(7, 2), q(9, 4));
    c.name = "block_lp_dense_binding";
    c
}

/// LP block binding: a = 4.75 from the diagonal block.
pub fn block_lp_lp_binding() -> Case {
    let mut c = block_lp(["0.5", "4.75", "-1"], q(19, 4), q(9, 4));
    c.name = "block_lp_lp_binding";
    c
}

/// LP-only instance with non-dyadic decimals: optimum exactly 3/10, which is
/// not a binary64 number.
pub fn decimal_lp() -> Case {
    let mut s = Sdpa {
        m: 1,
        sizes: vec![-3],
        c: vec!["1".into()],
        entries: vec![],
    };
    s.identity(1, 1, 3, "1");
    for (i, v) in ["0.1", "0.3", "0.2"].iter().enumerate() {
        s.entries.push((0, 1, i + 1, i + 1, (*v).to_owned()));
    }
    Case {
        name: "decimal_lp",
        sdpa: s,
        opt: q(3, 10),
        y_opt: vec![0.3],
        nu: 1,
    }
}

/// n = 2000 (sparse path): M is a scrambled direct sum of 2x2 blocks
/// [[a, b], [b, a]] with eigenvalues a +- b; optimum max(a + |b|).
pub fn sparse_pairs() -> Case {
    let n = 2000usize;
    let perm: Vec<usize> = (0..n).map(|i| (i * 7919) % n).collect();
    let mut s = Sdpa {
        m: 1,
        sizes: vec![n as i64],
        c: vec!["1".into()],
        entries: vec![],
    };
    s.identity(1, 1, n, "1");
    let mut best = q(-1000, 1);
    for k in 0..n / 2 {
        let a = q((k % 17) as i64 - 8, 4);
        let b = q((k % 5) as i64 - 2, 8);
        let lam = &a + b.abs();
        if lam > best {
            best = lam;
        }
        let (i, j) = (perm[2 * k] + 1, perm[2 * k + 1] + 1);
        let an = (k % 17) as i64 - 8;
        let bn = (k % 5) as i64 - 2;
        s.entries.push((0, 1, i, i, dyadic(an, 2)));
        s.entries.push((0, 1, j, j, dyadic(an, 2)));
        if bn != 0 {
            s.entries.push((0, 1, i.min(j), i.max(j), dyadic(bn, 3)));
        }
    }
    let y = num_traits::ToPrimitive::to_f64(&best).expect("f64");
    Case {
        name: "sparse_pairs",
        sdpa: s,
        opt: best,
        y_opt: vec![y],
        nu: 1,
    }
}

/// 2D Dirichlet grid Laplacian on p x r nodes (diag 4, neighbours -1):
/// min t s.t. t I - L PSD. Optimum 4 + 2cos(pi/(p+1)) + 2cos(pi/(r+1)),
/// known only to binary64 accuracy.
pub fn grid_laplacian(p: usize, r: usize) -> (Sdpa, f64) {
    let n = p * r;
    let mut s = Sdpa {
        m: 1,
        sizes: vec![n as i64],
        c: vec!["1".into()],
        entries: vec![],
    };
    s.identity(1, 1, n, "1");
    let id = |a: usize, b: usize| a * r + b + 1;
    for a in 0..p {
        for b in 0..r {
            s.entries.push((0, 1, id(a, b), id(a, b), "4".into()));
            if b + 1 < r {
                s.entries.push((0, 1, id(a, b), id(a, b + 1), "-1".into()));
            }
            if a + 1 < p {
                s.entries.push((0, 1, id(a, b), id(a + 1, b), "-1".into()));
            }
        }
    }
    let pi = std::f64::consts::PI;
    let lam = 4.0 + 2.0 * (pi / (p as f64 + 1.0)).cos() + 2.0 * (pi / (r as f64 + 1.0)).cos();
    (s, lam)
}

pub fn sha256_hex(b: &[u8]) -> String {
    Sha256::digest(b)
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect()
}

pub fn meta_json(sdpa_text: &str, nu: u64) -> String {
    format!(
        "{{\"identity_direction_index\": {nu}, \"sense\": {{\"scale\": 1, \"offset\": 0}}, \"sdpa_sha256\": \"{}\"}}",
        sha256_hex(sdpa_text.as_bytes())
    )
}

pub fn y_text(y: &[f64]) -> String {
    y.iter()
        .map(|x| format!("{x:?}"))
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

pub struct Files {
    pub dir: PathBuf,
    pub sdpa: PathBuf,
    pub meta: PathBuf,
    pub y: PathBuf,
}

/// Writes instance, metadata and dual vector (as text) to a fresh directory.
pub fn write_files(sdpa_text: &str, meta: &str, y_name: &str, y_bytes: &[u8]) -> Files {
    let dir = scratch_dir("case");
    let f = Files {
        sdpa: dir.join("x.dat-s"),
        meta: dir.join("x.json"),
        y: dir.join(y_name),
        dir,
    };
    std::fs::write(&f.sdpa, sdpa_text).expect("write sdpa");
    std::fs::write(&f.meta, meta).expect("write meta");
    std::fs::write(&f.y, y_bytes).expect("write y");
    f
}

pub fn run_case(c: &Case, y: &[f64]) -> Outcome {
    let text = c.sdpa.text();
    let f = write_files(
        &text,
        &meta_json(&text, c.nu),
        "y.txt",
        y_text(y).as_bytes(),
    );
    certify(&f.sdpa, &f.meta, &f.y)
}

pub fn run_raw(sdpa_text: &str, meta: &str, y_name: &str, y_bytes: &[u8]) -> Outcome {
    let f = write_files(sdpa_text, meta, y_name, y_bytes);
    certify(&f.sdpa, &f.meta, &f.y)
}

pub fn npy_bytes(y: &[f64]) -> Vec<u8> {
    let mut header = format!(
        "{{'descr': '<f8', 'fortran_order': False, 'shape': ({},), }}",
        y.len()
    );
    while (10 + header.len() + 1) % 64 != 0 {
        header.push(' ');
    }
    header.push('\n');
    let mut b = b"\x93NUMPY\x01\x00".to_vec();
    b.extend_from_slice(&(header.len() as u16).to_le_bytes());
    b.extend_from_slice(header.as_bytes());
    for x in y {
        b.extend_from_slice(&x.to_le_bytes());
    }
    b
}

/// MATLAB v5 (uncompressed) file holding a double column vector `name`.
pub fn mat_bytes(name: &str, y: &[f64]) -> Vec<u8> {
    let mut b = Vec::new();
    let mut text = b"MATLAB 5.0 MAT-file, written by certifier tests".to_vec();
    text.resize(116, b' ');
    b.extend_from_slice(&text);
    b.extend_from_slice(&[0u8; 8]);
    b.extend_from_slice(&0x0100u16.to_le_bytes());
    b.extend_from_slice(b"IM");

    let mut body = Vec::new();
    let tag = |v: &mut Vec<u8>, ty: u32, n: u32| {
        v.extend_from_slice(&ty.to_le_bytes());
        v.extend_from_slice(&n.to_le_bytes());
    };
    tag(&mut body, 6, 8);
    body.extend_from_slice(&6u32.to_le_bytes());
    body.extend_from_slice(&0u32.to_le_bytes());
    tag(&mut body, 5, 8);
    body.extend_from_slice(&(y.len() as i32).to_le_bytes());
    body.extend_from_slice(&1i32.to_le_bytes());
    tag(&mut body, 1, name.len() as u32);
    let mut nb = name.as_bytes().to_vec();
    while !nb.len().is_multiple_of(8) {
        nb.push(0);
    }
    body.extend_from_slice(&nb);
    tag(&mut body, 9, (8 * y.len()) as u32);
    for x in y {
        body.extend_from_slice(&x.to_le_bytes());
    }
    tag(&mut b, 14, body.len() as u32);
    b.extend_from_slice(&body);
    b
}

pub fn certified_value(o: &Outcome) -> Option<BigRational> {
    o.certified.as_ref().map(|c| {
        let up = c.rounded_up().expect("round");
        BigRational::from_float(up).expect("finite")
    })
}

pub fn is_refused(o: &Outcome) -> bool {
    o.status().starts_with("refused: ")
}

/// Deterministic LCG for reproducible perturbations.
pub struct Lcg(pub u64);

impl Lcg {
    pub fn next_f64(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
}
