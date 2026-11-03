//! Writes the solver's own fixture instances (SDPA + certifier metadata).
//!
//! Every instance carries an identity direction for the certifier: a last
//! variable whose matrix is I on the SDP block and 1 on a 1×1 LP slack
//! block, so the primal gains the redundant constraint tr X + s = R.
//!
//! - maxcut-N: real MaxCut SDP, X_ii = 1, C = L/4 on a random graph.
//! - phase-N: complex phase synchronization (X_ii = 1, maximize Re tr(WX)),
//!   written in the builder's [[Re, −Im], [Im, Re]] embedding.
//! - lowloss-K: generalized Rayleigh quotient max ⟨M,X⟩ s.t. ⟨B,X⟩ = 1 with
//!   B = I − (1−δ)qqᵀ, δ = 10⁻ᴷ. cond(B) = 1/δ and the optimum grows like
//!   1/δ, as a photonic bound does when loss goes to zero.
//! - rankdef-N: maxcut-N plus two linearly dependent constraint rows.
//! - badscale-N: maxcut-N with rows scaled by 10^U(−3,3) and C by 1e3.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::process::ExitCode;

use faer::{Mat, Side};
use serde_json::json;
use sha2::{Digest, Sha256};
use solver::rng::Rng;

/// (mat, block, i, j) → value, 1-based as in SDPA.
type Entries = BTreeMap<(u32, u32, u32, u32), f64>;

struct Inst {
    name: String,
    description: String,
    m: usize,
    blocks: Vec<i64>,
    c: Vec<f64>,
    e: Entries,
    nu: usize,
    expected: Option<f64>,
    expected_source: String,
}

fn put(e: &mut Entries, mat: usize, blk: usize, i: usize, j: usize, v: f64) {
    if v != 0.0 {
        let (i, j) = if i <= j { (i, j) } else { (j, i) };
        *e.entry((mat as u32, blk as u32, i as u32, j as u32)).or_insert(0.0) += v;
    }
}

fn write(dir: &Path, inst: &Inst) -> Result<(), String> {
    let mut s = String::new();
    let _ = writeln!(s, "\" {}", inst.name);
    let _ = writeln!(s, "\" written by solver-plant; see the .json");
    let _ = writeln!(s, "{}", inst.m);
    let _ = writeln!(s, "{}", inst.blocks.len());
    let _ = writeln!(s, "{}", inst.blocks.iter().map(|b| b.to_string()).collect::<Vec<_>>().join(" "));
    let _ = writeln!(s, "{}", inst.c.iter().map(|x| format!("{x:?}")).collect::<Vec<_>>().join(" "));
    for (&(mat, blk, i, j), &v) in &inst.e {
        if v != 0.0 {
            let _ = writeln!(s, "{mat} {blk} {i} {j} {v:?}");
        }
    }
    let path = dir.join(format!("{}.dat-s", inst.name));
    std::fs::write(&path, &s).map_err(|e| format!("{}: {e}", path.display()))?;
    let sha: String = Sha256::digest(s.as_bytes()).iter().map(|b| format!("{b:02x}")).collect();
    let meta = json!({
        "name": inst.name,
        "description": inst.description,
        "identity_direction_index": inst.nu,
        "sense": {"scale": 1.0, "offset": 0.0},
        "sdpa_sha256": sha,
        "expected": {"value": inst.expected, "source": inst.expected_source},
        "dims": {"m": inst.m, "block_sizes": inst.blocks},
    });
    let mpath = dir.join(format!("{}.json", inst.name));
    std::fs::write(&mpath, format!("{meta:#}\n")).map_err(|e| format!("{}: {e}", mpath.display()))
}

/// Random graph with average degree about `deg`.
fn graph(n: usize, deg: f64, rng: &mut Rng) -> Vec<(usize, usize)> {
    let p = (deg / (n as f64 - 1.0)).min(1.0);
    let mut edges = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            if rng.uniform() < p {
                edges.push((i, j));
            }
        }
    }
    edges
}

fn maxcut(n: usize, seed: u64) -> Inst {
    let mut rng = Rng::new(seed);
    let edges = graph(n, 6.0, &mut rng);
    let mut e = Entries::new();
    for &(i, j) in &edges {
        // C = L/4 on block 1, as F₀.
        put(&mut e, 0, 1, i + 1, i + 1, 0.25);
        put(&mut e, 0, 1, j + 1, j + 1, 0.25);
        put(&mut e, 0, 1, i + 1, j + 1, -0.25);
    }
    for i in 0..n {
        put(&mut e, i + 1, 1, i + 1, i + 1, 1.0);
        put(&mut e, n + 1, 1, i + 1, i + 1, 1.0);
    }
    put(&mut e, n + 1, 2, 1, 1, 1.0);
    let mut c = vec![1.0; n];
    c.push(2.0 * n as f64);
    Inst {
        name: format!("maxcut-{n}"),
        description: format!("MaxCut SDP on a random graph, n = {n}, {} edges, seed {seed}", edges.len()),
        m: n + 1,
        blocks: vec![n as i64, -1],
        c,
        e,
        nu: n + 1,
        expected: None,
        expected_source: "no closed form; compare with CSDP".into(),
    }
}

fn phase(n: usize, seed: u64) -> Inst {
    let mut rng = Rng::new(seed);
    let edges = graph(n, 6.0, &mut rng);
    let mut e = Entries::new();
    let nn = n;
    for &(i, j) in &edges {
        let th = std::f64::consts::TAU * rng.uniform();
        let (a, b) = (th.cos(), th.sin());
        // W_ij = a + ib, embedded [[A, −B], [B, A]] in the upper triangle.
        put(&mut e, 0, 1, i + 1, j + 1, a);
        put(&mut e, 0, 1, i + 1 + nn, j + 1 + nn, a);
        put(&mut e, 0, 1, i + 1, j + 1 + nn, -b);
        put(&mut e, 0, 1, j + 1, i + 1 + nn, b);
    }
    for i in 0..n {
        put(&mut e, i + 1, 1, i + 1, i + 1, 1.0);
        put(&mut e, i + 1, 1, i + 1 + nn, i + 1 + nn, 1.0);
    }
    for i in 0..2 * n {
        put(&mut e, n + 1, 1, i + 1, i + 1, 1.0);
    }
    put(&mut e, n + 1, 2, 1, 1, 1.0);
    let mut c = vec![2.0; n];
    c.push(4.0 * n as f64);
    Inst {
        name: format!("phase-{n}"),
        description: format!(
            "Complex phase synchronization, n = {n} complex ({} real), {} edges with random unit phases, seed {seed}; maximize Re tr(WX) s.t. X_ii = 1, embedded so the value is 2 Re tr(WX)",
            2 * n,
            edges.len()
        ),
        m: n + 1,
        blocks: vec![2 * n as i64, -1],
        c,
        e,
        nu: n + 1,
        expected: None,
        expected_source: "no closed form; compare with CSDP".into(),
    }
}

fn lowloss(k: u32, n: usize, seed: u64) -> Result<Inst, String> {
    let delta = 10f64.powi(-(k as i32));
    let mut rng = Rng::new(seed);
    let mut q: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
    let nq = q.iter().map(|x| x * x).sum::<f64>().sqrt();
    q.iter_mut().for_each(|x| *x /= nq);
    let mut m = Mat::<f64>::zeros(n, n);
    for i in 0..n {
        for j in i..n {
            let g = rng.normal() / (n as f64).sqrt();
            m[(i, j)] = g;
            m[(j, i)] = g;
        }
    }
    for i in 0..n {
        for j in 0..n {
            m[(i, j)] += q[i] * q[j];
        }
    }
    // B^{-1/2} = I + (δ^{-1/2} − 1) qqᵀ.
    let s = delta.powf(-0.5) - 1.0;
    let mut bm = Mat::<f64>::zeros(n, n);
    let mut bh = Mat::<f64>::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            let id = if i == j { 1.0 } else { 0.0 };
            bm[(i, j)] = id - (1.0 - delta) * q[i] * q[j];
            bh[(i, j)] = id + s * q[i] * q[j];
        }
    }
    let kmat = &bh * &m * &bh;
    let eig = kmat.self_adjoint_eigen(Side::Lower).map_err(|e| format!("lowloss-{k}: {e:?}"))?;
    let lam = eig.S().column_vector()[n - 1];
    let u: Vec<f64> = eig.U().col(n - 1).iter().copied().collect();
    let mut z = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            z[i] += bh[(i, j)] * u[j];
        }
    }
    let tr = z.iter().map(|x| x * x).sum::<f64>();
    let r = (10.0 * tr).ceil();
    let mut e = Entries::new();
    for i in 0..n {
        for j in i..n {
            put(&mut e, 0, 1, i + 1, j + 1, m[(i, j)]);
            put(&mut e, 1, 1, i + 1, j + 1, bm[(i, j)]);
        }
        put(&mut e, 2, 1, i + 1, i + 1, 1.0);
    }
    put(&mut e, 2, 2, 1, 1, 1.0);
    Ok(Inst {
        name: format!("lowloss-{k}"),
        description: format!(
            "max <M,X> s.t. <B,X> = 1, B = I - (1-delta) q q^T, delta = 1e-{k}, n = {n}; trace bound R = {r} (10x tr X* = {tr:.4e}); seed {seed}"
        ),
        m: 2,
        blocks: vec![n as i64, -1],
        c: vec![1.0, r],
        e,
        nu: 2,
        expected: Some(lam),
        expected_source: "lambda_max(B^-1/2 M B^-1/2), faer dense f64".into(),
    })
}

fn rankdef(n: usize, seed: u64) -> Inst {
    let mut inst = maxcut(n, seed);
    inst.name = format!("rankdef-{n}");
    inst.description = format!("{}; plus row n+2 = row 1 and row n+3 = row 1 + row 2 (A is rank deficient)", inst.description);
    let mut e = inst.e.clone();
    put(&mut e, n + 2, 1, 1, 1, 1.0);
    put(&mut e, n + 3, 1, 1, 1, 1.0);
    put(&mut e, n + 3, 1, 2, 2, 1.0);
    inst.e = e;
    inst.c.push(1.0);
    inst.c.push(2.0);
    inst.m = n + 3;
    inst
}

fn badscale(n: usize, seed: u64) -> Inst {
    let mut inst = maxcut(n, seed);
    let mut rng = Rng::new(seed ^ 0xbad5ca1e);
    let scales: Vec<f64> = (0..inst.m).map(|_| 10f64.powf(6.0 * rng.uniform() - 3.0)).collect();
    let mut e = Entries::new();
    for (&(mat, blk, i, j), &v) in &inst.e {
        let s = if mat == 0 { 1e3 } else { scales[mat as usize - 1] };
        e.insert((mat, blk, i, j), v * s);
    }
    inst.e = e;
    for (c, s) in inst.c.iter_mut().zip(&scales) {
        *c *= s;
    }
    inst.name = format!("badscale-{n}");
    inst.description = format!("{}; row i scaled by 10^U(-3,3), F0 by 1e3", inst.description);
    inst
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(dir) = args.first() else {
        eprintln!("usage: solver-plant OUT_DIR");
        return ExitCode::from(64);
    };
    let dir = Path::new(dir);
    if let Err(e) = std::fs::create_dir_all(dir) {
        eprintln!("{}: {e}", dir.display());
        return ExitCode::from(2);
    }
    let mut all = Vec::new();
    for n in [50, 100, 200, 400] {
        all.push(maxcut(n, 1000 + n as u64));
        all.push(phase(n, 2000 + n as u64));
    }
    for k in 1..=4 {
        match lowloss(k, 30, 3000) {
            Ok(i) => all.push(i),
            Err(e) => {
                eprintln!("{e}");
                return ExitCode::from(2);
            }
        }
    }
    all.push(rankdef(30, 4000));
    all.push(badscale(30, 5000));
    for inst in &all {
        if let Err(e) = write(dir, inst) {
            eprintln!("{e}");
            return ExitCode::from(2);
        }
        println!("{}", inst.name);
    }
    ExitCode::SUCCESS
}
