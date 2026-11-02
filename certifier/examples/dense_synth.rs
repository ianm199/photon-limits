//! Writes a synthetic dense-ldos instance with a known optimum (test-only;
//! see tests/synth/mod.rs for the construction).
//!
//!   cargo run --release --example dense_synth -- N_PX OUT_DIR [REL_DELTA]
//!
//! Writes OUT_DIR/synth-N.G.bin, synth-N.spec.json, synth-N.y.txt (y_nu lowered by
//! REL_DELTA relative, default 1e-9) and synth-N.sigma.txt (the optimum).

#[path = "../tests/synth/mod.rs"]
mod synth;

use std::io::Write;

use sha2::{Digest, Sha256};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let n: usize = a.first().and_then(|s| s.parse().ok()).expect("N_PX");
    let out = a.get(1).expect("OUT_DIR");
    let rel: f64 = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(1e-9);
    let t0 = std::time::Instant::now();
    let s = synth::build(n, 7, false);
    std::fs::create_dir_all(out).expect("out dir");
    let gpath = format!("{out}/synth-{n}.G.bin");
    let mut f =
        std::io::BufWriter::with_capacity(1 << 24, std::fs::File::create(&gpath).expect("G"));
    let mut h = Sha256::new();
    for chunk in s.g.chunks(1 << 20) {
        let mut b = Vec::with_capacity(8 * chunk.len());
        for x in chunk {
            b.extend_from_slice(&x.to_le_bytes());
        }
        h.update(&b);
        f.write_all(&b).expect("write G");
    }
    f.flush().expect("flush");
    let sha: String = h.finalize().iter().map(|b| format!("{b:02x}")).collect();
    std::fs::write(
        format!("{out}/synth-{n}.spec.json"),
        synth::spec_json(&s, &sha, None),
    )
    .expect("spec");
    let mut y = s.y.clone();
    let nu = y.len() - 1;
    y[nu] -= rel * y[nu].abs();
    let txt: String = y.iter().map(|x| format!("{x:?}\n")).collect();
    std::fs::write(format!("{out}/synth-{n}.y.txt"), txt).expect("y");
    std::fs::write(
        format!("{out}/synth-{n}.sigma.txt"),
        format!("{:?}\n", s.sigma),
    )
    .expect("sigma");
    eprintln!(
        "wrote synth-{n} in {:.1} s (sigma {:e}, kappa {:e})",
        t0.elapsed().as_secs_f64(),
        s.sigma,
        s.kappa
    );
}
