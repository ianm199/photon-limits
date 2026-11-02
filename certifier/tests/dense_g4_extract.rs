//! Test-only generator: rebuilds the dense-ldos inputs (G.bin and spec) of a
//! G4 instance from its SDPA file, then checks that the dense assembly
//! reproduces every matrix F_0..F_m of the file.
//!
//! The pixel matrices hold -G/2 and -E/2 exactly as binary64 halves, so G
//! (off the diagonal) and E come back bit for bit. The diagonal holds
//! fl(chi^-1 - G_jj), F_0 holds -conj(g)/(4 rho), and F_nu is a builder sum
//! over all pixels, so those agree to a few units in the last place.
//!
//! Run: G4_SDPA=X.dat-s G4_META=X.json G4_OUT=dir \
//!   cargo test --release --test dense_g4_extract -- --ignored --nocapture

use std::collections::HashMap;
use std::fmt::Write as _;

use certify::dense_assemble::Coefs;
use certify::dense_input::{Green, parse_spec};
use certify::par::par_map;
use certify::sdpa::parse;
use sha2::{Digest, Sha256};

fn num(v: &serde_json::Value, path: &[&str]) -> f64 {
    let mut x = v;
    for p in path {
        x = &x[*p];
    }
    x.as_f64().unwrap_or_else(|| panic!("{path:?} missing"))
}

fn arr(xs: &[f64]) -> String {
    let mut s = String::from("[");
    for (i, x) in xs.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "{x:?}");
    }
    s.push(']');
    s
}

#[test]
#[ignore]
fn extract_g4_and_check_formulation() {
    let (Ok(sdpa_path), Ok(meta_path), Ok(out)) = (
        std::env::var("G4_SDPA"),
        std::env::var("G4_META"),
        std::env::var("G4_OUT"),
    ) else {
        eprintln!("set G4_SDPA, G4_META and G4_OUT");
        return;
    };
    let text = std::fs::read_to_string(&sdpa_path).expect("read sdpa");
    let meta: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&meta_path).expect("read meta")).expect("meta json");
    let inst = parse(&text).expect("parse sdpa");
    let nreal = inst.blocks[0].size;
    let np = (nreal - 1) / 2;
    let m = inst.m;
    assert_eq!(m, 2 * np + 1);
    let s = 2 * np;

    // Per-matrix lower-triangle entries.
    let mut per: Vec<HashMap<(usize, usize), f64>> = vec![HashMap::new(); m + 1];
    for e in &inst.blocks[0].entries {
        per[e.mat.0].insert((e.row, e.col), e.val);
    }
    let get = |mat: usize, r: usize, c: usize| -> f64 {
        let (a, b) = if r >= c { (r, c) } else { (c, r) };
        per[mat].get(&(a, b)).copied().unwrap_or(0.0)
    };

    let chi = meta["formulation"]["chi"].as_array().expect("chi");
    let (cr, cim) = (
        chi[0].as_f64().expect("chi re"),
        chi[1].as_f64().expect("chi im"),
    );
    let rho = num(&meta, &["formulation", "rho_vac"]);
    let theta = num(&meta, &["formulation", "theta"]);
    let kappa = num(&meta, &["formulation", "kappa"]);
    let nrm = cr * cr + cim * cim;
    let (ci_re, ci_im) = (cr / nrm, -cim / nrm);

    let mut g = vec![0.0f64; 2 * np * np];
    let mut e_re = vec![0.0f64; np];
    let mut e_im = vec![0.0f64; np];
    for j in 0..np {
        let re = 2 * j + 1;
        let im = 2 * j + 2;
        for l in 0..np {
            let k = 2 * (j * np + l);
            if l == j {
                let kr = get(re, j, j);
                let ki = get(im, j, j);
                g[k] = ci_re - kr;
                g[k + 1] = ci_im - ki;
            } else {
                g[k] = -2.0 * get(re, j, l);
                g[k + 1] = -2.0 * get(re, np + j, l);
            }
        }
        e_re[j] = -2.0 * get(re, s, j);
        e_im[j] = -2.0 * get(re, s, np + j);
    }
    // F_0: H0[r, s] = -conj(g_r) / (4 rho), with real (s, r) = Re H0[r, s]
    // and real (s, N + r) = -Im H0[s, r] = Im H0[r, s].
    let mut g_re = vec![0.0f64; np];
    let mut g_im = vec![0.0f64; np];
    for r in 0..np {
        let hr = get(0, s, r);
        let hi = get(0, s, np + r);
        g_re[r] = -4.0 * rho * hr;
        g_im[r] = 4.0 * rho * hi;
    }
    let mut gbytes = Vec::with_capacity(16 * np * np);
    for x in &g {
        gbytes.extend_from_slice(&x.to_le_bytes());
    }
    let gsha: String = Sha256::digest(&gbytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let scale = meta["sense"]["scale"].to_string();
    let offset = meta["sense"]["offset"].to_string();
    let name = meta["name"].as_str().unwrap_or("g4");
    let spec = format!(
        "{{\"format\": \"dense-ldos-v1\", \"name\": \"{name}\", \"n_px\": {np}, \"g_sha256\": \"{gsha}\",\n\
         \"source_sdpa_sha256\": \"{}\",\n\
         \"chi\": {{\"re\": {cr:?}, \"im\": {cim:?}}},\n\
         \"incident_field\": {{\"re\": {}, \"im\": {}}},\n\
         \"source_coupling\": {{\"re\": {}, \"im\": {}}},\n\
         \"rho_vac\": {rho:?},\n\
         \"normalization\": {{\"theta\": {theta:?}, \"w_re\": {:?}, \"w_im\": {:?}, \"kappa\": {kappa:?}}},\n\
         \"sense\": {{\"scale\": {scale}, \"offset\": {offset}}},\n\
         \"identity_direction_index\": {m},\n\
         \"provenance\": \"extracted from the SDPA file by certifier/tests/dense_g4_extract.rs\"}}\n",
        meta["sdpa_sha256"].as_str().unwrap_or(""),
        arr(&e_re),
        arr(&e_im),
        arr(&g_re),
        arr(&g_im),
        theta.sin(),
        theta.cos(),
    );
    std::fs::create_dir_all(&out).expect("out dir");
    let gpath = format!("{out}/{name}.G.bin");
    let spath = format!("{out}/{name}.dense.json");
    std::fs::write(&gpath, &gbytes).expect("write G");
    std::fs::write(&spath, &spec).expect("write spec");
    eprintln!("wrote {gpath} (sha256 {gsha}) and {spath}");

    // Rebuild every F_i from the spec and compare with the file.
    let sp = parse_spec(spec.as_bytes()).expect("spec parses");
    let green = Green { n: np, v: g };
    let n = np + 1;
    // Class of matrix: 0 = F_0, 1 = pixel, 2 = F_nu.
    let res = par_map(m + 1, 16, |i| {
        let mut coef = vec![0.0f64; m + 1];
        coef[i] = 1.0;
        let co = Coefs::new(&sp, &coef).expect("coefs");
        let mut seen = 0usize;
        let (mut dmax, mut dmax_diag, mut vmax) = (0.0f64, 0.0f64, 0.0f64);
        let mut check = |r: usize, c: usize, v: f64, diag: bool, seen: &mut usize| {
            let (a, b) = if r >= c { (r, c) } else { (c, r) };
            let f = per[i].get(&(a, b)).copied();
            if f.is_some() {
                *seen += 1;
            }
            let d = (f.unwrap_or(0.0) - v).abs();
            if diag {
                dmax_diag = dmax_diag.max(d);
            } else {
                dmax = dmax.max(d);
            }
            vmax = vmax.max(v.abs());
        };
        for c in 0..n {
            for r in c..n {
                let e = co.entry(&sp, &green, r, c);
                let (rr, cc) = (if r == np { s } else { r }, if c == np { s } else { c });
                if r < np {
                    // (r, c) both pixels
                    check(rr, cc, e.re, r == c, &mut seen);
                    if r != c {
                        check(np + r, np + c, e.re, false, &mut seen);
                        check(np + r, c, e.im, false, &mut seen);
                        check(np + c, r, -e.im, false, &mut seen);
                    } else {
                        check(np + r, np + r, e.re, true, &mut seen);
                    }
                } else if c < np {
                    check(s, cc, e.re, false, &mut seen);
                    check(s, np + c, -e.im, false, &mut seen);
                } else {
                    check(s, s, e.re, true, &mut seen);
                }
            }
        }
        // Positions visited twice (pixel diagonal (r, r) and (N+r, N+r) are
        // distinct; nothing is visited twice), so seen counts file entries.
        (seen, per[i].len(), dmax, dmax_diag, vmax)
    });
    let mut worst = [(0.0f64, 0.0f64, 0.0f64); 3];
    for (i, (seen, len, d, dd, v)) in res.iter().enumerate() {
        assert_eq!(
            seen, len,
            "matrix {i}: file entries outside the dense pattern"
        );
        let cls = if i == 0 {
            0
        } else if i == m {
            2
        } else {
            1
        };
        worst[cls].0 = worst[cls].0.max(*d);
        worst[cls].1 = worst[cls].1.max(*dd);
        worst[cls].2 = worst[cls].2.max(*v);
    }
    for (cls, w) in ["F_0", "pixel F_i", "F_nu"].iter().zip(worst) {
        eprintln!(
            "{cls}: max |file - dense| off-diagonal {:.3e}, diagonal {:.3e}, max |entry| {:.3e}",
            w.0, w.1, w.2
        );
    }
    assert_eq!(
        worst[1].0, 0.0,
        "pixel off-diagonal entries must match exactly"
    );
    assert!(
        worst[1].1 <= 4.0 * f64::EPSILON * worst[1].2,
        "pixel diagonal"
    );
    assert!(worst[0].0 <= 4.0 * f64::EPSILON * worst[0].2, "F_0");
    assert!(worst[2].0 + worst[2].1 <= 1e-12 * worst[2].2, "F_nu");
}
