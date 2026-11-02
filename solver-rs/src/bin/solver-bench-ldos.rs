//! Times the sparse-LU route to G·Z for the LDOS family: one LU of the FDFD
//! vacuum operator, then r-column solves, sequential and split across threads.
//!
//! usage: solver-bench-ldos --l-cells N [--r R] [--threads T]

use std::time::Instant;

use faer::linalg::solvers::Solve;
use faer::{Mat, c64};
use solver::fdfd::{LdosGeometry, vacuum_operator};

fn main() {
    let raw: Vec<String> = std::env::args().skip(1).collect();
    let get = |f: &str, d: usize| {
        raw.iter().position(|x| x == f).and_then(|i| raw.get(i + 1)).and_then(|s| s.parse().ok()).unwrap_or(d)
    };
    let l_cells = get("--l-cells", 40);
    let r = get("--r", 64);
    let threads = get("--threads", 1);
    let geom = LdosGeometry::new(l_cells);
    let (nx, ny, _, design) = geom.layout();
    let t = Instant::now();
    let m = match vacuum_operator(nx, ny, geom.h(), geom.pml_cells) {
        Ok(m) => m,
        Err(e) => {
            eprintln!("{e}");
            return;
        }
    };
    let assemble_s = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let lu = match m.sp_lu() {
        Ok(lu) => lu,
        Err(e) => {
            eprintln!("lu: {e:?}");
            return;
        }
    };
    let lu_s = t.elapsed().as_secs_f64();
    let rows: Vec<usize> = design.iter().map(|&(ix, iy)| ix * ny + iy).collect();
    let rhs_of = |c0: usize, c1: usize| {
        let mut b = Mat::<c64>::zeros(nx * ny, c1 - c0);
        for (c, k) in (c0..c1).enumerate() {
            for (j, &rj) in rows.iter().enumerate() {
                let x = ((j * 7919 + k * 104_729) % 1000) as f64 / 1000.0 - 0.5;
                b[(rj, c)] = c64::new(x, 0.3 * x);
            }
        }
        b
    };
    let b = rhs_of(0, r);
    let t = Instant::now();
    let x = lu.solve(&b);
    let seq_s = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let chunk = r.div_ceil(threads.max(1));
    let parts: Vec<Mat<c64>> = std::thread::scope(|s| {
        let hs: Vec<_> = (0..r)
            .step_by(chunk)
            .map(|c0| {
                let (lu, rhs_of) = (&lu, &rhs_of);
                s.spawn(move || lu.solve(&rhs_of(c0, (c0 + chunk).min(r))))
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap_or_else(|_| Mat::zeros(0, 0))).collect()
    });
    let par_s = t.elapsed().as_secs_f64();
    let diff = parts
        .iter()
        .scan(0, |c0, p| {
            let d = (0..p.ncols()).map(|c| (0..p.nrows()).map(|i| (p[(i, c)] - x[(i, *c0 + c)]).norm()).fold(0.0, f64::max)).fold(0.0, f64::max);
            *c0 += p.ncols();
            Some(d)
        })
        .fold(0.0, f64::max);
    let n = design.len();
    println!(
        "{{\"l_cells\":{l_cells},\"n_pixels\":{n},\"grid\":[{nx},{ny}],\"r\":{r},\"threads\":{threads},\"assemble_s\":{assemble_s:.3},\"lu_s\":{lu_s:.3},\"solve_seq_s\":{seq_s:.3},\"solve_par_s\":{par_s:.3},\"per_col_ms\":{:.3},\"par_vs_seq_maxdiff\":{diff:.2e},\"dense_gz_flops\":{:.3e}}}",
        1e3 * seq_s / r as f64,
        8.0 * (n * n * r) as f64
    );
}
