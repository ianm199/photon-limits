//! GPU checks and timings (needs `--features gpu` and an NVIDIA device).
//!
//! `solver-bench-gpu sdpa X.dat-s --rank R [--reps K]`: one inner iteration
//! (apply_a(V, D), apply_a(D, D), apply_s(w, V)) on the device and on the
//! CPU f32 operator with the same factors. Reports the relative difference of
//! the outputs and per-kernel milliseconds for both.
//!
//! `solver-bench-gpu fft NR NC --batch B [--reps K]`: batched 2D C2C
//! convolution (FFT, pointwise product, inverse FFT) on the device; reports
//! seconds per single-field convolution.

use std::process::ExitCode;
use std::time::Instant;

use serde_json::json;
use solver::factors::Factors;
use solver::gpu::{Device, GpuOperator};
use solver::operator::{SdpOperator, SparseOperator};
use solver::profile::Profile;
use solver::rng::Rng;

fn kernels(p: &Profile, reps: usize) -> serde_json::Value {
    let mut m = serde_json::Map::new();
    for (i, c) in p.counts().iter().enumerate() {
        if c.calls > 0 {
            m.insert(c.kernel.into(), json!(p.nanos[i] as f64 * 1e-6 / reps as f64));
        }
    }
    serde_json::Value::Object(m)
}

fn iter<T: solver::scalar::Real, O: SdpOperator<T>>(op: &O, v: &Factors<T>, ds: &[Factors<T>], w: &[T], gap: std::time::Duration, prof: &mut Profile) -> (Vec<T>, Vec<T>) {
    let m = op.layout().m;
    let (mut a1, mut a2) = (vec![T::ZERO; m + 1], vec![T::ZERO; m + 1]);
    let mut s = v.zeros_like();
    for d in ds {
        op.apply_a(v, Some(d), &mut a1, prof);
        op.apply_a(d, None, &mut a2, prof);
        op.apply_s(w, v, &mut s, prof);
        if !gap.is_zero() {
            std::thread::sleep(gap);
        }
    }
    a1.extend(a2);
    (a1, s.data().to_vec())
}

fn rel<T: solver::scalar::Real>(a: &[T], b: &[T]) -> f64 {
    let n: f64 = a.iter().zip(b).map(|(x, y)| (x.to_f64() - y.to_f64()).powi(2)).sum::<f64>().sqrt();
    n / b.iter().map(|y| y.to_f64().powi(2)).sum::<f64>().sqrt().max(1e-300)
}

fn sdpa<T: solver::gpu::GpuReal>(path: &str, rank: usize, reps: usize, gap_ms: u64) -> Result<serde_json::Value, String>
where
    cudarc::cublas::CudaBlas: cudarc::cublas::Gemm<T>,
{
    let p = solver::sdpa::read(std::path::Path::new(path)).map_err(|e| e.to_string())?;
    let model = solver::model::build(&p, false);
    let dev = Device::new(0).map_err(|e| e.to_string())?;
    let (name, sync_each) = (dev.name.clone(), dev.sync_each);
    let t = Instant::now();
    let gpu = GpuOperator::<T>::new(&model, true, dev).map_err(|e| e.to_string())?;
    let setup_s = t.elapsed().as_secs_f64();
    let cpu = SparseOperator::<T>::new(&model, true).map_err(|e| e.to_string())?;
    let layout = cpu.layout().clone();
    let ranks: Vec<usize> = layout.blocks.iter().map(|_| rank).collect();
    let mut rng = Rng::new(5);
    let v = Factors::<T>::random(&layout, &ranks, &mut rng);
    let ds: Vec<Factors<T>> = (0..reps).map(|_| Factors::<T>::random(&layout, &ranks, &mut rng)).collect();
    let w: Vec<T> = (0..=layout.m).map(|_| T::from_f64(rng.normal())).collect();
    let gap = std::time::Duration::from_millis(gap_ms);
    let mut pg = Profile::default();
    let mut pc = Profile::default();
    let _ = iter(&gpu, &v, &ds[..1], &w, std::time::Duration::ZERO, &mut Profile::default());
    let (ga, gs) = iter(&gpu, &v, &ds, &w, gap, &mut pg);
    let gpu_s = pg.total_nanos() as f64 * 1e-9 / reps as f64;
    let (ca, cs) = iter(&cpu, &v, &ds, &w, std::time::Duration::ZERO, &mut pc);
    let cpu_s = pc.total_nanos() as f64 * 1e-9 / reps as f64;
    Ok(json!({
        "mode": "sdpa", "instance": path, "device": name, "precision": T::NAME, "rank": rank, "reps": reps,
        "host_gap_ms": gap_ms, "sync_each": sync_each, "setup_s": setup_s, "split_segments": gpu.split_segments(),
        "rel_diff_apply_a": rel(&ga, &ca), "rel_diff_apply_s": rel(&gs, &cs),
        "gpu_per_inner_iter_s": gpu_s, "cpu_per_inner_iter_s": cpu_s,
        "gpu_kernels_ms": kernels(&pg, reps), "cpu_kernels_ms": kernels(&pc, reps),
    }))
}

/// Row lengths of 𝒜 and 𝒜ᵀ on the host (no device needed).
fn rows(path: &str) -> Result<serde_json::Value, String> {
    let p = solver::sdpa::read(std::path::Path::new(path)).map_err(|e| e.to_string())?;
    let model = solver::model::build(&p, false);
    let op = SparseOperator::<f64>::new(&model, true).map_err(|e| e.to_string())?;
    let sh = |(rows, nnz, longest, at): (usize, usize, usize, usize)| {
        json!({"rows": rows, "nnz": nnz, "longest_row": longest, "longest_row_index": at, "longest_share": longest as f64 / nnz.max(1) as f64})
    };
    let [a, at] = op.csr_shape();
    Ok(json!({"mode": "rows", "instance": path, "a": sh(a), "at": sh(at)}))
}

fn fft(nr: usize, nc: usize, batch: usize, reps: usize) -> Result<serde_json::Value, String> {
    let dev = Device::new(0).map_err(|e| e.to_string())?;
    let s = dev.bench_conv(nr, nc, batch, reps).map_err(|e| e.to_string())?;
    Ok(json!({"mode": "fft", "device": dev.name, "nr": nr, "nc": nc, "batch": batch, "reps": reps, "s_per_conv": s}))
}

fn main() -> ExitCode {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let get = |f: &str| a.iter().position(|x| x == f).and_then(|i| a.get(i + 1)).cloned();
    let num = |f: &str, d: usize| get(f).and_then(|x| x.parse().ok()).unwrap_or(d);
    let res = match a.first().map(String::as_str) {
        Some("sdpa") if a.len() >= 2 => {
            let (r, k, g) = (num("--rank", 41), num("--reps", 20), num("--gap-ms", 0) as u64);
            match get("--precision").as_deref() {
                Some("f64") => sdpa::<f64>(&a[1], r, k, g),
                _ => sdpa::<f32>(&a[1], r, k, g),
            }
        }
        Some("rows") if a.len() >= 2 => rows(&a[1]),
        Some("fft") if a.len() >= 3 => match (a[1].parse(), a[2].parse()) {
            (Ok(nr), Ok(nc)) => fft(nr, nc, num("--batch", 41), num("--reps", 20)),
            _ => Err("fft NR NC must be integers".into()),
        },
        _ => Err("usage: solver-bench-gpu sdpa X.dat-s [--rank R] [--reps K] [--precision f32|f64] [--gap-ms G] | fft NR NC [--batch B] [--reps K] | rows X.dat-s".into()),
    };
    match res {
        Ok(v) => {
            println!("{v}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(2)
        }
    }
}
