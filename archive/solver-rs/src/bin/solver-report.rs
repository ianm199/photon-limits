//! Summarizes run directories.
//!
//! `solver-report RUN` prints a summary and kernel profile and writes
//! RUN/chart.svg (residuals by iteration; raw dual objective and certified
//! bound against solver wall time). `solver-report --table RUN...` prints
//! one markdown row per run.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use serde_json::Value;

fn read_json(p: &Path) -> Result<Value, String> {
    let s = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
    serde_json::from_str(&s).map_err(|e| format!("{}: {e}", p.display()))
}

fn read_jsonl(p: &Path) -> Result<Vec<Value>, String> {
    let s = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
    s.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).map_err(|e| format!("{}: {e}", p.display())))
        .collect()
}

struct Run {
    dir: PathBuf,
    config: Value,
    summary: Value,
    trace: Vec<Value>,
    timing: Vec<Value>,
    certs: Vec<Value>,
}

impl Run {
    fn load(dir: &Path) -> Result<Run, String> {
        Ok(Run {
            dir: dir.into(),
            config: read_json(&dir.join("config.json"))?,
            summary: read_json(&dir.join("summary.json"))?,
            trace: read_jsonl(&dir.join("trace.jsonl"))?,
            timing: read_jsonl(&dir.join("timing.jsonl"))?,
            certs: read_jsonl(&dir.join("certify.jsonl")).unwrap_or_default(),
        })
    }

    fn elapsed_s(&self, iter: u64) -> Option<f64> {
        self.timing
            .iter()
            .find(|t| t["iter"].as_u64() == Some(iter))
            .and_then(|t| t["elapsed_ns"].as_f64())
            .map(|ns| ns * 1e-9)
    }

    fn total_s(&self) -> f64 {
        self.timing.last().and_then(|t| t["elapsed_ns"].as_f64()).unwrap_or(0.0) * 1e-9
    }

    fn inner_total(&self) -> u64 {
        self.trace.iter().filter_map(|r| r["inner_iters"].as_u64()).sum()
    }
}

fn f(v: &Value) -> String {
    match v.as_f64() {
        Some(x) => format!("{x:.10}"),
        None => "—".into(),
    }
}

fn e(v: &Value) -> String {
    match v.as_f64() {
        Some(x) => format!("{x:.1e}"),
        None => "—".into(),
    }
}

/// Kernel totals: (name, calls, flops, ns).
fn kernel_totals(run: &Run) -> Vec<(String, u64, u64, u64)> {
    let mut out: Vec<(String, u64, u64, u64)> = Vec::new();
    for r in &run.trace {
        for k in r["kernels"].as_array().into_iter().flatten() {
            let name = k["kernel"].as_str().unwrap_or("?").to_owned();
            let (c, fl) = (k["calls"].as_u64().unwrap_or(0), k["flops"].as_u64().unwrap_or(0));
            match out.iter_mut().find(|x| x.0 == name) {
                Some(x) => {
                    x.1 += c;
                    x.2 += fl;
                }
                None => out.push((name, c, fl, 0)),
            }
        }
    }
    let mut untimed = 0;
    for t in &run.timing {
        untimed += t["untimed_ns"].as_u64().unwrap_or(0);
        for k in t["kernels"].as_array().into_iter().flatten() {
            let name = k["kernel"].as_str().unwrap_or("?");
            if let Some(x) = out.iter_mut().find(|x| x.0 == name) {
                x.3 += k["ns"].as_u64().unwrap_or(0);
            }
        }
    }
    out.push(("untimed".into(), 0, 0, untimed));
    out
}

fn summary(run: &Run) -> String {
    let mut s = String::new();
    let c = &run.config;
    let sm = &run.summary;
    let _ = writeln!(s, "# {}\n", run.dir.display());
    let _ = writeln!(
        s,
        "instance `{}`, precision {}, complex-native {}, row scaling {}, deterministic {}\n",
        c["instance"].as_str().unwrap_or("?"),
        c["precision"].as_str().unwrap_or("?"),
        c["complex_native"],
        c["row_scaling"],
        c["deterministic"]
    );
    let _ = writeln!(s, "| quantity | value |\n|---|---|");
    let _ = writeln!(s, "| status | {} |", sm["status"].as_str().unwrap_or("?"));
    let _ = writeln!(s, "| outer / inner iterations | {} / {} |", sm["outer_iters"], run.inner_total());
    let _ = writeln!(s, "| primal objective ⟨F₀,X⟩ | {} |", f(&sm["primal_obj"]));
    let _ = writeln!(s, "| dual objective cᵀy (not a bound) | {} |", f(&sm["dual_obj"]));
    let _ = writeln!(s, "| final certificate | {} |", cert_cell(&sm["final_certificate"]));
    let _ = writeln!(s, "| expected | {} |", f(&sm["expected"]));
    let _ = writeln!(s, "| pinf / dinf / gap | {} / {} / {} |", e(&sm["pinf"]), e(&sm["dinf"]), e(&sm["gap"]));
    let _ = writeln!(s, "| final rank | {} |", sm["rank"]);
    let _ = writeln!(s, "| solver wall time | {:.4} s |", run.total_s());
    let peak_rss = run.timing.iter().filter_map(|t| t["rss_bytes"].as_u64()).max();
    if let Some(r) = peak_rss {
        let _ = writeln!(s, "| peak RSS | {:.1} MiB |", r as f64 / 1048576.0);
    }
    if let Some(b) = run.trace.last().map(|r| &r["bytes"]) {
        let _ = writeln!(s, "| bytes: factors / lbfgs / operator | {} / {} / {} |", b["factors"], b["lbfgs"], b["operator"]);
    }
    let _ = writeln!(s, "\n## Kernel profile\n");
    let _ = writeln!(s, "| kernel | calls | flops | time (ms) | time share |\n|---|---:|---:|---:|---:|");
    let ks = kernel_totals(run);
    let total: u64 = ks.iter().map(|k| k.3).sum();
    for (name, calls, flops, ns) in &ks {
        let _ = writeln!(
            s,
            "| {name} | {calls} | {flops} | {:.3} | {:.1}% |",
            *ns as f64 * 1e-6,
            100.0 * *ns as f64 / total.max(1) as f64
        );
    }
    let inner = run.inner_total().max(1);
    let _ = writeln!(s, "\nPer inner iteration: {:.1} µs.", total as f64 * 1e-3 / inner as f64);
    if !run.certs.is_empty() {
        let _ = writeln!(s, "\n## Anytime certified bound\n");
        let _ = writeln!(s, "| iter | solver s | status | certified bound | shift t |\n|---:|---:|---|---:|---:|");
        for cr in &run.certs {
            let it = cr["iter"].as_u64().unwrap_or(0);
            let _ = writeln!(
                s,
                "| {it} | {:.4} | {} | {} | {} |",
                run.elapsed_s(it).unwrap_or(f64::NAN),
                cr["status"].as_str().unwrap_or("?"),
                f(&cr["certified_bound"]),
                e(&cr["correction_t"])
            );
        }
    }
    s
}

fn cert_cell(c: &Value) -> String {
    if c.is_null() {
        return "not run".into();
    }
    match c["certified_bound"].as_f64() {
        Some(b) => format!("{b:.10} (certified)"),
        None => format!("not certified ({})", c["status"].as_str().unwrap_or("?")),
    }
}

fn table_row(run: &Run) -> String {
    let c = &run.config;
    let sm = &run.summary;
    let mode = format!(
        "{}{}{}",
        c["precision"].as_str().unwrap_or("?"),
        if c["complex_native"].as_bool() == Some(true) { " cplx" } else { "" },
        if c["row_scaling"].as_bool() == Some(true) { " scaled" } else { "" }
    );
    let cert = sm["final_certificate"]["certified_bound"].as_f64();
    let exp = sm["expected"].as_f64();
    let rel = match (cert, exp) {
        (Some(b), Some(x)) => format!("{:.1e}", (b - x) / x.abs().max(1e-300)),
        _ => "—".into(),
    };
    format!(
        "| {} | {mode} | {} | {} / {} | {} | {} | {rel} | {} | {} | {:.4} |",
        c["instance"].as_str().unwrap_or("?"),
        sm["status"].as_str().unwrap_or("?"),
        sm["outer_iters"],
        run.inner_total(),
        f(&sm["primal_obj"]),
        cert.map(|b| format!("{b:.10}")).unwrap_or_else(|| "not certified".into()),
        e(&sm["pinf"]),
        sm["rank"],
        run.total_s()
    )
}

const W: f64 = 960.0;
const H: f64 = 400.0;

fn chart(run: &Run) -> String {
    let mut s = String::new();
    let _ = write!(
        s,
        r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="monospace" font-size="11">
<rect width="{W}" height="{H}" fill="#ffffff"/>
"##
    );
    // Panel A: residuals by outer iteration, log10.
    let (ax, ay, aw, ah) = (60.0, 30.0, 380.0, 300.0);
    let iters: Vec<f64> = run.trace.iter().filter_map(|r| r["iter"].as_f64()).collect();
    let xmax = iters.iter().cloned().fold(1.0, f64::max);
    let series = [("pinf", "#1f77b4"), ("dinf", "#d62728"), ("gap", "#2ca02c")];
    let lg = |v: f64| v.max(1e-16).log10();
    let (ylo, yhi) = (-16.0, 2.0);
    frame(&mut s, ax, ay, aw, ah, "relative residuals (log10) by outer iteration");
    for t in [-16, -12, -8, -4, 0] {
        let y = ay + ah * (1.0 - (t as f64 - ylo) / (yhi - ylo));
        let _ = writeln!(s, r##"<text x="{}" y="{}" text-anchor="end">1e{t}</text><line x1="{ax}" x2="{}" y1="{y}" y2="{y}" stroke="#eee"/>"##, ax - 4.0, y + 4.0, ax + aw);
    }
    let _ = writeln!(s, r##"<text x="{}" y="{}" text-anchor="end">{}</text>"##, ax + aw, ay + ah + 14.0, xmax);
    for (k, (name, col)) in series.iter().enumerate() {
        let pts: Vec<String> = run
            .trace
            .iter()
            .filter_map(|r| {
                let x = r["iter"].as_f64()?;
                let v = r[*name].as_f64()?;
                Some(format!("{:.1},{:.1}", ax + aw * x / xmax, ay + ah * (1.0 - (lg(v) - ylo) / (yhi - ylo))))
            })
            .collect();
        let _ = writeln!(s, r#"<polyline fill="none" stroke="{col}" stroke-width="1.5" points="{}"/>"#, pts.join(" "));
        let _ = writeln!(s, r#"<text x="{}" y="{}" fill="{col}">{name}</text>"#, ax + 8.0 + 60.0 * k as f64, ay + 14.0);
    }
    // Panel B: dual objective and certified bound against solver time.
    let (bx, by, bw, bh) = (540.0, 30.0, 380.0, 300.0);
    frame(&mut s, bx, by, bw, bh, "anytime bound vs solver seconds");
    let raw: Vec<(f64, f64)> = run
        .trace
        .iter()
        .filter_map(|r| Some((run.elapsed_s(r["iter"].as_u64()?)?, r["raw_physical_bound"].as_f64()?)))
        .collect();
    let cert: Vec<(f64, f64)> = run
        .certs
        .iter()
        .filter_map(|c| Some((run.elapsed_s(c["iter"].as_u64()?)?, c["certified_bound"].as_f64()?)))
        .collect();
    // Every certified value is a valid bound, so the anytime bound is the
    // running best: the minimum for an upper bound, the maximum for a lower.
    let upper = run.config["sense"]["scale"].as_f64().unwrap_or(1.0) > 0.0;
    let mut best: Vec<(f64, f64)> = Vec::with_capacity(cert.len());
    for &(t, v) in &cert {
        let b = match best.last() {
            Some(&(_, prev)) if (upper && prev <= v) || (!upper && prev >= v) => prev,
            _ => v,
        };
        best.push((t, b));
    }
    // y-range from the later running-best points and the last half of the raw curve.
    let mut ys: Vec<f64> = best.iter().skip(best.len() / 4).map(|p| p.1).collect();
    ys.extend(raw.iter().skip(raw.len() / 2).map(|p| p.1));
    if let Some(&exp) = run.summary["expected"].as_f64().as_ref() {
        ys.push(exp);
    }
    let (mut lo, mut hi) = ys.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &y| (a.min(y), b.max(y)));
    if !lo.is_finite() {
        lo = 0.0;
        hi = 1.0;
    }
    let pad = ((hi - lo) * 0.25).max(1e-9 * hi.abs().max(1.0));
    lo -= pad;
    hi += pad;
    let tmax = raw.iter().chain(&cert).map(|p| p.0).fold(1e-9, f64::max);
    let px = |t: f64| bx + bw * t / tmax;
    let py = |v: f64| by + bh * (1.0 - ((v - lo) / (hi - lo)).clamp(-0.02, 1.02));
    let _ = writeln!(s, r##"<text x="{}" y="{}" text-anchor="end">{:.9}</text><text x="{}" y="{}" text-anchor="end">{:.9}</text>"##, bx - 4.0, by + 8.0, hi, bx - 4.0, by + bh, lo);
    let _ = writeln!(s, r##"<text x="{}" y="{}" text-anchor="end">{:.3} s</text>"##, bx + bw, by + bh + 14.0, tmax);
    if let Some(exp) = run.summary["expected"].as_f64() {
        let _ = writeln!(s, r##"<line x1="{bx}" x2="{}" y1="{y}" y2="{y}" stroke="#999" stroke-dasharray="4 3"/><text x="{}" y="{}" fill="#666">expected</text>"##, bx + bw, bx + bw - 60.0, py(exp) - 4.0, y = py(exp));
    }
    let rp: Vec<String> = raw.iter().map(|p| format!("{:.1},{:.1}", px(p.0), py(p.1))).collect();
    let _ = writeln!(s, r##"<polyline fill="none" stroke="#9467bd" stroke-width="1.2" points="{}"/>"##, rp.join(" "));
    let cp: Vec<String> = best.iter().map(|p| format!("{:.1},{:.1}", px(p.0), py(p.1))).collect();
    let _ = writeln!(s, r##"<polyline fill="none" stroke="#ff7f0e" stroke-width="2" points="{}"/>"##, cp.join(" "));
    for p in &cert {
        let _ = writeln!(s, r##"<circle cx="{:.1}" cy="{:.1}" r="3" fill="#ff7f0e"/>"##, px(p.0), py(p.1));
    }
    let _ = writeln!(s, r##"<text x="{}" y="{}" fill="#9467bd">raw cᵀy (not a bound)</text><text x="{}" y="{}" fill="#ff7f0e">best certified so far (dots: each)</text>"##, bx, by + bh + 28.0, bx + 170.0, by + bh + 28.0);
    let _ = writeln!(s, "</svg>");
    s
}

fn frame(s: &mut String, x: f64, y: f64, w: f64, h: f64, title: &str) {
    let _ = writeln!(
        s,
        r##"<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="none" stroke="#444"/><text x="{x}" y="{}" font-weight="bold">{title}</text>"##,
        y - 8.0
    );
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("usage: solver-report RUN_DIR | solver-report --table RUN_DIR...");
        return ExitCode::from(64);
    }
    if args[0] == "--table" {
        println!(
            "| instance | mode | status | outer / inner | primal ⟨F₀,X⟩ | certified bound | rel. to expected | pinf | rank | solver s |"
        );
        println!("|---|---|---|---|---:|---:|---:|---:|---|---:|");
        for d in &args[1..] {
            match Run::load(Path::new(d)) {
                Ok(r) => println!("{}", table_row(&r)),
                Err(e) => {
                    eprintln!("{e}");
                    return ExitCode::from(2);
                }
            }
        }
        return ExitCode::SUCCESS;
    }
    for d in &args {
        let run = match Run::load(Path::new(d)) {
            Ok(r) => r,
            Err(e) => {
                eprintln!("{e}");
                return ExitCode::from(2);
            }
        };
        print!("{}", summary(&run));
        let svg = run.dir.join("chart.svg");
        if let Err(e) = std::fs::write(&svg, chart(&run)) {
            eprintln!("{}: {e}", svg.display());
            return ExitCode::from(2);
        }
        println!("\nchart: {}", svg.display());
    }
    ExitCode::SUCCESS
}
