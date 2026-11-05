use std::path::PathBuf;
use std::process::ExitCode;

use certify::certify::{FileOptions, certify_with};
use certify::dense_certify::{DenseOptions, Margin, certify_dense};
use certify::sandwich::sandwich;
use certify::sparse_certify::{SparseOptions, certify_sparse};
use certify::to_canonical_json;

const USAGE: &str = "usage:
  certify --sdpa X.dat-s --meta X.json --y Y [--out R.json] [--trace-dual Z]
  certify sandwich --result R.json --fom VALUE [--tolerance T]
  certify dense-ldos --spec S.json --g G.bin --y Y [--out R.json] [--threads N] [--margin file|tight]
  certify sparse-ldos --spec S.json --y Y [--out R.json] [--threads N] [--verbose 1]

exit codes: 0 certified / consistent, 2 refused, 3 sandwich violation, 64 usage";

fn take(args: &[String], flag: &str) -> Option<String> {
    args.iter()
        .position(|a| a == flag)
        .and_then(|i| args.get(i + 1))
        .cloned()
}

fn known(args: &[String], flags: &[&str]) -> bool {
    let mut i = 0;
    while i < args.len() {
        if !flags.contains(&args[i].as_str()) || i + 1 >= args.len() {
            return false;
        }
        i += 2;
    }
    true
}

fn usage() -> ExitCode {
    eprintln!("{USAGE}");
    ExitCode::from(64)
}

fn main() -> ExitCode {
    if let Err(e) = certify::exact::check_fp_env() {
        eprintln!("REFUSED: {e}");
        return ExitCode::from(2);
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(String::as_str) == Some("sandwich") {
        let rest = &args[1..];
        if !known(rest, &["--result", "--fom", "--tolerance"]) {
            return usage();
        }
        let (Some(result), Some(fom)) = (take(rest, "--result"), take(rest, "--fom")) else {
            return usage();
        };
        let tol = take(rest, "--tolerance").unwrap_or_else(|| "0".to_owned());
        let out = match std::fs::read(&result) {
            Ok(bytes) => sandwich(&bytes, &fom, &tol),
            Err(e) => {
                eprintln!("SANDWICH FAILED: cannot read {result}: {}", e.kind());
                return ExitCode::from(3);
            }
        };
        print!("{}", to_canonical_json(&out.json));
        if out.consistent {
            return ExitCode::SUCCESS;
        }
        eprintln!(
            "SANDWICH FAILED: {}",
            out.json
                .get("status")
                .and_then(|s| s.as_str())
                .unwrap_or("")
        );
        return ExitCode::from(3);
    }

    if args.first().map(String::as_str) == Some("sparse-ldos") {
        let rest = &args[1..];
        if !known(rest, &["--spec", "--y", "--out", "--threads", "--verbose"]) {
            return usage();
        }
        let (Some(spec), Some(y)) = (take(rest, "--spec"), take(rest, "--y")) else {
            return usage();
        };
        let mut opts = SparseOptions::default();
        if let Some(t) = take(rest, "--threads") {
            match t.parse::<usize>() {
                Ok(k) if k >= 1 => opts.threads = k,
                _ => return usage(),
            }
        }
        match take(rest, "--verbose").as_deref() {
            None | Some("0") => {}
            Some("1") => opts.verbose = true,
            Some(_) => return usage(),
        }
        let out = certify_sparse(&PathBuf::from(spec), &PathBuf::from(y), &opts);
        return emit(&out, take(rest, "--out"));
    }

    if args.first().map(String::as_str) == Some("dense-ldos") {
        let rest = &args[1..];
        if !known(
            rest,
            &["--spec", "--g", "--y", "--out", "--threads", "--margin"],
        ) {
            return usage();
        }
        let (Some(spec), Some(g), Some(y)) =
            (take(rest, "--spec"), take(rest, "--g"), take(rest, "--y"))
        else {
            return usage();
        };
        let mut opts = DenseOptions {
            verbose: true,
            ..DenseOptions::default()
        };
        match take(rest, "--margin").as_deref() {
            None | Some("file") => {}
            Some("tight") => opts.margin = Margin::Tight,
            Some(_) => return usage(),
        }
        if let Some(t) = take(rest, "--threads") {
            match t.parse::<usize>() {
                Ok(k) if k >= 1 => opts.threads = k,
                _ => return usage(),
            }
        }
        let out = certify_dense(
            &PathBuf::from(spec),
            &PathBuf::from(g),
            &PathBuf::from(y),
            &opts,
        );
        return emit(&out, take(rest, "--out"));
    }

    if !known(&args, &["--sdpa", "--meta", "--y", "--out", "--trace-dual"]) {
        return usage();
    }
    let (Some(sdpa), Some(meta), Some(y)) = (
        take(&args, "--sdpa"),
        take(&args, "--meta"),
        take(&args, "--y"),
    ) else {
        return usage();
    };
    let opts = FileOptions {
        trace_dual: take(&args, "--trace-dual").map(PathBuf::from),
    };
    let out = certify_with(
        &PathBuf::from(sdpa),
        &PathBuf::from(meta),
        &PathBuf::from(y),
        &opts,
    );
    emit(&out, take(&args, "--out"))
}

fn emit(out: &certify::certify::Outcome, path: Option<String>) -> ExitCode {
    let text = to_canonical_json(&out.json);
    if let Some(path) = path
        && let Err(e) = std::fs::write(&path, &text)
    {
        eprintln!("cannot write {path}: {}", e.kind());
        return ExitCode::from(2);
    }
    print!("{text}");
    if out.is_certified() {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(2)
    }
}
