use std::path::PathBuf;
use std::process::ExitCode;

use certify::certify::certify;
use certify::sandwich::sandwich;
use certify::to_canonical_json;

const USAGE: &str = "usage:
  certify --sdpa X.dat-s --meta X.json --y Y [--out R.json]
  certify sandwich --result R.json --fom VALUE [--tolerance T]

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

    if !known(&args, &["--sdpa", "--meta", "--y", "--out"]) {
        return usage();
    }
    let (Some(sdpa), Some(meta), Some(y)) = (
        take(&args, "--sdpa"),
        take(&args, "--meta"),
        take(&args, "--y"),
    ) else {
        return usage();
    };
    let out = certify(
        &PathBuf::from(sdpa),
        &PathBuf::from(meta),
        &PathBuf::from(y),
    );
    let text = to_canonical_json(&out.json);
    if let Some(path) = take(&args, "--out")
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
