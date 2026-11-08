"""Read-only bundle regression gate; writes only to temporary files and --out.

Default: every existing manifest check whose tool is verify2 (SDPA).
--sparse-small: also check the sparse bundles through 2.5 lambda with --residual dd.
--bundle NAME: check that bundle's verify2 checks, or its sparse direct dual.
--all-sparse: add every sparse bundle (pod only, allow a longer --timeout).

Dense-ldos-only bundles have no verify2 implementation and are never counted
as a pass. No Rust program is run, and no manifest or bundle output is edited.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent.parent
SMALL = {"ldos-L0p5-imchi2-tight", "ldos-L1-imchi2-tight", "ldos-L1-imchi4-princeton",
         "ldos-L2-imchi2-tight", "ldos-L2p5-imchi2-sparse-ipm"}


def resolve(bundle, record):
    if record["location"] == "bundle":
        candidates = [bundle / "inputs" / record["name"]]
    else:
        blob = record["sha256"] + Path(record["name"]).suffix
        candidates = [bundle / "blobs" / blob, ROOT / "bundles/dist/blobs" / blob]
        if os.environ.get("BUNDLE_BLOBS"):
            candidates.insert(0, Path(os.environ["BUNDLE_BLOBS"]) / blob)
    for path in candidates:
        if path.is_file():
            with path.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            if digest != record["sha256"]:
                raise ValueError(f"hash mismatch: {path}")
            return str(path)
    raise FileNotFoundError(f"missing input {record['role']} in {bundle.name}; set BUNDLE_BLOBS")


def planned_checks(manifest, sparse=False):
    checks = [(c, "verify2.py") for c in manifest["checks"] if c["tool"] == "verify2"]
    if sparse:
        direct = [c for c in manifest["checks"] if c["args"][0] == "sparse-ldos"
                  and c["expect"]["correction_applied"] is False]
        if direct:
            c = dict(direct[-1])
            c["args"] = c["args"][1:] + ["--residual", "dd"]
            c["id"] = "verify2-dd"
            checks.append((c, "sparse_ldos.py"))
    return checks


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bundle", action="append")
    ap.add_argument("--sparse-small", action="store_true")
    ap.add_argument("--all-sparse", action="store_true")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=180)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--dense-python", help="optional separate interpreter for the unchanged SDPA checker")
    ap.add_argument("--out")
    args = ap.parse_args()
    records = []
    selected = set(args.bundle or [])
    found = set()
    for path in sorted((ROOT / "bundles").glob("*/manifest.json")):
        name = path.parent.name
        if selected and name not in selected:
            continue
        found.add(name)
        manifest = json.loads(path.read_text())
        sparse = args.all_sparse or bool(selected) or (args.sparse_small and name in SMALL)
        for check, script in planned_checks(manifest, sparse):
            row = dict(bundle=name, check=check["id"], pass_=False)
            t0 = time.monotonic()
            try:
                files = {f["role"]: f for f in manifest["files"]}
                argv = [resolve(path.parent, files[a[1:-1]]) if a.startswith("{") else a for a in check["args"]]
                python = (args.dense_python or args.python) if script == "verify2.py" else args.python
                env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                           NUMBA_NUM_THREADS=str(args.threads))
                with tempfile.TemporaryDirectory(prefix="verify2-bundle-") as tmp:
                    out = Path(tmp) / "result.json"
                    command = [python, str(ROOT / "verify2" / script), *argv, "--out", str(out)]
                    if script == "sparse_ldos.py":
                        command += ["--threads", str(args.threads)]
                    proc = subprocess.run(command, env=env, capture_output=True, text=True, timeout=args.timeout)
                    result = json.loads(out.read_text()) if out.exists() else {}
                got = {k: result.get(k) for k in ("status", "certified_physical_bound", "certified_objective")}
                got["correction_applied"] = result.get("correction", {}).get("applied")
                row.update(pass_=proc.returncode == 0 and got == check["expect"], got=got, expected=check["expect"])
                if result.get("attempts"):
                    row["proof"] = result["attempts"][-1]
                    row["margin_ratio"] = result["shift"] / row["proof"]["error_bound"]
                if not row["pass_"]:
                    row["stderr"] = proc.stderr[-4000:]
            except (OSError, ValueError, subprocess.TimeoutExpired) as e:
                row["error"] = str(e)
            row["wall_s"] = round(time.monotonic() - t0, 2)
            records.append(row)
            print(json.dumps(row), flush=True)
    if selected - found:
        ap.error(f"unknown bundles: {sorted(selected - found)}")
    if args.out:
        Path(args.out).write_text("".join(json.dumps(r) + "\n" for r in records))
    if not records or not all(r["pass_"] for r in records):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
