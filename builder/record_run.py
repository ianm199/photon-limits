"""Records a CSDP run that happened elsewhere (a CPU pod): reads the run folder's
csdp.log and y.txt, writes result.json, certifies y with certifier/bin/certify
(black box), and appends a ledger line.

Usage: python3 builder/record_run.py runs/<run> instances/<name>.dat-s --hardware "cpu-pod c8a.4xlarge"
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sdpa_write import sha256_file  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STATUS = {0: "solved", 1: "primal_infeasible", 2: "dual_infeasible", 3: "partial_success",
          4: "max_iter", 5: "stuck_at_edge_primal", 6: "stuck_at_edge_dual",
          7: "lack_of_progress", 8: "singular_or_error", 9: "numerical_error"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("datfile")
    ap.add_argument("--hardware", required=True)
    args = ap.parse_args()
    name = os.path.basename(args.datfile)[: -len(".dat-s")]
    meta_path = args.datfile[: -len(".dat-s")] + ".json"
    meta = json.load(open(meta_path))
    sha = sha256_file(args.datfile)
    if sha != meta["sha256"]:
        raise SystemExit("sha256 mismatch")
    log = open(os.path.join(args.run_dir, "csdp.log")).read()
    ex = re.search(r"exit=(\d+) secs=(\d+)", log)
    code, secs = int(ex.group(1)), int(ex.group(2))
    grab = lambda lbl: (lambda mm: float(mm.group(1)) if mm else None)(  # noqa: E731
        re.search(lbl + r"\s*[:=]\s*([-+0-9.eE]+)", log))
    y = np.array([float(v) for v in open(os.path.join(args.run_dir, "y.txt")).read().split()])
    c = None
    # c is the SDPA header vector; read it with the independent reader's tokenizer
    from sdpa_read import read_sdpa  # noqa: E402
    data = read_sdpa(args.datfile)
    c = data.c
    if y.shape[0] != data.m:
        raise SystemExit(f"y has {y.shape[0]} entries, expected {data.m}")
    obj = float(c @ y)
    phys = meta["sense"]["scale"] * obj + meta["sense"]["offset"]
    cert_path = os.path.join(args.run_dir, "certificate.json")
    with open(cert_path, "w") as f:
        subprocess.run([os.path.join(ROOT, "certifier", "bin", "certify"), "--sdpa", args.datfile,
                        "--meta", meta_path, "--y", os.path.join(args.run_dir, "y.txt")],
                       stdout=f, stderr=subprocess.DEVNULL, check=False)
    cert = json.load(open(cert_path))
    certified = cert.get("certified_physical_bound") if cert.get("status") == "certified" else None
    result = dict(instance=name, sha256=sha, solver="csdp", solver_version="6.1.1 (nixpkgs fe13242)",
                  hardware=args.hardware, status=STATUS.get(code, f"exit_{code}"), wall_s=secs,
                  iterations=(int(re.findall(r"^Iter:\s*(\d+)", log, flags=re.M)[-1])
                              if re.findall(r"^Iter:\s*(\d+)", log, flags=re.M) else None),
                  solver_primal_obj=grab("Primal objective value"),
                  solver_dual_obj=grab("Dual objective value"),
                  objective=obj, physical_bound=phys, certified_physical_bound=certified,
                  certificate_status=cert.get("status"),
                  correction_t=(cert.get("correction") or {}).get("t"))
    json.dump(result, open(os.path.join(args.run_dir, "result.json"), "w"), indent=2)
    ledger = dict(time=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), instance=name,
                  sha256=sha, solver="csdp-6.1.1", hardware=args.hardware, status=result["status"],
                  objective=obj, physical_bound=phys, certified_bound=certified, usd=0,
                  run_dir=os.path.relpath(os.path.abspath(args.run_dir), ROOT),
                  note="pod cost is on the slot-builder pod line")
    with open(os.path.join(ROOT, "ledger.jsonl"), "a") as f:
        f.write(json.dumps(ledger) + "\n")
    print(json.dumps({k: result[k] for k in ("instance", "status", "wall_s", "objective", "physical_bound",
                                             "certified_physical_bound", "correction_t")}))


if __name__ == "__main__":
    main()
