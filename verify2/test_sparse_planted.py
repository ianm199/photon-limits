"""Planted duals for verify2's sparse-ldos mode on the 0.5λ field-form instance.

Runs sparse_ldos.py on the eight planted duals of
runs/20261102T200000Z-desktop-sparse-cert/planted (with certifier/'s results
from that run) and on y_m scaled below the IPM dual. A dual that certifier/
could only certify through a correction must be refused here, since
sparse_ldos.py does not correct; a dual it certified unchanged must certify
here to the same value. A dual with y_m lowered must never certify below the
IPM bound by more than its own slack (eigvalsh in planted/eigvalsh.txt).
Writes results/sparse_planted.jsonl. Exit 0 when every case passes.
"""

import json
import os
import subprocess
import sys
import tempfile

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)
run = os.path.join(root, "runs/20261102T200000Z-desktop-sparse-cert")
spec = os.path.join(run, "specs/L0p5-imchi2.json")
planted = os.path.join(run, "planted")
base_y = np.load(os.path.join(root, "runs/20261102T165500Z-desktop-l1route-L0p5-imchi2-eps1e-10-ipm/y.npy"))
base_bound = 1.6465721695572666


def verify(y_path):
    with tempfile.NamedTemporaryFile(suffix=".json") as out:
        subprocess.run([sys.executable, os.path.join(here, "sparse_ldos.py"), "--spec", spec, "--y", y_path,
                        "--out", out.name, "--threads", "8"], capture_output=True)
        with open(out.name) as f:
            return json.load(f)


cases = []
for name in ("negated", "rand-0.001", "rand-1e-05", "rand-1e-08",
             "ym-minus-0.01", "ym-minus-0.0001", "ym-minus-1e-06", "ym-minus-1e-09"):
    cert = json.load(open(os.path.join(planted, f"{name}.sparse.json")))
    cases.append((name, os.path.join(planted, f"{name}.txt"),
                  "certify" if not cert["correction"]["applied"] else "refuse",
                  cert["certified_physical_bound"] if not cert["correction"]["applied"] else None))

tmp = tempfile.mkdtemp()
for name, factor in (("ym-times-0.5", 0.5), ("ym-times-0.999", 0.999), ("ym-zero", 0.0), ("ym-times-1-1e-6", 1 - 1e-6)):
    y = base_y.copy()
    y[-1] *= factor
    p = os.path.join(tmp, f"{name}.npy")
    np.save(p, y)
    cases.append((name, p, "refuse", None))

ok = True
with open(os.path.join(here, "results/sparse_planted.jsonl"), "w") as log:
    for name, path, want, value in cases:
        r = verify(path)
        got = "certify" if r["status"] == "certified" else "refuse"
        good = got == want and (value is None or r["certified_physical_bound"] == value)
        # Lowered y_m below the IPM dual by more than rounding must never certify.
        if got == "certify" and r["certified_physical_bound"] < base_bound - 1e-6:
            good = False
        ok &= good
        rec = {"case": name, "want": want, "got": got, "certifier_value": value,
               "verify2_value": r.get("certified_physical_bound"), "status": r["status"][:120], "pass": good}
        log.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
