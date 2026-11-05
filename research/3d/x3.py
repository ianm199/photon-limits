"""X3: the 2D dense pipeline on 3D per-component instances. (docs/3d-plan.md)

  x3.py PROBLEM.npz --chi 5+0.1j [--eps 0] [--sdpa-full FULL.dat-s]

Writes a dense-ldos-v1 spec and G file from an X2 problem (N = 3 x voxels, one constraint
per field component), solves it with ipm/ldos_ipm_gpu.py on CPU (--gop dense: 3D G has no
Toeplitz structure) and certifies it with `certify dense-ldos`. The normalization uses the
theta and kappa that build_g4.best_direction picks, as X2 does, so the certified value is
comparable with X2's CSDP value on the same problem. --sdpa-full also runs ipm/sdpa_ipm.py on
an X2 full 3x3 SDPA file and certifies it with `certify --sdpa`, to time it against CSDP.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "builder"))
import ldos  # noqa: E402
from build_g4 import best_direction  # noqa: E402

RUN_DIR = os.environ.get("RUN_DIR", ".")
CERT = os.path.join(ROOT, "certifier", "target", "release", "certify")
T0 = time.time()


def emit(rec):
    if any(k.endswith("error") for k in rec):
        FAILED.append(rec.get("case"))
    rec = {"wall_s": round(time.time() - T0, 3), **rec}
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)


class Prob:
    pass


def write_spec(z, chi, tag):
    p = Prob()
    p.G, p.E_i, p.g_src, p.rho_vac = z["G"], z["E_i"], z["g_src"], float(z["rho_vac"])
    N = p.G.shape[0]
    _, Cs, n = ldos.sdp_data_sparse(p, chi)
    tg = None if n < 800 else np.linspace(-math.pi, math.pi, 37)[:-1]
    theta, kappa, lam, _ = best_direction(Cs, n, tg)
    gpath = os.path.join(RUN_DIR, f"{tag}.G.c128")
    raw = np.ascontiguousarray(p.G, dtype="<c16").tobytes()
    open(gpath, "wb").write(raw)
    spec = {
        "format": "dense-ldos-v1",
        "name": tag,
        "n_px": N,
        "g_sha256": hashlib.sha256(raw).hexdigest(),
        "g_file": os.path.basename(gpath),
        "chi": {"re": chi.real, "im": chi.imag},
        "incident_field": {"re": [float(v) for v in p.E_i.real], "im": [float(v) for v in p.E_i.imag]},
        "source_coupling": {"re": [float(v) for v in p.g_src.real], "im": [float(v) for v in p.g_src.imag]},
        "rho_vac": p.rho_vac,
        "normalization": {"theta": theta, "w_re": math.sin(theta), "w_im": math.cos(theta), "kappa": kappa},
        "sense": {"scale": float(z["scale"]), "offset": 1.0},
        "identity_direction_index": 2 * N + 1,
        "provenance": "research/3d/x3.py from an X2 problem .npz; components are the 'pixels'",
    }
    spath = os.path.join(RUN_DIR, f"{tag}.spec.json")
    json.dump(spec, open(spath, "w"))
    return spath, gpath, dict(theta=theta, kappa=kappa, lambda_min_F_nu=lam, N=N)


def run(cmd):
    t = time.perf_counter()
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
    return r, round(time.perf_counter() - t, 2)


FAILED = []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("problem")
    ap.add_argument("--chi", type=complex, nargs="+", default=[5 + 0.1j])
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--sdpa-full", nargs="*", default=[])
    a = ap.parse_args()
    z = np.load(a.problem)
    base = os.path.basename(a.problem).replace("-problem.npz", "")
    for chi in a.chi:
        tag = f"{base}-chi{chi.real:g}+{chi.imag:g}i-comp"
        spath, gpath, info = write_spec(z, chi, tag)
        out = os.path.join(RUN_DIR, f"{tag}-ipm")
        r, secs = run([sys.executable, "ipm/ldos_ipm_gpu.py", "--spec", spath, "--g", gpath, "--out", out,
                       "--device", "cpu", "--gop", "dense", "--eps", str(a.eps)])
        rec = {"case": "x3-ipm", "problem": base, "chi": str(chi), **info, "ipm_s": secs, "eps": a.eps}
        if r.returncode != 0:
            rec["ipm_error"] = (r.stderr or r.stdout)[-800:]
            emit(rec)
            continue
        res = json.load(open(os.path.join(out, "result.json")))
        fin = res.get("final", {})
        rec.update(iters=res.get("iters"), stop=fin.get("stop"), gap=fin.get("gap"), pinf=fin.get("pinf"),
                   dinf=fin.get("dinf"), eta_dual_raw=res.get("eta_dual_raw"), eta_primal=res.get("eta_primal"),
                   trace_X=res.get("trace_X"))
        c, csecs = run([CERT, "dense-ldos", "--spec", spath, "--g", gpath, "--y", os.path.join(out, "y.npy"),
                        "--out", os.path.join(out, "certificate.json")])
        rec["certify_s"] = csecs
        cp = os.path.join(out, "certificate.json")
        if os.path.exists(cp):
            cj = json.load(open(cp))
            rec["certificate"] = {k: v for k, v in cj.items() if not isinstance(v, (list, dict))}
        else:
            rec["certify_error"] = (c.stderr or c.stdout)[-800:]
        emit(rec)
    for dat in a.sdpa_full:
        out = os.path.join(RUN_DIR, os.path.basename(dat)[:-6] + "-sdpa-ipm")
        r, secs = run([sys.executable, "ipm/sdpa_ipm.py", "--sdpa", dat, "--out", out])
        rec = {"case": "x3-sdpa-ipm", "sdpa": os.path.basename(dat), "sdpa_ipm_s": secs}
        if r.returncode != 0:
            rec["error"] = (r.stderr or r.stdout)[-800:]
            emit(rec)
            continue
        rp = os.path.join(out, "result.json")
        if os.path.exists(rp):
            res = json.load(open(rp))
            rec.update({k: res[k] for k in ("iters", "status", "stop", "wall_s", "m", "n") if k in res})
        ys = [f for f in ("y.npy", "y_last.npy") if os.path.exists(os.path.join(out, f))]
        if ys:
            ytxt = os.path.join(out, "y.txt")
            np.savetxt(ytxt, np.load(os.path.join(out, ys[0])), fmt="%.17g")
            c, csecs = run([CERT, "--sdpa", dat, "--meta", dat[:-6] + ".json", "--y", ytxt,
                            "--out", os.path.join(out, "certificate.json")])
            cp = os.path.join(out, "certificate.json")
            rec["certify_s"] = csecs
            if os.path.exists(cp):
                cj = json.load(open(cp))
                rec["certificate"] = {k: v for k, v in cj.items() if not isinstance(v, (list, dict))}
            else:
                rec["certify_error"] = (c.stderr or c.stdout)[-800:]
        emit(rec)


if __name__ == "__main__":
    main()
    sys.exit(1 if FAILED else 0)
