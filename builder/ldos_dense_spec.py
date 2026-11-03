"""Writes a dense-ldos-v1 certifier spec from a builder spec in instances/dense/.

  ldos_dense_spec.py --src instances/dense/ldos-L1.spec.json --imchi 1e-2 --kappa 1100 --out S.json

theta = 0 (w_re = 0, w_im = 1), the normalization of the G5b files above 0.5 lambda.
"""
import argparse, hashlib, json, os
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True)
    ap.add_argument("--imchi", type=float, required=True)
    ap.add_argument("--kappa", type=float, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    s = json.load(open(a.src))
    d = os.path.dirname(os.path.abspath(a.src))

    def vec(key):
        raw = open(os.path.join(d, s[key]["file"]), "rb").read()
        assert hashlib.sha256(raw).hexdigest() == s[key]["sha256"], key
        return np.frombuffer(raw, dtype="<c16")

    E, g = vec("E_i"), vec("g_src")
    N = s["G"]["shape"][0]
    assert len(E) == N and len(g) == N
    out = {
        "format": "dense-ldos-v1",
        "name": f"{s['name']}-imchi{a.imchi:g}",
        "n_px": N,
        "g_sha256": s["G"]["sha256"],
        "g_file": os.path.relpath(os.path.join(d, s["G"]["file"]), os.path.dirname(os.path.abspath(a.out))),
        "chi": {"re": 5.0, "im": a.imchi},
        "incident_field": {"re": [float(v) for v in E.real], "im": [float(v) for v in E.imag]},
        "source_coupling": {"re": [float(v) for v in g.real], "im": [float(v) for v in g.imag]},
        "rho_vac": s["rho_vac"],
        "normalization": {"theta": 0.0, "w_re": 0.0, "w_im": 1.0, "kappa": a.kappa},
        "sense": {"scale": s["scale"], "offset": 1.0},
        "identity_direction_index": 2 * N + 1,
        "provenance": f"builder/ldos_dense_spec.py from {a.src}",
    }
    json.dump(out, open(a.out, "w"))


if __name__ == "__main__":
    main()
