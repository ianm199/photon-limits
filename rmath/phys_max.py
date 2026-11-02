"""Physical floor on R: binary designs maximizing ||P||^2 (any valid R >= 1 + ||P||^2).

Usage: python3 rmath/phys_max.py --L-cells 20 --imchi 1e-4 1e-2 [--starts 8] [--dense instances/dense/NAME]
"""
import argparse, json, time
import numpy as np
import ldos_qc as L
import designs


def load_dense(base, N):
    G = np.fromfile(base + ".G.c128", dtype="<c16").reshape(N, N)
    Ei = np.fromfile(base + ".Ei.c128", dtype="<c16")
    g = np.fromfile(base + ".gsrc.c128", dtype="<c16")
    spec = json.load(open(base + ".spec.json"))
    return L.from_dense(G, Ei, g, spec["scale"], spec["rho_vac"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, required=True)
    ap.add_argument("--imchi", type=float, nargs="+", default=[1e-4])
    ap.add_argument("--starts", type=int, default=8)
    ap.add_argument("--dense")
    ap.add_argument("--out")
    a = ap.parse_args()
    t = time.time()
    if a.dense:
        prob = load_dense(a.dense, a.L_cells ** 2)
    else:
        prob, _ = L.build(a.L_cells, 1e-4)
    res = []
    for ic in a.imchi:
        chi = complex(5.0, ic)
        v, m = designs.search(prob, chi, "norm2", starts=a.starts)
        ve, me = designs.search(prob, chi, "eta", starts=a.starts)
        Pe = L.forward(prob, chi, me)
        r = dict(L_cells=a.L_cells, imchi=ic, max_norm2_P=v, fill=float(m.mean()),
                 eta_of_max_norm2=L.eta_of(prob, L.forward(prob, chi, m)),
                 max_eta=ve, norm2_of_max_eta=float(np.vdot(Pe, Pe).real),
                 mask_norm2="".join("1" if b else "0" for b in m),
                 mask_eta="".join("1" if b else "0" for b in me), seconds=round(time.time() - t, 1))
        print(json.dumps({k: v for k, v in r.items() if not k.startswith("mask")}), flush=True)
        res.append(r)
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
