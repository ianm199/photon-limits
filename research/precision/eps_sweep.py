"""Per-iteration conditioning of the dense LDOS IPM (ipm/ldos_ipm.py), for one ε.

Logs, after each step: extreme eigenvalues of the Schur matrix M, λ_min and λ_max of X and S,
‖Rd‖_F, λ_min of F(y) = At(y) - F0 evaluated in binary64, and the scale u ‖|F(y)|‖_F of its
evaluation error. Writes the final dual in the certifier's SDPA convention as y.npy.

Usage: eps_sweep.py --spec S.json --g G.c128 --out DIR --eps E [--dstall 1e-8] [--every 1]
"""
import argparse, json, os, sys, time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "ipm"))
import ldos_ipm  # noqa: E402

U = 2.0**-53


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--g", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=0.0)
    ap.add_argument("--dstall", type=float, default=1e-8)
    ap.add_argument("--max-iter", type=int, default=100)
    ap.add_argument("--every", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    spec, G, E, g, chi = ldos_ipm.load_instance(a.spec, a.g)
    pr = ldos_ipm.Problem(G, E, g, chi, spec["rho_vac"], eps=a.eps)
    N = pr.N
    diag = open(os.path.join(a.out, "diag.jsonl"), "w", buffering=1)

    def on_iter(it, y):
        if it % a.every:
            return
        f = sys._getframe(1).f_locals
        M, X, S, Rd = f["M"], f["X"], f["S"], f["Rd"]
        em = np.linalg.eigvalsh(M)
        ex = np.linalg.eigvalsh(X)
        es = np.linalg.eigvalsh(S)
        F = pr.At(y) - pr.F0
        ef = np.linalg.eigvalsh(F)
        h = f["hist"][-1]
        rec = dict(it=it, gap=h["gap"], mu=h["mu"], pinf=h["pinf"], dinf=h["dinf"],
                   M_min=float(em[0]), M_max=float(em[-1]), M_cond=float(em[-1] / max(em[0], 1e-300)),
                   X_min=float(ex[0]), X_max=float(ex[-1]), X_tr=float(np.sum(ex)),
                   S_min=float(es[0]), S_max=float(es[-1]), S_6=[float(v) for v in es[:6]],
                   Rd_F=float(np.linalg.norm(f["Rd"])), F_min=float(ef[0]),
                   F_absF=float(np.linalg.norm(np.abs(F))), u_absF=float(U * np.linalg.norm(np.abs(F))),
                   y_max=float(np.max(np.abs(y))))
        diag.write(json.dumps(rec) + "\n")

    t0 = time.time()
    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, y, S, hist = ldos_ipm.solve(pr, max_iter=a.max_iter, tol=1e-9, ptol=1e-8, dstall=a.dstall, log=log,
                                       on_iter=on_iter)
    nz = spec["normalization"]
    np.save(os.path.join(a.out, "y.npy"), ldos_ipm.sdpa_y(y, N, nz["kappa"], nz["w_re"], nz["w_im"]))
    sc = spec["sense"]
    res = dict(eps=a.eps, iters=len(hist), wall_s=round(time.time() - t0, 1), final=hist[-1],
               eta_dual_raw=sc["offset"] + sc["scale"] * y[2 * N],
               eta_primal=sc["offset"] + sc["scale"] * float(np.real(np.vdot(pr.F0, X))),
               trace_X=float(np.real(np.trace(X))))
    json.dump(res, open(os.path.join(a.out, "result.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
