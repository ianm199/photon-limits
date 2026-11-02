"""Usage: python3 rmath/run_direction.py --L-cells 8 --imchi 1e-4 [--dense BASE] [--theta -0.05] [--out F]"""
import argparse, json, time
import numpy as np
import ldos_qc as L
import direction
import phys_max


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L-cells", type=int, required=True)
    ap.add_argument("--imchi", type=float, nargs="+", default=[1e-4])
    ap.add_argument("--dense")
    ap.add_argument("--thetas", type=float, nargs="+", default=[0.0, -0.05, -0.2, -0.7, -1.3])
    ap.add_argument("--maxiter", type=int, default=3000)
    ap.add_argument("--out")
    ap.add_argument("--save-mu")
    a = ap.parse_args()
    prob = phys_max.load_dense(a.dense, a.L_cells ** 2) if a.dense else L.build(a.L_cells, 1e-4)[0]
    res = []
    for ic in a.imchi:
        chi = complex(5.0, ic)
        d = direction.Direction(prob.G, prob.E_i, chi)
        starts = []
        for th in a.thetas:
            mu, lam = d.theta_start(th)
            if mu is not None:
                f, _ = d.value_grad(mu)
                starts.append((f, th, mu, lam))
        starts.sort(key=lambda s: s[0])
        f0, th0, mu0, lam0 = starts[0]
        mu, f, info = d.optimize(mu0, maxiter=a.maxiter, log_every=200)
        lmin = d.certify(mu, f * (1 + 1e-9))
        r = dict(L_cells=a.L_cells, imchi=ic, theta_starts={str(s[1]): s[0] for s in starts}, start_theta=th0,
                 R_start=f0, R_opt=f, lambda_min_check=lmin, info=info,
                 mu_abs_range=[float(abs(mu).min()), float(abs(mu).max())])
        print(json.dumps(r), flush=True)
        res.append(r)
        if a.save_mu:
            np.save(f"{a.save_mu}-imchi{ic:g}.npy", mu)
    if a.out:
        json.dump(res, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
