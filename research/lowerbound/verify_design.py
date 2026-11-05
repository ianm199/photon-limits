"""Verified lower bound on the LDOS enhancement of one binary design, on a dense-ldos instance.

The design's value on the instance the certifier proves (instances/dense/ldos-L<k>.*) is
eta = 1 - (scale / 2) Re(g_src . (d * E)) / rho_vac with A E = E_i, A = I - G diag(d), d = chi * mask.
A binary design is a rank-one feasible point of the relaxation, so eta is a lower bound on both the
best design and the relaxation optimum of that instance. This script proves an interval around the
computed eta in binary64:

  r      = E_i - A E_hat, bounded componentwise including the rounding of A and of the residual itself;
  R      ~ A^-1 (any matrix), delta >= ||I - R A||_F, proven with the rounding of the product and of A;
  ||E - E_hat||_2 <= ||R||_F ||r||_2 / (1 - delta)  when delta < 1;
  |eta - eta_hat| <= (scale / 2) / rho_vac * ||g_src * d||_2 * ||E - E_hat||_2 + dot-product rounding.

Every rounding allowance uses gamma_k = k u / (1 - k u), doubled for complex arithmetic, and every
norm computed in floating point is inflated by a relative factor that covers its own summation error.
The certified quantities are the stored instance bytes, as for the certifier: errors in building G
and E_i, and the gap to the continuum, are outside this bound.

Usage: verify_design.py --dense-dir instances/dense --tag L1 --designs RUN/designs.jsonl --scores RUN/designs.scores.jsonl --out OUT.json [--gpu]
"""
import argparse, json, os, time
import numpy as np

U = 2.0**-53


def gamma(k):
    return k * U / (1 - k * U)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dense-dir", required=True)
    ap.add_argument("--tag", required=True, help="L1, L2 or L3")
    ap.add_argument("--designs", required=True)
    ap.add_argument("--scores", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--gpu", action="store_true")
    a = ap.parse_args()
    xp = np
    if a.gpu:
        import cupy as xp
    t0 = time.time()

    scores = [json.loads(l) for l in open(a.scores)]
    designs = [json.loads(l) for l in open(a.designs)]
    k = max(range(len(scores)), key=lambda i: scores[i]["score"])
    rec, des = scores[k], designs[k]
    assert des["start"] == rec["start"] and des["L_cells"] == rec["L_cells"]
    Lc = rec["L_cells"]
    N = Lc * Lc
    chi = complex(5.0, rec["imchi"])
    mask = np.array([c == "1" for c in des["mask"]], dtype=float)
    spec_path = os.path.join(a.dense_dir, f"ldos-{a.tag}.spec.json")
    spec = json.load(open(spec_path))
    scale, rho_vac = spec["scale"], spec["rho_vac"]
    base = os.path.join(a.dense_dir, f"ldos-{a.tag}")

    G = xp.asarray(np.fromfile(base + ".G.c128", dtype="<c16").reshape(N, N))
    Ei = xp.asarray(np.fromfile(base + ".Ei.c128", dtype="<c16"))
    gs = xp.asarray(np.fromfile(base + ".gsrc.c128", dtype="<c16"))
    d = xp.asarray(chi * mask)
    ad = xp.abs(d)

    # A = I - G diag(d), formed in floating point; |fl(A) - A| <= 2 gamma_3 (|G| |d| + I) entrywise.
    A = -G * d[None, :]
    A[xp.arange(N), xp.arange(N)] += 1.0
    absGd_F = float(xp.linalg.norm(xp.abs(G) * ad[None, :])) * (1 + 2 * gamma(N * N))
    dA_F = 2 * gamma(3) * (absGd_F + N**0.5)

    E = xp.linalg.solve(A, Ei)
    absE = xp.abs(E)

    # r = E_i - A_exact E_hat. fl(E_i - fl(A) E_hat) differs from E_i - fl(A) E_hat by at most
    # 2 gamma_{N+2} (|E_i| + |fl(A)| |E_hat|), and fl(A) differs from A_exact as above.
    r_hat = Ei - A @ E
    absA_E = xp.abs(A) @ absE
    rb = 2 * gamma(N + 2) * (xp.abs(Ei) + absA_E) + 2 * gamma(3) * ((xp.abs(G) * ad[None, :]) @ absE + absE)
    rb = rb * (1 + 2 * gamma(N + 4))
    rho = (float(xp.linalg.norm(r_hat)) + float(xp.linalg.norm(rb))) * (1 + 2 * gamma(N + 4))

    # delta >= ||I - R A_exact||_F with R = fl(A)^-1 computed by any method.
    R = xp.linalg.inv(A)
    C = R @ A
    C[xp.arange(N), xp.arange(N)] -= 1.0
    R_F = float(xp.linalg.norm(R)) * (1 + 2 * gamma(N * N))
    A_F = float(xp.linalg.norm(A)) * (1 + 2 * gamma(N * N))
    C_F = float(xp.linalg.norm(C)) * (1 + 2 * gamma(N * N))
    delta = (C_F + 2 * gamma(N + 2) * R_F * A_F + R_F * dA_F) * (1 + 4 * U)
    del C, R
    ok = delta < 1
    errE = R_F * rho / (1 - delta) * (1 + 8 * U) if ok else float("inf")

    # eta_hat and the bound on |eta - eta_hat|.
    gd = gs * d
    dot = complex(gd @ E)
    eta_hat = 1.0 - 0.5 * scale * dot.real / rho_vac
    gd_2 = float(xp.linalg.norm(gd)) * (1 + 2 * gamma(N + 4))
    dot_round = 2 * gamma(N + 4) * float(xp.abs(gs) @ (ad * absE)) * (1 + 2 * gamma(N + 4))
    c = 0.5 * scale / rho_vac
    err_eta = (c * (gd_2 * errE + dot_round) + 4 * U * abs(eta_hat)) * (1 + 8 * U)
    lo = eta_hat - err_eta

    out = dict(
        tag=a.tag, L_cells=Lc, imchi=rec["imchi"], design_start=rec["start"], design_radius=rec.get("radius"),
        design_seed=rec.get("seed"), design_line=k, recorded_score=rec["score"], eta_hat=eta_hat,
        verified=bool(ok), eta_error_bound=err_eta, verified_lower_bound=lo if ok else None,
        delta=delta, residual_2=rho, R_F=R_F, A_F=A_F, E_error_2=errE,
        spec=os.path.basename(spec_path), G_bytes=os.path.getsize(base + ".G.c128"),
        backend="cupy" if a.gpu else "numpy", seconds=round(time.time() - t0, 1),
        method="approximate-inverse residual bound (see module docstring); binary64, gamma_k rounding allowances")
    json.dump(out, open(a.out, "w"), indent=1)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
