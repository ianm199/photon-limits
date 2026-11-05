import sys, numpy as np
sys.path.insert(0, "ipm"); sys.path.insert(0, "research/bracket")
import ldos_ipm, primal_bracket as pb
spec, G, E, g, chi = ldos_ipm.load_instance("ipm/specs/ldos-L0p5-imchi4-k.json", "instances/dense/g4-ldos-L0p5-imchi4.G.c128")
pr = ldos_ipm.Problem(G, E, g, chi, spec["rho_vac"])
N = pr.N
for it in ("064", "066", "068"):
    Xh = np.load(f"{sys.argv[1]}/X_it{it}.npy")
    Y = np.triu(Xh); Y = Y + np.triu(Y, 1).conj().T; Y[np.diag_indices(N + 1)] = np.real(np.diag(Xh)); Y[N, N] = 1.0
    r = -np.einsum("jl,lj->j", pr.K, Y[:, :N])
    D = np.zeros_like(Y); D[N, :N] = -r / E; D[:N, N] = np.conj(D[N, :N])
    Xt = Y + D
    res = pr.A(Xt) - pr.b
    d = np.real(np.diag(Y)); e = np.round(-np.log2(d) / 2); Dg = 2.0**e
    lmY = np.linalg.eigvalsh(Y * Dg[:, None] * Dg[None, :]).min()
    lmX = np.linalg.eigvalsh(Xt).min()
    f = np.real(np.vdot(pr.F0, Xt)); sc = spec["sense"]
    print(it, "resid_after", np.abs(res).max(), "resid_before", np.abs(r).max(), "lmin(DYD)", lmY, "lmin(X~)", lmX, "eta(X~)", sc["offset"] + sc["scale"] * f)
