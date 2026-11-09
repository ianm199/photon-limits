# Eigenpairs of (F_X, Id) nearest a shift just below the bad eigenvalue, with diagnostics and
# the operator gaps to the solver's mirror-averaged U (s), the raw file U (f) and a plain-LU rebuild (p).
c = cnt
sig = next(s for s in (-1e-8, -1e-7, -1e-6, -1e-5) if c.get(f"X@{s:g}", 1) == 0) * 1.5
log("shift", sig)
th, X, rr, luX = core.eig_near(Fs["X"], Id, sig, k=16, iters=60, tol=1e-9, tag="X")
log("theta", th[:10], "res", rr[:10])
diags = []
for i in range(6):
    d, Q, P = core.diagnose(X[:, i], S, Ux, Id, Fs["X"], th[i], others={k: Fs[k] for k in ("s", "f", "p")}, p_mirror=pm)
    d["res"] = float(rr[i]); diags.append(d)
    log(i, json.dumps(d))
    if i < 3:
        core.save_vec(f"q/003-vec{i}.npz", x=X[:, i], Q=Q, P=P, theta=th[i])
json.dump(dict(shift=sig, theta=th.tolist(), res=rr.tolist(), diag=diags), open(f"q/003-eig-{yname}.json", "w"), indent=1)
# The solver's own operator: count and nearest eigenvalues to 0 in its own metric.
Ids = probs["s"].Id.tocsc()
th_s, X_s, rr_s, _ = core.eig_near(Fs["s"], Ids, 0.0, k=16, iters=40, tol=1e-9, tag="s")
log("solver operator nearest 0:", th_s[:8], "res", rr_s[:8])
json.dump(dict(theta=th_s.tolist(), res=rr_s.tolist()), open(f"q/003-solver-eig-{yname}.json", "w"), indent=1)
