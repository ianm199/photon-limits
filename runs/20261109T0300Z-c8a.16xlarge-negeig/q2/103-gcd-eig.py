# Bottom eigenpairs of the certifier's operator at the low-loss 10λ GCD final dual.
c = cntG
lo = [s for s in (-1e-14, -1e-13, -1e-12, -1e-11, -1e-10, -1e-9, -1e-8) if f"final@{s:g}" in c]
sig = 1.5 * lo[-1] if c[f"final@{lo[-1]:g}"] == 0 else 10 * lo[-1]
log("gcd shift", sig, c)
FGx = FG["final-m1e-6"]
thG, XG, rrG, luG = core.eig_near(FGx, IdG, sig, k=16, iters=80, tol=1e-12, tag="G")
log("theta", thG[:10], "res", rrG[:10])
dG = []
for i in range(8):
    d, Q, P = core.diagnose(XG[:, i], SG, UxG, IdG, FGx, thG[i])
    d["res"] = float(rrG[i]); dG.append(d)
    log(i, json.dumps(d))
    if i < 6:
        core.save_vec(os.path.join(QDIR, f"103-vec{i}.npz"), x=XG[:, i], Q=Q, P=P, theta=thG[i])
json.dump(dict(shift=sig, theta=thG.tolist(), res=rrG.tolist(), diag=dG), open(os.path.join(QDIR, "103-eig.json"), "w"), indent=1)
