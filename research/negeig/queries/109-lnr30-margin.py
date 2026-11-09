# Low-loss 10λ GCD on the ln R -30 spec: convert the best and final fields, find the bottom of the
# spectrum on the exact operator, and the y_m raise that lifts it to tau for a direct proof.
import sys, hashlib
sys.path.insert(0, "/workspace/in")
J = lambda n: os.path.join(QDIR, n)
SL = core.Spec("/workspace/in/gcd-lnR30-spec.json")
log("spec sha", SL.sha256, SL.s["name"], SL.s["provenance"])
extL = core.Exterior(SL, iters=1, threads=16)
UL, rL = extL.U_r(True)
prL = core.field_problem(SL.meta, UL, rL)
IdL = prL.Id.tocsc()
NL = SL.N
res9 = json.load(open("/workspace/in/lnr30-result.json"))
scaleL = SL.s["sense"]["scale"]
def convert(d, eta, margin=1e-6):
    f = 0.025 ** 2 / (res9["vac"] * scaleL ** 3)
    ym = (eta - 1) / (scaleL * SL.kappa) * (1 + margin)
    y = np.empty(2 * NL + 1); y[0:-1:2] = f * d.real; y[1:-1:2] = f * d.imag + ym; y[-1] = ym
    return y
out9 = {}
for nm, dfile, eta in (("best", "lnr30-d_best.npy", res9["best_eta"]), ("final", "lnr30-d_final.npy", res9["eta"])):
    y = convert(np.load(f"/workspace/in/{dfile}"), eta)
    np.save(J(f"109-y-{nm}.npy"), y)
    F = core.form(prL, core.y_internal(y, SL))
    o = {"below0": core.count_below(F, IdL, 0.0, tag=nm)}
    th, X, rr, _ = core.eig_near(F, IdL, -1e-10, k=16, iters=40, tol=1e-13, tag=nm)
    dd_ = [core.diagnose(X[:, i], SL, UL, IdL, F, th[i])[0] for i in range(8)]
    o.update(theta=th[:8].tolist(), res=rr[:8].tolist(), dF_dym=[d["dF_dym"] for d in dd_], s_frac=[d["s_frac"] for d in dd_])
    out9[nm] = o
    log(nm, json.dumps(o))
json.dump(out9, open(J("109-result.json"), "w"), indent=1)
