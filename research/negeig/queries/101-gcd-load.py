# Low-loss fast GCD at 10λ (offset family, 400 cells, Im χ 1e-4): spec, exact U, inertia at the final dual.
import sys, hashlib
sys.path.insert(0, "/workspace/in")
import make_spec_and_y as msy
spec, scale, pvac, Ei = msy.build_spec(400, 1e-4, 1e11)
txt = json.dumps(spec)
sha = hashlib.sha256(txt.encode()).hexdigest()
log("gcd spec sha", sha, "certified with 529898c4e7a749b6901820a77b9eab7aaecb28694a4bfbc37b84016c5c251a4d")
open(os.path.join(QDIR, "gcd-spec.json"), "w").write(txt)
SG = core.Spec(spec=spec)
extG = core.Exterior(SG, iters=4, threads=32)
UxG, rxG = extG.U_r(True)
UpG, rpG = extG.U_r(False)
log("gcd plain vs exact U", float(abs(UpG - UxG).max() / abs(UxG).max()), "refine", extG.hist)
yG = {}
FG = {}
probG = core.field_problem(SG.meta, UxG, rxG)
IdG = probG.Id.tocsc()
for nm in ("final-m1e-6", "best-m1e-6"):
    yG[nm] = np.load(f"/workspace/in/duals/gcdlow-{nm}.npy")
    log(nm, "y sha", hashlib.sha256(open(f"/workspace/in/duals/gcdlow-{nm}.npy", "rb").read()).hexdigest()[:16])
    FG[nm] = core.form(probG, core.y_internal(yG[nm], SG))
cntG = {}
for sig in (0.0, -1e-14, -1e-13, -1e-12, -1e-11, -1e-10, -1e-9, -1e-8):
    cntG[f"final@{sig:g}"] = core.count_below(FG["final-m1e-6"], IdG, sig, tag="G final")
    if cntG[f"final@{sig:g}"] == 0:
        break
log(json.dumps(cntG))
json.dump(cntG, open(os.path.join(QDIR, "101-counts.json"), "w"), indent=1)
