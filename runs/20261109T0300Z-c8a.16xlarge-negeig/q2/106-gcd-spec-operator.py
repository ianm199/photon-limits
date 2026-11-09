# Check gcd/fast_setup.py operator="spec": dolphindes' Ginv must now match the refined A of the spec.
import sys
sys.path.insert(0, "/workspace/in")
import fast_setup, make_spec_and_y as msy
Qd, VACd, nd, maskd, eid, infod = fast_setup.setup(10.0, 1e-4, operator="spec")
spec6, scale6, pvac6, Ei6 = msy.build_spec(400, 1e-4, 1e11)
S6 = core.Spec(spec=spec6)
ext6 = core.Exterior(S6, iters=1, threads=16)
spl = infod["split"]
R_, C_, B_ = spl["rows"], spl["cols"], spl["B"]
Gd = (sp.csr_matrix(spl["Gs"]) + sp.coo_matrix((B_.ravel(), (np.repeat(R_, len(C_)), np.tile(C_, len(R_)))), shape=(nd, nd)).tocsr()).tocsr()
A6 = ext6.A(True)
r6 = dict(A_rel=float(abs(Gd - A6).max() / abs(A6).max()), vac=VACd, pvac_spec=pvac6,
          ei_rel=float(np.abs(scale6 * eid - S6.Ei).max() / np.abs(S6.Ei).max()))
log(json.dumps(r6)); json.dump(r6, open(os.path.join(QDIR, "106-result.json"), "w"), indent=1)
