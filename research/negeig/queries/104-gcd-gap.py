# dolphindes' own operator at the same dual: inertia, and the gap along the six bad eigenvectors.
Ad = (c * Gd).tocsr()
Eid = ce * eid
Ud = sp.hstack([Ad, sp.csr_matrix((-(Ad @ Eid))[:, None])]).tocsr()
probD = core.field_problem(SG.meta, Ud, rxG)
FD = core.form(probD, core.y_internal(yG["final-m1e-6"], SG))
IdD = probD.Id.tocsc()
cD = {f"D@{s:g}": core.count_below(FD, IdD, s, tag="dolph") for s in (0.0, 1e-9)}
gaps = []
for i in range(8):
    x = XG[:, i]; nrm = float(np.real(x.conj() @ (IdG @ x)))
    gaps.append(dict(theta=float(thG[i]), gap_dolph=float(np.real(x.conj() @ ((FD - FGx) @ x)) / nrm)))
log(json.dumps(cD), json.dumps(gaps))
json.dump(dict(counts=cD, gaps=gaps), open(os.path.join(QDIR, "104-result.json"), "w"), indent=1)
