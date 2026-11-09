# dolphindes' own operator for the low-loss 10λ GCD run, against the exact U of the certifier's spec.
sys.path.insert(0, "/workspace/in")
import fast_setup
t = time.time()
Qd, VACd, nd, maskd, eid, infod = fast_setup.setup(10.0, 1e-4)
log(f"dolphindes setup {time.time()-t:.1f}s n {nd} VAC {VACd}")
spl = infod["split"]
R_, C_, B_ = spl["rows"], spl["cols"], spl["B"]
Gp = sp.coo_matrix((B_.ravel(), (np.repeat(R_, len(C_)), np.tile(C_, len(R_)))), shape=(nd, nd))
Gd = (sp.csr_matrix(spl["Gs"]) + Gp.tocsr()).tocsr()
AxG = extG.A(True)
dg, dx = Gd.diagonal(), AxG.diagonal()
c = complex((np.conj(dg) @ dx) / (np.conj(dg) @ dg))
res = dict(c=[c.real, c.imag])
Dg = (c * Gd - AxG).tocsr()
res["A_dolph_vs_exact_rel"] = float(abs(Dg).max() / abs(AxG).max())
qG = extG.q
blkd = (c * Gd)[qG][:, qG].toarray(); blkx = AxG[qG][:, qG].toarray()
res["Qblock_dolph_vs_exact_abs"] = float(np.abs(blkd - blkx).max()); res["Qblock_max"] = float(np.abs(blkx).max())
Ds = (c * sp.csr_matrix(spl["Gs"]) - (extG.MDD / SG.omega_sq)).tocsr()
res["stencil_dolph_vs_exact_rel"] = float(abs(Ds).max() / abs(AxG).max())
ce = complex((np.conj(eid) @ SG.Ei) / (np.conj(eid) @ eid))
res["ei_scale"] = [ce.real, ce.imag]
res["ei_dolph_vs_spec_rel"] = float(np.abs(ce * eid - SG.Ei).max() / np.abs(SG.Ei).max())
log(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(QDIR, "102-result.json"), "w"), indent=1)
