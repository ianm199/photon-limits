# Load the tight 10λ instance, rebuild U exactly, and compare it with the instance files.
import sys
sys.path.insert(0, "/workspace/in")
import field as Fm
S = core.Spec("/workspace/in/field-sym-L401-imchi2.sparse-spec.json")
log("spec sha", S.sha256, "N", S.N, "grid", S.nx, S.ny, "kappa", S.kappa, "w", S.w_re, S.w_im)
meta, Uf, rf = Fm.load("/workspace/in/field-sym-L401-imchi2.json")
log("rho_vac spec", S.rho_vac, "meta", meta["rho_vac"], "chi", S.chi, meta["chi"])
ext = core.Exterior(S, iters=6, threads=32)
Ux, rx = ext.U_r(True)
Up, rp = ext.U_r(False)
q, N = ext.q, S.N
res = {}
mx = float(abs(Ux).max())
def blk(U):
    return U[q][:, q].toarray()
Bx, Bp, Bf = blk(Ux), blk(Up), blk(Uf)
res["max_U"] = mx
res["max_Qblock"] = float(np.abs(Bx).max())
res["Qblock_file_vs_exact_abs"] = float(np.abs(Bf - Bx).max())
res["Qblock_plain_vs_exact_abs"] = float(np.abs(Bp - Bx).max())
res["Qblock_file_vs_plain_abs"] = float(np.abs(Bf - Bp).max())
res["Qblock_file_vs_exact_fro_rel"] = float(np.linalg.norm(Bf - Bx) / np.linalg.norm(Bx))
D = (Uf - Ux).tocsr(); D.eliminate_zeros()
res["U_file_vs_exact_rel"] = float(abs(D).max() / mx)
res["U_plain_vs_exact_rel"] = float(abs(Up - Ux).max() / mx)
res["a_file_vs_exact_abs"] = float(np.abs((Uf[:, N] - Ux[:, N]).toarray()).max())
res["max_a"] = float(np.abs(Ux[:, N].toarray()).max())
res["r_file_vs_exact_abs"] = float(np.abs(rf - rx).max()); res["max_r"] = float(np.abs(rx).max())
res["r_plain_vs_exact_abs"] = float(np.abs(rp - rx).max())
Us, rs, pm = core.mirror_average(Uf, rf, N)
Uxm, rxm, _ = core.mirror_average(Ux, rx, N)
res["asym_file"] = float(abs(Us - Uf).max() * 2 / mx)
res["asym_exact"] = float(abs(Uxm - Ux).max() * 2 / mx)
Upm, _, _ = core.mirror_average(Up, rp, N)
res["asym_plain"] = float(abs(Upm - Up).max() * 2 / mx)
res["Us_vs_exact_rel"] = float(abs(Us - Ux).max() / mx)
res["Ei_asym"] = float(np.abs(S.Ei - S.Ei[pm]).max())
Mm = ext.M
res["refine_hist"] = ext.hist
log(json.dumps(res, indent=1))
json.dump(res, open("q/001-result.json", "w"), indent=1)
