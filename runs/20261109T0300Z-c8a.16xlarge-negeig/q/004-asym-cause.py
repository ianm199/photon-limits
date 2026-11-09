# Is the instance's mirror asymmetry the outer PML edge? Zero the last half-point inverse stretch
# in y, so the high edge loses its c+_{n-1} term as the low edge has no q_{-1} term; then M is
# exactly symmetric under iy -> ny-1-iy. Prediction: the refined U's asymmetry drops below 1e-13.
import copy
sp2 = copy.deepcopy(S.s)
sp2["grid"]["inv_s_y_half"]["re"][-1] = 0.0
sp2["grid"]["inv_s_y_half"]["im"][-1] = 0.0
S2 = core.Spec(spec=sp2)
M2 = S2.M()
ny2 = S2.ny
IX, IY = np.divmod(np.arange(S2.nx * ny2), ny2)
perm = IX * ny2 + (ny2 - 1 - IY)
log("M asym original", float(abs(ext.M[perm][:, perm] - ext.M).max()), "modified", float(abs(M2[perm][:, perm] - M2).max()))
ext2 = core.Exterior(S2, iters=2, threads=32)
U2, r2 = ext2.U_r(True)
U2m, _, _ = core.mirror_average(U2, r2, S2.N)
A2 = ext2.A(True); A2m, _, _ = core.mirror_average(sp.hstack([A2, sp.csr_matrix((S2.N, 1))]).tocsr(), np.zeros(S2.N + 1, complex), S2.N)
res4 = dict(asym_A_modified=float(abs(A2m - sp.hstack([A2, sp.csr_matrix((S2.N, 1))])).max() * 2 / abs(A2).max()),
            A_modified_vs_original=float(abs(A2 - ext.A(True)).max() / abs(A2).max()),
            Us_vs_modified=float(abs(Us[:, :S.N] - A2).max() / abs(A2).max()))
log(json.dumps(res4))
json.dump(res4, open("q/004-result.json", "w"), indent=1)
del ext2, M2
