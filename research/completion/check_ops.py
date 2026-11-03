"""Dense checks of chordal.py and the completion IPM operators on a small instance.

  research/completion/run.sh research/completion/check_ops.py --inst sparse-ipm/instances/field-L0p5-imchi2.json
"""
import argparse, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "sparse-ipm"))
import numpy as np
import scipy.sparse as sp
import sparse_ipm as F
from chordal import Supernodal, max_step_cliques
from cipm import CompletionIPM, field_pattern

ap = argparse.ArgumentParser()
ap.add_argument("--inst", required=True)
ap.add_argument("--relax", default="cholmod")
a = ap.parse_args()
meta, U, r = F.load(a.inst)
pr = F.FieldProblem(meta, U, r, 1e-10)
n = pr.n
t0 = time.time()
E = field_pattern(pr)
sym = Supernodal(E, relax=None if a.relax == "none" else a.relax)
res = dict(n=n, ns=sym.ns, nnz_E=E.nnz, nnz_lower=sym.nnz_lower, max_clique=sym.max_clique, t_sym=round(time.time() - t0, 2))
mask = sym.as_sparse(np.ones(len(sym.E.data))).toarray() != 0
res["E_in_Eprime"] = bool((mask | (E.toarray() == 0)).all())
rng = np.random.default_rng(1)
# 1. supernodal Cholesky of S = A*(y) - C + shift
y = rng.standard_normal(pr.m) * 0.1
S = (pr.At(y) - pr.C).toarray()
S = S + (1 - np.linalg.eigvalsh(S)[0]) * np.eye(n)
Ssp = sp.csr_matrix(S * (np.abs(S) > 0))
LS = sym.cholesky(sym.from_sparse(Ssp))
B = rng.standard_normal((n, 7)) + 1j * rng.standard_normal((n, 7))
res["chol_solve_err"] = float(np.abs(sym.chol_solve(LS, B) - np.linalg.solve(S, B)).max() / np.abs(np.linalg.solve(S, B)).max())
# 2. maxdet completion of a random PD matrix
Z = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
P0 = Z @ Z.conj().T / n + np.eye(n)
d = sym.from_sparse(sp.csr_matrix(P0))
LD = sym.inverse_factor(d)
Xh = sym.xhat_solve(LD, np.eye(n, dtype=complex))
res["completion_agree_on_Eprime"] = float(np.abs((Xh - P0)[mask]).max() / np.abs(P0).max())
Wh = np.linalg.inv(Xh)
res["completion_inverse_off_Eprime"] = float(np.abs(Wh[~mask]).max() / np.abs(Wh).max())
res["completion_hermitian"] = float(np.abs(Xh - Xh.conj().T).max())
# 3. clique step vs brute force over clique blocks (dense, via the dense Xh)
Dd = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
Dd = 0.5 * (Dd + Dd.conj().T)
dd = sym.from_sparse(sp.csr_matrix(Dd))
a1 = max_step_cliques(sym, d, dd)
brute = np.inf
p = sym.perm
for s in range(sym.ns):
    c = p[sym.C[s]]
    Lc = np.linalg.cholesky(P0[np.ix_(c, c)])
    T = np.linalg.solve(Lc, np.linalg.solve(Lc, Dd[np.ix_(c, c)]).conj().T)
    lam = np.linalg.eigvalsh(0.5 * (T + T.conj().T))[0]
    if lam < 0:
        brute = min(brute, -1 / lam)
res["clique_step"] = [a1, brute]
# 4. Schur build and passes against dense formulas (X = Xh, W = S^-1)
ipm = CompletionIPM(pr, sym, block=64)
W = np.linalg.inv(S)
AW = ipm.dev.schur(LD, LS)
M = ipm.dev.M
Md, AWd = pr.schur(Xh, W)
res["schur_err"] = float(np.abs(M - Md).max() / np.abs(Md).max())
res["AW_err"] = float(np.abs(AW - AWd).max() / np.abs(AWd).max())
G = sp.csr_matrix(Dd * (mask & (np.abs(S) > 0)))
K, Wd = ipm.dev.pass_xgw(LD, LS, ipm.dev.make_G(sym.from_sparse(G)), want_W=True)
Kd = Xh @ G.toarray() @ W
Kd = 0.5 * (Kd + Kd.conj().T)
res["pass_xgw_err"] = float(np.abs(K - sym.from_sparse(sp.csr_matrix(Kd * mask))).max() / np.abs(Kd).max())
res["pass_W_err"] = float(np.abs(Wd - sym.from_sparse(sp.csr_matrix(W * mask))).max() / np.abs(W).max())
h1, Hc, Wd2 = ipm.dev.pass_predictor(LD, LS, ipm.dev.make_G(sym.from_sparse(G)))
dXa = -Xh - 0.5 * (Xh @ G.toarray() @ W + W @ G.toarray() @ Xh)
Hd = dXa @ G.toarray() @ W
Hd = 0.5 * (Hd + Hd.conj().T)
res["pass_Hc_err"] = float(np.abs(Hc - sym.from_sparse(sp.csr_matrix(Hd * mask))).max() / np.abs(Hd).max())
# 5. A(X) on E' equals dense A
res["A_err"] = float(np.abs(ipm.A(d) - pr.A(Xh)).max() / np.abs(pr.A(Xh)).max())
print(json.dumps(res, indent=1))
# 6. A* map against scipy
yv = rng.standard_normal(pr.m)
res["At_err"] = float(np.abs(ipm.At(yv) - sym.from_sparse(pr.At(yv))).max() / np.abs(sym.from_sparse(pr.At(yv))).max())
print(json.dumps({k: res[k] for k in ("At_err",)}))
# 7. the device factor code (run on numpy) against the host factors
dev = ipm.dev
dev.generic_factors = True
LSg = dev.factor_S(sym.from_sparse(Ssp))
LDg = dev.factor_X(d)
B2 = rng.standard_normal((n, 5)) + 1j * rng.standard_normal((n, 5))
res7 = dict(dev_chol_err=float(np.abs(dev.chol_solve(LSg, B2) - sym.chol_solve(LS, B2)).max() / np.abs(sym.chol_solve(LS, B2)).max()),
            dev_inv_err=float(np.abs(dev.xhat_solve(LDg, B2) - sym.xhat_solve(LD, B2)).max() / np.abs(sym.xhat_solve(LD, B2)).max()),
            dev_notpd=[dev.factor_S(sym.from_sparse(Ssp) * -1.0) is None, dev.factor_X(-d) is None])
print(json.dumps(res7))
