"""Preconditioner from the late-path low-rank structure of X̂ and W = S^-1.

Near the optimum X̂ ~ Q_x diag(lam) Q_x^H has rank 3 and W has a few huge eigenvalues theta on the same
space, so the part of M that carries its huge eigenvalues is

    M_big_ij = Re sum_ab lam_a theta_b (q_w,b^H F_i q_x,a)(q_x,a^H F_j q_w,b) = G diag(w) G^T,

with G the real and imaginary parts of g^i_ab = q_w,b^H F_i q_x,a. Those are products of U q and V q
(sparse, N x r), so G costs O(N r^2) with no solve. P = diag(R) + G diag(w) G^T (R = diag M - diag M_big)
is inverted by Woodbury in a (2 r_x r_w)-dimensional system.

  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 nice -n 10 \
      completion/run.sh research/schur-lab/mf_struct.py SIZE [--its ...] [--r 3,4,6] [--check]

Writes data/mf/struct_<tag>.json.
"""
import argparse
import json
import os
import time

import numpy as np
import scipy.sparse.linalg as spla

import mf_lib as L


def top_eigs(H, k):
    """k largest eigenpairs of a dense Hermitian matrix by Lanczos (ARPACK); returns (vals, vecs, matvecs)."""
    n = H.shape[0]
    cnt = [0]

    def mv(v):
        cnt[0] += 1
        return H @ v

    op = spla.LinearOperator((n, n), matvec=mv, dtype=np.complex128)
    vals, vecs = spla.eigsh(op, k=k, which="LA", tol=1e-10, ncv=min(n, max(4 * k, 40)))
    o = np.argsort(-vals)
    return vals[o], vecs[:, o], cnt[0]


def gmatrix(pr, Qx, Qw):
    """Columns g_ab (complex, length 2N+1) for the pairs (a in Q_x, b in Q_w): real constraints first
    (Re pixels, Im pixels, t). Shape (2N+1, rx*rw)."""
    U, V, N = pr.U, pr.V, pr.N
    Uq, Vq = np.asarray(U @ Qx), np.asarray(V @ Qx)          # N x rx
    Up, Vp = np.asarray(U @ Qw), np.asarray(V @ Qw)          # N x rw
    a = np.conj(Up)[:, None, :] * Vq[:, :, None]             # N x rx x rw : conj(U q_w,b) (V q_x,a)
    b = np.conj(Vp)[:, None, :] * Uq[:, :, None]
    gre = 0.5 * (a + b)
    gim = 0.5 * (-1j * a + 1j * b)
    gt = np.conj(Qw[-1])[None, :] * Qx[-1][:, None]          # rx x rw
    G = np.concatenate([gre.reshape(N, -1), gim.reshape(N, -1), gt.reshape(1, -1)], axis=0)
    return G


class Struct:
    def __init__(self, sy, rx, rw):
        self.sy = sy
        Xh, W = sy.s.dense()
        t0 = time.process_time()
        lx, Qx, cx = top_eigs(Xh, rx)
        lw, Qw, cw = top_eigs(W, rw)
        self.lx, self.lw = lx, lw
        self.mv_cost = cx + cw                       # X̂ and W products (2 sparse solves each, one column)
        self.G = gmatrix(sy.s.ip.pr, Qx, Qw)
        w = (lx[:, None] * lw[None, :]).reshape(-1)
        self.w = w
        Gr = np.concatenate([self.G.real, self.G.imag], axis=1)
        self.Gr = Gr
        self.wr = np.concatenate([w, w])
        self.build_cpu_s = time.process_time() - t0

    def big(self):
        return (self.Gr * self.wr) @ self.Gr.T

    def precond(self, dM):
        """Woodbury inverse of diag(R) + G diag(w) G^T with R = dM - diag(big), floored."""
        Gr, wr = self.Gr, self.wr
        dbig = np.einsum("ik,k,ik->i", Gr, wr, Gr)
        R = np.maximum(dM - dbig, 1e-3 * dM)
        Ri = 1.0 / R
        K = np.diag(1.0 / wr) + Gr.T @ (Ri[:, None] * Gr)
        Kc = np.linalg.cholesky(K)
        import scipy.linalg as sla

        def apply(r):
            y = Ri * r
            c = sla.cho_solve((Kc, True), Gr.T @ y, check_finite=False)
            return y - Ri * (Gr @ c)

        return apply


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("size")
    ap.add_argument("--its", default="")
    ap.add_argument("--r", default="3,6")
    ap.add_argument("--cap", type=int, default=1500)
    ap.add_argument("--check", action="store_true", help="also report |M - M_big| structure")
    a = ap.parse_args()
    its = [int(t) for t in a.its.split(",")] if a.its else sorted(L.load.iterations(a.size))
    tag = L.load.tag(a.size)
    path = os.path.join(L.MFDIR, f"struct_{tag}.json")
    out = {}
    for it in its:
        sy = L.Sys(a.size, it)
        M = sy.M
        dM = np.diag(M).copy()
        rec = dict(roles=sy.roles, runs={})
        for r in [int(x) for x in a.r.split(",")]:
            st = Struct(sy, r, r)
            Mb = st.big()
            # how much of M the structured part carries, and how large the remainder is
            nrm = np.linalg.norm(M[:-1, :-1] - Mb[:-1, :-1]) / np.linalg.norm(M[:-1, :-1])
            Pinv = st.precond(dM)
            res = {}
            for which, b in (("corr", sy.rhs), ("pred", sy.rhs_pred)):
                tg = sy.targets(b)
                rr = L.pcg(M, b, Pinv, tg, cap=a.cap)
                res[which] = rr["iters"]
            # same with the exact diagonal only for the remainder, plus Jacobi-scaled nystrom of the remainder for reference
            rec["runs"][f"r{r}"] = dict(rel_err_M_minus_big=float(nrm), top_lam_x=st.lx.tolist(), top_theta_w=st.lw.tolist(),
                                       eigsh_matvecs=st.mv_cost, build_cpu_s=round(st.build_cpu_s, 2), **res)
            print(a.size, it, f"r{r}", f"|M-Mbig|/|M|={nrm:.2e}", res, flush=True)
        out[it] = rec
        json.dump(out, open(path, "w"), indent=1)


if __name__ == "__main__":
    main()
