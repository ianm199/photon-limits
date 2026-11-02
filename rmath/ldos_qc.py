"""LDOS (G4/G5b family) QCQP in real coordinates with optional extra constraint sets.

Constraint sets (all per design pixel j, l_j(w) = P_j/chi - (G P)_j - E_i,j s):
  base : Re and Im of conj(P_j) l_j = 0   (the G4 files: 2 per pixel)
  nc   : Re and Im of P_j l_j = 0         (non-conjugate products: 2 more per pixel)
A binary design has P_j = 0 or l_j = 0 at every pixel, so every product
P_j^a l_j^b (a, b in {Re, Im}) vanishes; base and nc span all four.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp

import qc  # noqa: F401  (puts builder/ on sys.path)
import ldos


def build(L_cells, imchi, d_cells=8):
    prob = ldos.build_problem(ldos.LdosGeometry(L_cells=L_cells, d_cells=d_cells))
    return prob, complex(5.0, imchi)


def from_dense(G, E_i, g_src, scale, rho_vac):
    """Problem object from the builder's dense files (instances/dense)."""
    class P:  # noqa: N801
        pass
    p = P()
    p.G, p.E_i, p.g_src, p.scale, p.rho_vac = G, E_i, g_src, scale, rho_vac
    return p


def constraints(prob, chi, sets=("base",)):
    G, E = prob.G, prob.E_i
    N = G.shape[0]
    out = []
    for j in range(N):
        lj = -G[j, :].copy()
        lj[j] += 1.0 / chi
        beta = qc.lift(lj, -E[j])
        aidx, aval = [j, N + j], np.array([1.0, 1j])
        if "base" in sets:
            out.append(("base_re", j, qc.quad_sparse_left(aidx, aval, beta, "herm", "re")))
            out.append(("base_im", j, qc.quad_sparse_left(aidx, aval, beta, "herm", "im")))
        if "nc" in sets:
            out.append(("nc_re", j, qc.quad_sparse_left(aidx, aval, beta, "plain", "re")))
            out.append(("nc_im", j, qc.quad_sparse_left(aidx, aval, beta, "plain", "im")))
    return out


def objective(prob):
    N = prob.G.shape[0]
    n = 2 * N + 1
    beta = qc.lift(-0.5 * prob.g_src / prob.rho_vac, 0.0)
    return qc.quad_sparse_left([n - 1], np.array([1.0]), beta, "plain", "re")


def e_ss(n):
    return sp.csr_matrix(([1.0], ([n - 1], [n - 1])), shape=(n, n))


def x_of(P):
    return np.concatenate([P.real, P.imag, [1.0]])


def forward(prob, chi, mask):
    N = prob.G.shape[0]
    d = mask.astype(float) * chi
    E = np.linalg.solve(np.eye(N) - prob.G * d[None, :], prob.E_i)
    return d * E


def eta_of(prob, P):
    return 1.0 - 0.5 * prob.scale * float(np.real(prob.g_src @ P)) / prob.rho_vac


def check_design(prob, chi, mask, cons):
    P = forward(prob, chi, mask)
    x = x_of(P)
    viol = max(abs(float(x @ (C @ x))) for _, _, C in cons)
    scale = max(1.0, float(x @ x))
    return dict(eta=eta_of(prob, P), norm2=float(x @ x), max_abs_violation=viol, rel_violation=viol / scale)


def aux_sdp(prob, chi, cons, workdir, threads=1, name="aux"):
    """max tr X s.t. X_ss = 1, <C, X> = 0. Dual: R = y_ss with y_ss E_ss + sum y_k C_k - I PSD."""
    N = prob.G.shape[0]
    n = 2 * N + 1
    mats = [{1: sp.identity(n, format="csr")}, {1: e_ss(n)}] + [{1: C} for _, _, C in cons]
    c = np.zeros(len(mats) - 1)
    c[0] = 1.0
    y, X, log = qc.csdp_solve(workdir, [n], c, mats, name=name, threads=threads)
    S = (y[0] * e_ss(n) - sp.identity(n)).toarray()
    for yk, (_, _, C) in zip(y[1:], cons):
        S += yk * C.toarray()
    lmin = float(np.linalg.eigvalsh(S)[0])
    eps = max(0.0, -lmin) + 1e-12 * float(np.abs(S).max())
    return dict(R_dual=float(y[0]), lambda_min_S=lmin, R_certified=float(y[0]) / (1 - eps),
                primal=qc.csdp_value(log), y=y, X=X[1], log_tail=log.splitlines()[-12:])


def bound_sdp(prob, chi, cons, workdir, threads=1, name="bound", extra_direction=None):
    N = prob.G.shape[0]
    n = 2 * N + 1
    mats = [{1: objective(prob)}, {1: e_ss(n)}] + [{1: C} for _, _, C in cons]
    c = [1.0] + [0.0] * len(cons)
    y, X, log = qc.csdp_solve(workdir, [n], np.array(c), mats, name=name, threads=threads)
    val = qc.csdp_value(log)
    dual = qc.csdp_value(log, "Dual objective value")
    return dict(primal=val, dual=dual, eta_primal=1 + prob.scale * val, eta_dual=1 + prob.scale * dual,
                y=y, X=X[1])
