"""Multi-direction repair of a dual y with free pixel multipliers.

The objective of the LDOS dual is kappa y_m alone, so the pixel multipliers (a_j, b_j) cost
nothing. For eigenvectors x_k of the pencil (F(y), Id) with eigenvalues theta_k, a change d of the
pixel multipliers moves x_k^H F x_k by g_k . d with g_k = (Re Q_j(x_k), Im Q_j(x_k)), the
pixel forms of core.pixel_forms. The repair takes the weighted least-norm d with
g_k . d >= target_k for every tracked eigenvector, then recounts. It only proposes y'; a
certificate must come from `certify sparse-ldos` proving y' from scratch.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

import core


def gradients(U, chi, Id, X):
    """Rows g_k = (Re Q, Im Q) of each Id-normalized column of X; shape (k, 2N)."""
    N = U.shape[0]
    G = np.empty((X.shape[1], 2 * N))
    for k in range(X.shape[1]):
        x = X[:, k]
        nrm = float(np.real(x.conj() @ (Id @ x)))
        Q, _ = core.pixel_forms(U, chi, x)
        G[k, :N] = Q.real / nrm
        G[k, N:] = Q.imag / nrm
    return G


def row_weights(U, chi):
    """Size of each pixel constraint matrix: |u_j| |v_j|, the same for its Re and Im parts."""
    N = U.shape[0]
    un = np.sqrt(np.asarray(abs(U).power(2).sum(axis=1)).ravel())
    V = (U / chi).tolil()
    V[np.arange(N), np.arange(N)] = V[np.arange(N), np.arange(N)].toarray().ravel() - 1.0
    vn = np.sqrt(np.asarray(abs(V.tocsr()).power(2).sum(axis=1)).ravel())
    w = un * vn
    return np.concatenate([w, w])


def least_norm(G, lo, w=None):
    """min sum (w d)^2 s.t. G d >= lo, through the dual over lambda >= 0:
    d = W^-2 G^T lambda, maximize lo . lambda - 1/2 lambda^T G W^-2 G^T lambda."""
    w2 = np.ones(G.shape[1]) if w is None else w ** 2
    Gw = G / w2
    K = Gw @ G.T
    sc = np.abs(np.diag(K)).max()

    def f(lam):
        v = 0.5 * lam @ K @ lam / sc - lo @ lam / sc
        return v, (K @ lam - lo) / sc

    lam0 = np.maximum(np.linalg.lstsq(K, lo, rcond=None)[0], 0)
    r = minimize(f, lam0, jac=True, method="L-BFGS-B", bounds=[(0, None)] * len(lo),
                 options=dict(maxiter=5000, ftol=1e-30, gtol=1e-30))
    lam = r.x
    d = Gw.T @ lam
    return d, lam, G @ d


def targets(theta, tau, keep):
    """Every tracked eigenvalue below tau goes to tau; those within keep x tau may not drop
    below tau."""
    lo = np.where(theta < tau, tau - theta, -(theta - tau))
    use = theta < keep * tau
    return lo, use


def subspace_rows(U, chi, W):
    """Rows of the linear map d -> W^H F(d) W, one per real number of the Hermitian k x k
    matrix (Re of each entry a <= b, Im of each a < b), for W with k columns; shape (k^2, 2N)."""
    N = U.shape[0]
    k = W.shape[1]
    p = np.asarray(U @ W)
    q = p / chi - W[:N]
    rows, keys = [], []
    for a in range(k):
        for b in range(a, k):
            z = np.conj(p[:, a]) * q[:, b]
            zz = np.conj(q[:, a]) * p[:, b]
            R = 0.5 * (z + zz)
            I = 0.5 * (-1j * z + 1j * zz)
            rows.append(np.concatenate([R.real, I.real])); keys.append((a, b, 0))
            if a != b:
                rows.append(np.concatenate([R.imag, I.imag])); keys.append((a, b, 1))
    return np.array(rows), keys


def subspace_step(U, chi, W, theta, tau, w=None):
    """Least-norm d with W^H F(y + d) W = diag(max(theta, tau)) to first order, W Id-orthonormal
    eigenvectors with eigenvalues theta: lifts every tracked eigenvalue below tau to tau and
    leaves the rest of the tracked block, couplings included, unchanged."""
    G, keys = subspace_rows(U, chi, W)
    t = np.array([(max(tau - theta[a], 0.0) if (a == b and c == 0) else 0.0) for a, b, c in keys])
    w2 = np.ones(G.shape[1]) if w is None else w ** 2
    Gw = G / w2
    K = Gw @ G.T
    lam = np.linalg.lstsq(K, t, rcond=1e-14)[0]
    d = Gw.T @ lam
    return d, float(np.abs(G @ d - t).max())
