"""The LDOS SDP in design-field coordinates: instance loader and operators.

Coordinates w' = (E_D, s) of builder/ldos_field.py. FieldProblem applies A, A* and the
HKM Schur matrix through the sparse map U; sdpa_y converts the internal multipliers
(a, b, t) to the SDPA y that `certify sparse-ldos` and `dense-ldos` read.
"""

from __future__ import annotations

import hashlib
import json
import os

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla


def load(path):
    meta = json.load(open(path))
    d = os.path.dirname(os.path.abspath(path))

    def arr(key):
        f = meta["files"][key]
        raw = open(os.path.join(d, f["file"]), "rb").read()
        if hashlib.sha256(raw).hexdigest() != f["sha256"]:
            raise SystemExit(f"{key}: sha256 does not match the instance JSON")
        return np.frombuffer(raw, dtype=f["dtype"])

    N = meta["N"]
    U = sp.csr_matrix((arr("U_val"), arr("U_col"), arr("U_rowptr")), shape=(N, N + 1))
    r = np.zeros(N + 1, dtype=np.complex128)
    r[arr("r_idx")] = arr("r_val")
    return meta, U, r


def herm(Y):
    return 0.5 * (Y + Y.conj().T)


class FieldProblem:
    """Operators of the design-field SDP. Coordinates w' = (E_D, s), n = N + 1.

    Pixel j: F_Re = Herm(conj(u_j) v_j^T), F_Im = Herm(-i conj(u_j) v_j^T), with u_j row j
    of U and v_j = u_j / chi - e_j. y = (a, b, t), S = A*(y) - C,
    A*(y) = Herm(U^H diag(a - ib) V) + t e_s e_s^T."""

    def __init__(self, meta, U, r, eps):
        N = meta["N"]
        self.N, self.n, self.m = N, N + 1, 2 * N + 1
        self.chi = complex(meta["chi"]["re"], meta["chi"]["im"])
        self.U = U.tocsr()
        Pi = sp.csr_matrix((np.ones(N), (np.arange(N), np.arange(N))), shape=(N, N + 1))
        self.V = (self.U / self.chi - Pi).tocsr()
        self.Uh = self.U.conj().T.tocsr()
        self.Vh = self.V.conj().T.tocsr()
        es = sp.csr_matrix(([1.0], ([N], [N])), shape=(N + 1, N + 1))
        self.es = es
        alpha = -1.0 / (2 * meta["rho_vac"])
        R = sp.csr_matrix((alpha * r / 2, (np.full(N + 1, N), np.arange(N + 1))), shape=(N + 1, N + 1))
        self.F0 = (R + R.conj().T).tocsr()
        self.Id = (self.Uh @ self.U + es).tocsr()      # the dense identity in field coordinates
        self.C = (self.F0 + eps * self.Id).tocsr()
        b = np.zeros(self.m)
        b[2 * N] = 1.0
        self.b = b
        self.P = Pi.tocsr()
        self.plain = True                               # P = [I 0]: row j selects coordinate j
        self.has_s = True

    @classmethod
    def block(cls, chi, U, P, F0, Id, eps, has_s):
        """One diagonal block of a symmetry-reduced problem (completion/mirror.py): N orbit
        constraints conj(u_j . w)(v_j . w) with v_j = u_j / chi - p_j, p_j row j of the
        selector P, on n block coordinates. Only a block with has_s holds s (its last coordinate)
        and the normalization multiplier t."""
        self = cls.__new__(cls)
        N, n = U.shape
        self.N, self.n, self.m = N, n, 2 * N + 1
        self.chi = chi
        self.U = U.tocsr()
        self.P = P.tocsr()
        self.plain = False
        self.has_s = has_s
        self.V = (self.U / chi - self.P).tocsr()
        self.Uh = self.U.conj().T.tocsr()
        self.Vh = self.V.conj().T.tocsr()
        self.es = sp.csr_matrix(([1.0], ([n - 1], [n - 1])), shape=(n, n)) if has_s else sp.csr_matrix((n, n))
        self.F0 = F0.tocsr()
        self.Id = Id.tocsr()
        self.C = (self.F0 + eps * self.Id).tocsr()
        b = np.zeros(self.m)
        if has_s:
            b[2 * N] = 1.0
        self.b = b
        return self

    def sel(self, Y):
        """P Y for a dense Y with n rows."""
        return Y[:self.N] if self.plain else np.asarray(self.P @ Y)

    def A(self, H):
        """(Re diag(V H U^H), Im diag(V H U^H), Re H_ss) for a dense Hermitian H.
        With V = U/chi - Pi: diag(V H U^H) = diag(U H U^H)/chi - diag((H U^H)[:N])."""
        N = self.N
        Y = H @ self.Uh                        # n x N
        d = np.asarray(self.U.multiply(Y.T).sum(axis=1)).ravel() / self.chi - np.diagonal(self.sel(Y))
        return np.concatenate([d.real, d.imag, [H[-1, -1].real if self.has_s else 0.0]])

    def A_sparse(self, H):
        """Same for a sparse Hermitian H (only entries on the pattern of V^T U-bar matter)."""
        N = self.N
        HUh = (H @ self.Uh).tocsr()
        d = np.asarray(self.V.multiply(HUh.T).sum(axis=1)).ravel()
        return np.concatenate([d.real, d.imag, [H[-1, -1].real if self.has_s else 0.0]])

    def At(self, y):
        N = self.N
        gam = y[:N] - 1j * y[N:2 * N]
        Y = self.Uh @ sp.diags(gam) @ self.V
        return (0.5 * (Y + Y.conj().T) + y[2 * N] * self.es).tocsr()

    def projections(self, H):
        """V H U^H, V H V^H, U H U^H (N x N) and V H e_s, U H e_s, from one sparse product
        pair: Y = H U^H, Z = U Y, and V = U/chi - Pi."""
        chi = self.chi
        Y = H @ self.Uh
        Z = np.asarray(self.U @ Y)                      # U H U^H
        Yd = self.sel(Y)                                # P H U^H
        PHP = self.sel(self.sel(H).conj().T).conj().T
        Hvu = Z / chi - Yd
        Hvv = Z / abs(chi) ** 2 - Yd.conj().T / chi - Yd / np.conj(chi) + PHP
        Hus = np.asarray(self.U @ H[:, -1])
        Hvs = Hus / chi - self.sel(H[:, -1:])[:, 0]
        return Hvu, Hvv, Z, Hvs, Hus

    def schur(self, X, W):
        """HKM Schur matrix M_ij = Re tr(F_i X F_j W), ordered (Re pixels, Im pixels, t).
        ipm/ldos_ipm.py Problem.schur with K X -> V X U^H etc. With T1 = Xvu o Wvu^T,
        T2 = Xvv o Wuu^T, T3 = Xuu o Wvv^T and T4 = T1^H, written in real parts."""
        N = self.N
        Xvu, Xvv, Xuu, Xvs, Xus = self.projections(X)
        Wvu, Wvv, Wuu, Wvs, Wus = self.projections(W)
        dW = np.diag(Wvu).copy()
        M = np.empty((2 * N + 1, 2 * N + 1))
        T = Xvu * Wvu.T
        R1, I1 = T.real.copy(), T.imag.copy()
        del Xvu, Wvu
        T = Xvv * Wuu.T
        R2, I2 = T.real.copy(), T.imag.copy()
        del Xvv, Wuu
        T = Xuu * Wvv.T
        R3, I3 = T.real.copy(), T.imag.copy()
        del Xuu, Wvv, T
        aa, ab = M[:N, :N], M[:N, N:2 * N]
        ba, bb = M[N:2 * N, :N], M[N:2 * N, N:2 * N]
        np.add(R1, R1.T, out=aa)
        np.subtract(R2, aa, out=bb)
        bb += R3
        aa += R2
        aa += R3
        np.add(I1, I1.T, out=ab)
        ba[:] = ab
        ab -= I2
        ab += I3
        ba += I2
        ba -= I3
        M[:2 * N, :2 * N] *= 0.25
        del R1, I1, R2, I2, R3, I3
        # t row: W[s, i] -> e_s^T W conj(u_i) = conj(U W e_s)_i, (K X)[i, s] -> V X e_s.
        if not self.has_s:
            M[:, 2 * N] = M[2 * N, :] = 0.0
            return M, np.concatenate([dW.real, dW.imag, [0.0]])
        u = np.conj(Wus) * Xvs
        v = np.conj(Wvs) * Xus
        M[:N, 2 * N] = (u + v).real / 2
        M[N:2 * N, 2 * N] = (-1j * u + 1j * v).real / 2
        M[2 * N, :2 * N] = M[:2 * N, 2 * N]
        s = self.n - 1
        M[2 * N, 2 * N] = (X[s, s] * W[s, s]).real
        AW = np.concatenate([dW.real, dW.imag, [W[s, s].real]])
        return M, AW


# Above this size the dense step length uses Lanczos instead of a dense eigensolver.
LANCZOS_MIN_N = 2500


def max_step_dense(Xc, D):
    """Largest a with X + a D >= 0, given the Cholesky factor Xc of X (as ipm/ldos_ipm.py):
    explicit L^-1 D L^-H, then a dense eigensolver or Lanczos above LANCZOS_MIN_N."""
    T = sla.solve_triangular(Xc, D, lower=True, check_finite=False)
    T = herm(sla.solve_triangular(Xc, T.conj().T, lower=True, check_finite=False))
    if T.shape[0] >= LANCZOS_MIN_N:
        lam = spla.eigsh(T, k=1, which="SA", tol=1e-6, ncv=40, maxiter=5000, return_eigenvectors=False)[0]
        lam = lam - 1e-6 * abs(lam)
    else:
        lam = np.linalg.eigvalsh(T)[0]
    return np.inf if lam >= 0 else -1.0 / lam


def sdpa_y(y_int, N, nz):
    """Internal (a, b, t) to the SDPA y of the G4 files and the dense-ldos certifier."""
    ym = y_int[2 * N] / nz["kappa"]
    out = np.empty(2 * N + 1)
    out[0:2 * N:2] = y_int[:N] + ym * nz["w_re"]
    out[1:2 * N:2] = y_int[N:2 * N] + ym * nz["w_im"]
    out[2 * N] = ym
    return out
