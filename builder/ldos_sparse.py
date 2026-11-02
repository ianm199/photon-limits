"""Sparse ("field form") version of the G4 LDOS bound, for large design regions.

The dense form in ldos.py keeps only the design polarization P and the dense
Green's function G0, so every pixel constraint carries a dense row and the file
grows as N^2. Here the variables are the total field E on every FDFD cell
(PML included) plus the homogenizing s, and Maxwell's equations stay sparse:

  background cell k:  (M E)_k = i omega J_k s          (M = -lap_h - omega^2, vacuum)
  design cell j:      P_j = (M E)_j / omega^2,  pixel constraint
                      conj(P_j) (P_j / chi - E_j) = 0  (Re and Im parts)

Each background equation enters the Shor relaxation as tr(conj(a) a^T X) = 0,
the squared residual, which forces X a = 0. That restricts X to the solution
subspace of the linear equations, so this SDP equals the dense-form SDP on
the same grid: the two differ by a linear change of variables
(E = E_i s + G0 P).

Real coordinates x = (Re E, Im E, s), n = 2 Ng + 1.

Normalization (identity direction):
  F_nu = -sum_j (cos t Im C_j + sin t Re C_j) + beta sum_k A_k + kappa e_s e_s^T,
  constraint tr(F_nu X) = kappa,
equivalent to X_ss = 1 because every summed term vanishes on the feasible set.
The background squares (A_k) make F_nu positive definite off the solution
subspace; the rotated pixel sum does it on the subspace.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

import ldos

OMEGA = ldos.OMEGA


@dataclass
class FieldProblem:
    geom: ldos.LdosGeometry
    M: sp.csr_matrix          # vacuum operator on the full grid
    Ng: int
    design: np.ndarray        # flat indices of design cells
    src: int                  # flat index of the source cell
    J_amp: complex            # i omega J at the source cell, normalized
    scale: float
    rho_vac: float
    dims: tuple


def build_field_problem(geom: ldos.LdosGeometry) -> FieldProblem:
    h = geom.h
    p, mg, Lc, dc = geom.pml_cells, geom.margin_cells, geom.L_cells, geom.d_cells
    x0 = p + mg + dc
    nx = x0 + Lc + mg + p
    ny = p + mg + Lc + mg + p
    y0 = p + mg
    idx = lambda ix, iy: ix * ny + iy  # noqa: E731
    src = idx(x0 - dc, y0 + Lc // 2 + geom.src_row_offset)
    design = np.array([idx(x0 + i, y0 + j) for i in range(Lc) for j in range(Lc)])
    M = ldos.vacuum_operator(nx, ny, h, p).tocsr()
    Ng = nx * ny
    lu = spla.splu(M.tocsc())
    rhs = np.zeros(Ng, dtype=np.complex128)
    rhs[src] = 1.0
    col = lu.solve(rhs)
    E_i = 1j * OMEGA * col / h**2
    scale = 1.0 / np.max(np.abs(E_i[design]))
    rho_vac = -0.5 * float(np.real(E_i[src])) * scale**2
    J_amp = 1j * OMEGA * scale / h**2
    return FieldProblem(geom, M, Ng, design, src, J_amp, scale, rho_vac, (nx, ny))


class Embedder:
    """Collects Hermitian forms on w = (E, s) as real symmetric sparse matrices
    on x = (Re E, Im E, s)."""

    def __init__(self, Ng):
        self.Ng = Ng
        self.n = 2 * Ng + 1

    def herm_outer(self, ui, uv, vi, vv):
        """Real symmetric matrix of w^H Herm(conj(u) v^T) w = Re(conj(u.w) (v.w))
        for sparse complex vectors u, v over w (index Ng means s)."""
        Ng = self.Ng
        # K = conj(u) v^T entries
        I = np.repeat(ui, len(vi))
        Jx = np.tile(vi, len(ui))
        K = np.outer(np.conj(uv), vv).ravel()
        # Hermitian part: (K + K^H)/2 -> entries (I,J,K/2) and (J,I,conj(K)/2)
        I2 = np.r_[I, Jx]
        J2 = np.r_[Jx, I]
        H = np.r_[K, np.conj(K)] * 0.5
        re_i = np.where(I2 == Ng, 2 * Ng, I2)
        re_j = np.where(J2 == Ng, 2 * Ng, J2)
        im_i = np.where(I2 == Ng, -1, Ng + I2)
        im_j = np.where(J2 == Ng, -1, Ng + J2)
        rows, cols, vals = [re_i], [re_j], [H.real]
        m1 = im_j >= 0
        rows.append(re_i[m1]); cols.append(im_j[m1]); vals.append(-H.imag[m1])
        m2 = im_i >= 0
        rows.append(im_i[m2]); cols.append(re_j[m2]); vals.append(H.imag[m2])
        m3 = m1 & m2
        rows.append(im_i[m3]); cols.append(im_j[m3]); vals.append(H.real[m3])
        r = np.concatenate(rows); c = np.concatenate(cols); v = np.concatenate(vals)
        return self.matrix(r, c, v)

    def matrix(self, r, c, v):
        # COO keeps memory proportional to nnz; a CSR per constraint would carry
        # an n + 1 index array, which at n = 83k and 56k constraints is 37 GB.
        T = sp.coo_matrix((v, (r, c)), shape=(self.n, self.n)).tocsr()
        T.sum_duplicates()
        return ((T + T.T) * 0.5).tocoo()


def field_sdp(fp: FieldProblem, chi: complex):
    """Returns F0, background matrices A_k, design pairs (Re_j, Im_j), n."""
    Ng = fp.Ng
    emb = Embedder(Ng)
    M = fp.M
    in_design = np.zeros(Ng, dtype=bool)
    in_design[fp.design] = True
    A = []
    for k in np.flatnonzero(~in_design):
        row = M.getrow(k)
        # Rows scaled by h^2 so background equations have O(1) coefficients.
        ai, av = row.indices.astype(np.int64), row.data.astype(np.complex128) * fp.geom.h**2
        if k == fp.src:
            ai = np.r_[ai, Ng]
            av = np.r_[av, -fp.J_amp * fp.geom.h**2]
        # |a.w|^2 = Re(conj(a.w) (a.w))
        A.append(emb.herm_outer(ai, av, ai, av))
    Cre, Cim = [], []
    w2 = OMEGA**2
    for j in fp.design:
        row = M.getrow(j)
        ui, uv = row.indices.astype(np.int64), row.data.astype(np.complex128) / w2
        vv = uv / chi
        vi = ui.copy()
        if j in vi:
            pos = np.flatnonzero(vi == j)[0]
            vv = vv.copy()
            vv[pos] -= 1.0
        else:
            vi = np.r_[vi, j]
            vv = np.r_[vv, -1.0]
        Cre.append(emb.herm_outer(ui, uv, vi, vv))            # Re(conj(P_j) (v.w))
        Cim.append(emb.herm_outer(ui, 1j * uv, vi, vv))       # Re(-i conj(P_j)(v.w)) = Im(conj(P_j)(v.w))
    # objective: Re(conj(s) * (-scale/2) E_src) / rho_vac
    F0 = emb.herm_outer(np.array([Ng]), np.array([1.0 + 0j]),
                        np.array([fp.src]), np.array([-0.5 * fp.scale + 0j])) / fp.rho_vac
    return F0, A, Cre, Cim, emb.n


def sum_sparse(mats, n, weights=None):
    """Sum of many sparse matrices in one pass (avoids quadratic re-allocation)."""
    rs, cs, vs = [], [], []
    for k, A in enumerate(mats):
        c = A.tocoo()
        rs.append(c.row); cs.append(c.col)
        vs.append(c.data if weights is None else weights[k] * c.data)
    T = sp.coo_matrix((np.concatenate(vs), (np.concatenate(rs), np.concatenate(cs))), shape=(n, n)).tocsr()
    T.sum_duplicates()
    return T


def negative_pivots(B, t):
    """Number of negative eigenvalues of B - t I, by Sylvester's law of inertia:
    symmetric-mode sparse LU with diagonal pivoting only is an L D L^T
    factorization, and D has as many negative entries as B - t I has negative
    eigenvalues."""
    n = B.shape[0]
    C = (B - t * sp.identity(n, format="csr")).tocsc()
    lu = spla.splu(C, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                   options=dict(SymmetricMode=True))
    return int(np.sum(lu.U.diagonal() < 0))


def lambda_min(B):
    """Smallest eigenvalue of a sparse symmetric matrix, robust to indefiniteness.

    Shift-invert finds the eigenvalue nearest a small negative shift; an inertia
    count of B - t I just below it confirms that nothing lies lower. If
    something does, B is indefinite and the value returned is negative but only
    approximate."""
    Bc = B.tocsc()
    v = float(spla.eigsh(Bc, k=1, sigma=-1e-3, which="LM", return_eigenvectors=False,
                         tol=1e-10, maxiter=20000)[0])
    t = v - 1e-6 * abs(v) - 1e-14
    if negative_pivots(B, t) == 0:
        return v
    # Not positive definite. A shift of -1 usually lands on the negative
    # eigenvalue; otherwise report a tiny negative number as "indefinite".
    w = float(spla.eigsh(Bc, k=1, sigma=-1.0, which="LM", return_eigenvectors=False,
                         tol=1e-8, maxiter=20000)[0])
    return w if w < 0 else -1e-300
