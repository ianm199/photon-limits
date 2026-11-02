"""Python port of the mode-converter problem from Angeris, Diamandis, Vuckovic,
Boyd, "Bounds on efficiency metrics in photonics" (arXiv 2204.05243).

It mirrors cvxgrp/WaveOperators.jl (commit 2a5c2f4) and
cvxgrp/PhysicalBounds.jl (commit d211344, paper/mode-converter.jl and
src/construct_sdp.jl) line by line, including Julia's column-major point
ordering and its floating-point shape tests, so the matrices match the Julia
ones to rounding.

Physics: 2D scalar Helmholtz integral equation z + G diag(theta) z = G b on a
regular grid with spacing h, contrast theta in [0, 1] scaled by delta. The
SDP variable is x = (y, alpha), where y = theta * z is the design-region
polarization in real coordinates [Re; Im] and alpha is the Charnes-Cooper
scaling of the excitation.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import scipy.linalg as sla
from scipy.special import hankel1


def kernel1d(k, d, h):
    return -h * 1j * np.exp(1j * k * d) / (2 * k)


def kernel2d(k, d, h):
    """Vectorized WaveOperators.kernel2d over an array of distances d."""
    d = np.asarray(d, dtype=np.float64)
    out = np.empty(d.shape, dtype=np.complex128)
    near = d < h / 2
    far = ~near
    out[far] = -(h**2) * 0.25j * hankel1(0, k * d[far])
    out[near] = -(1j * h / k) * hankel1(1, k * h / 2) + 4 / (math.pi * k**2)
    return out


def generate_op(out_pos, in_pos, k, h, kernel):
    """G[i, j] = kernel(k, |out_i - in_j|, h). Positions are (N, 2) arrays."""
    diff = out_pos[:, None, :] - in_pos[None, :, :]
    # Julia's norm of a 2-tuple is hypot-like; sqrt(dx^2 + dy^2) agrees to
    # rounding, which is all the Hankel evaluation needs.
    d = np.sqrt(diff[..., 0] ** 2 + diff[..., 1] ** 2)
    return kernel(k, d, h)


@dataclass
class Grid:
    h: float
    k: float
    dims: tuple[int, int]
    contrast: np.ndarray  # (rows, cols), float64
    input: np.ndarray  # (rows, cols), complex128

    @staticmethod
    def make(height, width, h, k):
        dims = (math.floor(height / h) + 1, math.floor(width / h) + 1)
        return Grid(float(h), float(k), dims, np.zeros(dims), np.zeros(dims, dtype=np.complex128))

    def all_indices(self):
        """All 0-based (row, col) pairs in Julia column-major order."""
        r, c = self.dims
        cols, rows = np.meshgrid(np.arange(c), np.arange(r))
        return np.stack([rows.ravel(order="F"), cols.ravel(order="F")], axis=1)

    def pos(self, idx):
        """Julia pos(g, CartesianIndex) = h * (I - 1) with 1-based I."""
        return self.h * idx.astype(np.float64)


def rect_mask(g: Grid, position, shape, idx):
    p = g.pos(idx)
    rel0 = p[:, 0] - position[0]
    rel1 = p[:, 1] - position[1]
    return (0 <= rel0) & (rel0 <= shape[0]) & (0 <= rel1) & (rel1 <= shape[1])


def slab_mask(g: Grid, position, width, idx):
    p = g.pos(idx)
    rel = p[:, 0] - position
    return (-width / 2 <= rel) & (rel <= width / 2)


def vline_col(g: Grid, x):
    return math.floor(x / g.h)  # 0-based column; Julia adds 1 for 1-based


def compute_modes(g: Grid, idx):
    """Eigen-decomposition of -G \\ (I + k^2 G diag(contrast)) on a line.

    Eigenpairs are sorted like Julia's eigen for complex matrices: by real
    part, then imaginary part. LAPACK zgeev (used by both numpy and Julia)
    returns unit-norm eigenvectors.
    """
    contrast = g.contrast[idx[:, 0], idx[:, 1]]
    p = g.pos(idx)
    G = generate_op(p, p, g.k, g.h, kernel1d)
    M = -np.linalg.solve(G, np.eye(len(idx)) + g.k**2 * G @ np.diag(contrast))
    w, v = np.linalg.eig(M)
    order = np.lexsort((w.imag, w.real))
    return w[order], v[:, order]


def add_mode(g: Grid, col: int, n_mode: int):
    rows = np.arange(g.dims[0])
    idx = np.stack([rows, np.full_like(rows, col)], axis=1)
    _, vecs = compute_modes(g, idx)
    src = vecs[:, n_mode - 1]
    allidx = g.all_indices()
    b = generate_op(g.pos(allidx), g.pos(idx), g.k, g.h, kernel2d) @ src
    g.input += b.reshape(g.dims, order="F")
    return src


def schur_complement_full(M, b, keep):
    A = M[np.ix_(keep, keep)]
    B = M[np.ix_(keep, ~keep)]
    C = M[np.ix_(~keep, keep)]
    D = M[np.ix_(~keep, ~keep)]
    u, v = b[keep], b[~keep]
    lu = sla.lu_factor(D)
    A_other = -sla.lu_solve(lu, C)
    b_other = sla.lu_solve(lu, v)
    return A + B @ A_other, u - B @ b_other, A_other, b_other


@dataclass
class IntegralEquation:
    G_design: np.ndarray
    G_target: np.ndarray
    b_design: np.ndarray
    b_target: np.ndarray
    design_idx: np.ndarray
    target_idx: np.ndarray


def generate_G(g: Grid, design_mask_all, target_mask_all):
    allidx = g.all_indices()
    flat_contrast = g.contrast.ravel(order="F")
    flat_input = g.input.ravel(order="F")
    if np.any(design_mask_all & target_mask_all):
        raise ValueError("overlapping design and target regions")
    nz = (flat_contrast != 0) | target_mask_all
    nz_idx = allidx[nz]
    p = g.pos(nz_idx)
    Gop = generate_op(p, p, g.k, g.h, kernel2d)
    G = g.k**2 * Gop * flat_contrast[nz][None, :]
    in_design = design_mask_all[nz]
    G[np.arange(len(nz_idx))[~in_design], np.arange(len(nz_idx))[~in_design]] += 1.0
    keep = in_design | target_mask_all[nz]
    G_new, b_new, _, _ = schur_complement_full(G, flat_input[nz], keep)
    new_design = in_design[keep]
    Gd, bd, Gt, bt = schur_complement_full(G_new, b_new, new_design)
    kept_idx = nz_idx[keep]
    return IntegralEquation(Gd, Gt, bd, bt, kept_idx[new_design], kept_idx[~new_design])


def to_real_mat(M):
    return np.block([[M.real, -M.imag], [M.imag, M.real]])


def to_real_vec(v):
    return np.concatenate([v.real, v.imag])


@dataclass
class ModeConverter:
    phys: IntegralEquation
    c: np.ndarray  # complex output-mode vector, weighted and normalized
    grid: Grid
    design_count: int
    params: dict


def paper_mode_converter(n=60, width=1.6, height=1.0, contrast=10.0, k=2 * math.pi,
                         wg_width=0.25, d_size=1.0 / 3.0, in_mode=1, out_mode=2):
    """Builds the problem of PhysicalBounds.jl paper/mode-converter.jl."""
    g = Grid.make(height, width, 1 / n, k)
    allidx = g.all_indices()
    wg = slab_mask(g, height / 2, wg_width, allidx)
    g.contrast[allidx[wg, 0], allidx[wg, 1]] = contrast
    add_mode(g, vline_col(g, 0.0), in_mode)
    d_height = d_size
    d_width = d_size
    x_pos = height / 2 - d_height / 2
    y_pos = width / 2 - d_width / 2
    dmask = rect_mask(g, (x_pos, y_pos), (d_height, d_width), allidx)
    g.contrast[allidx[dmask, 0], allidx[dmask, 1]] = contrast
    tcol = vline_col(g, width)
    tmask = allidx[:, 1] == tcol
    phys = generate_G(g, dmask, tmask)
    rows = np.arange(g.dims[0])
    tidx = np.stack([rows, np.full_like(rows, tcol)], axis=1)
    _, vecs = compute_modes(g, tidx)
    w = np.sqrt(1 + g.contrast[:, -1])
    c = vecs[:, out_mode - 1] * w
    c = c / np.linalg.norm(c)
    phys.b_target = phys.b_target * w
    phys.G_target = w[:, None] * phys.G_target
    params = dict(n=n, width=width, height=height, contrast=contrast, k=k, wg_width=wg_width,
                  d_size=d_size, in_mode=in_mode, out_mode=out_mode, grid_dims=list(g.dims))
    return ModeConverter(phys, c, g, int(dmask.sum()), params)


def construct_matrices(phys: IntegralEquation, c_complex, b_factor=2.0):
    """PhysicalBounds.construct_matrices for a complex output vector c.

    Returns symmetric (P, Q, [A_i]) of size nd+1 with nd = 2 * design pixels.
    b_factor is the coefficient of b_i * y_i * alpha in tr(A_i X).
    PhysicalBounds.jl stores -b_i at both (i, end) and (end, i), which gives
    b_factor = 2. The physical constraint y_i (z_i - y_i) >= 0 with
    z = alpha b - G y gives b_factor = 1.
    """
    Gd = to_real_mat(phys.G_design)
    Gt = to_real_mat(phys.G_target)
    bd = to_real_vec(phys.b_design)
    bt = to_real_vec(phys.b_target)
    nd = bd.shape[0]
    c = to_real_vec(c_complex)
    nt2 = c.shape[0] // 2
    cr, ci = c[:nt2], c[nt2:]
    C = np.block([[np.outer(cr, cr) + np.outer(ci, ci), np.outer(cr, ci) - np.outer(ci, cr)],
                  [-np.outer(cr, ci) + np.outer(ci, cr), np.outer(cr, cr) + np.outer(ci, ci)]])

    def bordered(M, v, s):
        out = np.zeros((nd + 1, nd + 1))
        out[:nd, :nd] = M
        out[:nd, nd] = v
        out[nd, :nd] = v
        out[nd, nd] = s
        return 0.5 * (out + out.T)

    P = bordered(Gt.T @ C @ Gt, Gt.T @ C @ bt, bt @ C @ bt)
    Q = bordered(Gt.T @ Gt, Gt.T @ bt, bt @ bt)
    A = []
    for i in range(nd):
        gi = Gd[i, :]
        rows = np.concatenate([np.full(nd, i), np.arange(nd), [i, nd, i]])
        cols = np.concatenate([np.arange(nd), np.full(nd, i), [nd, i, i]])
        vals = np.concatenate([0.5 * gi, 0.5 * gi, [-0.5 * b_factor * bd[i]] * 2, [1.0]])
        A.append((rows, cols, vals))
    return P, Q, A, nd
