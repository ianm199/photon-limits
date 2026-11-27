"""2D TM LDOS (Purcell) bound instances, after Chao, Amaolo, Molesky, Rodriguez,
"Bounds as blueprints" (arXiv 2504.10469), Fig. 2a and Appendix A.

Physics (units c = eps0 = mu0 = 1, wavelength 1, omega = 2 pi):
  -lap E - omega^2 (1 + chi(r)) E = i omega J,   chi(r) in {0, chi} on the
  L x L design region, a point dipole J at distance d from its left side.
FDFD on a square grid of spacing h = 1/40 with a stretched-coordinate PML.
With M = -lap_h - omega^2 (vacuum, PML included):
  G0 = omega^2 M^-1,  E_i = i omega M^-1 J,  E = E_i + G0 P,  P = chi E.
LDOS rho = -(1/2) Re(conj(J) . E) h^2 summed; for J = e_s / h^2 this is
-(1/2) Re E(r_s). rho_vac uses E_i only; rho_sca(P) = -(1/2) Re (G0 P)(r_s).

QCQP (Appendix A, pixel-level "local" constraints, O = 0):
  maximize rho_sca(P) / rho_vac
  s.t. for every design pixel j:  conj(P_j) (chi^-1 P_j - (G0 P)_j - E_i,j) = 0,
       real and imaginary parts as two real equalities.
These hold exactly for every binary structure: at each pixel either P_j = 0 or
chi^-1 P_j = E_j. Shor lifting with w = (P, s), s = 1, real coordinates
x = (Re P, Im P, s), n = 2N + 1.
"""

from __future__ import annotations

import math
import os
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

OMEGA = 2 * math.pi

# With LDOS_SYM_Y_EDGE=1 the operator drops the flux through the outer high-y edge, as it
# does at the low-y edge. The two edges then carry the same boundary condition and M is
# exactly symmetric under iy -> ny - 1 - iy.
SYM_Y_EDGE = os.environ.get("LDOS_SYM_Y_EDGE") == "1"


@dataclass
class LdosGeometry:
    L_cells: int = 20          # design side in cells (L = L_cells * h)
    d_cells: int = 8           # source to nearest design pixel center, in cells
    res: int = 40              # cells per wavelength
    margin_cells: int = 20     # vacuum between design/source and the PML
    pml_cells: int = 20
    src_row_offset: int = 0    # 0: source on row L_cells // 2 (one of the two middle rows)

    @property
    def h(self):
        return 1.0 / self.res

    @property
    def source_row(self):
        return source_row(self.L_cells, self.src_row_offset)

    @property
    def mirror_symmetric(self):
        return self.source_row == "axis"


SOURCE_ROWS = ("offset", "axis")


def source_row(L_cells, src_row_offset=0):
    """Where the source sits relative to the design's horizontal mirror axis. With an odd
    L_cells, row L_cells // 2 is the middle row, the source lies on the axis and the instance
    is mirror-symmetric ("axis"). With an even L_cells the axis falls between rows
    L_cells / 2 - 1 and L_cells / 2, so the source sits half a cell off it ("offset"); that is
    the convention of the G4/G5b ladder and of dolphindes."""
    return "axis" if L_cells % 2 == 1 and src_row_offset == 0 else "offset"


def add_size_args(ap):
    """--L-cells N, or --L wavelengths with --source-row picking the cell count's parity."""
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--L-cells", type=int, help="design side in cells")
    g.add_argument("--L", type=float, help="design side in wavelengths; the cell count is L * 40, plus one cell "
                   "when --source-row needs the other parity")
    ap.add_argument("--source-row", choices=SOURCE_ROWS,
                    help="offset: even cell count, source half a cell off the mirror axis (default with --L); "
                         "axis: odd cell count, source on the axis, mirror-symmetric instance")


def refined(geom, k):
    """The same physical instance on a grid k times finer, for odd k.

    Every length keeps its value in wavelengths: the design side, the distance from the
    source to the design's edge ((d_cells - 1/2) h), the source's height on the design's
    side, the margin and the PML thickness. An odd k keeps the source on a grid node.
    """
    if k == 1:
        return geom
    if k < 1 or k % 2 == 0:
        raise SystemExit(f"--refine {k}: the factor must be odd, so that the source stays on a node")
    if geom.src_row_offset != 0:
        raise SystemExit("--refine needs a base geometry with src_row_offset 0")
    return LdosGeometry(
        L_cells=geom.L_cells * k,
        d_cells=geom.d_cells * k - (k - 1) // 2,
        res=geom.res * k,
        margin_cells=geom.margin_cells * k,
        pml_cells=geom.pml_cells * k,
        src_row_offset=0 if geom.source_row == "axis" else (k - 1) // 2,
    )


def cells_from_args(a, res=40):
    """The design side in cells from add_size_args' arguments."""
    if a.L_cells is not None:
        if a.source_row is not None and a.source_row != source_row(a.L_cells):
            raise SystemExit(f"--L-cells {a.L_cells} gives source row {source_row(a.L_cells)!r}, "
                             f"not {a.source_row!r}: use an {'odd' if a.source_row == 'axis' else 'even'} count")
        return a.L_cells
    Lc = int(round(a.L * res))
    want = a.source_row or "offset"
    if source_row(Lc) != want:
        Lc += 1
    return Lc


def _pml_stretch(n, npml, h, omega, at_half):
    """Complex stretch factors s = 1 + i sigma/omega on integer or half-integer points."""
    m = 3
    sigma_max = -(m + 1) * math.log(1e-8) / (2 * npml * h)
    x = np.arange(n) + (0.5 if at_half else 0.0)
    d = np.zeros(n)
    left = x < npml
    right = x > n - 1 - npml
    d[left] = (npml - x[left]) / npml
    d[right] = (x[right] - (n - 1 - npml)) / npml
    d = np.clip(d, 0, 1)
    return 1 + 1j * sigma_max * d**m / omega


def inv_stretch(n, npml, h, omega, at_half, axis):
    """1 / s on integer or half-integer points of one axis, as the operator uses it."""
    inv = 1 / _pml_stretch(n, npml, h, omega, at_half)
    if SYM_Y_EDGE and axis == "y" and at_half:
        inv[-1] = 0.0
    return inv


def _deriv(n, h, forward):
    e = np.ones(n)
    if forward:
        return sp.diags([-e, e[:-1]], [0, 1], shape=(n, n)) / h
    return sp.diags([e, -e[:-1]], [0, -1], shape=(n, n)) / h


def vacuum_operator(nx, ny, h, npml, omega=OMEGA):
    """M = -(Dxb Dxf + Dyb Dyf) - omega^2 with SC-PML, row-major index ix * ny + iy."""
    Ix, Iy = sp.identity(nx), sp.identity(ny)
    Dxf = sp.kron(sp.diags(inv_stretch(nx, npml, h, omega, True, "x")) @ _deriv(nx, h, True), Iy)
    Dxb = sp.kron(sp.diags(inv_stretch(nx, npml, h, omega, False, "x")) @ _deriv(nx, h, False), Iy)
    Dyf = sp.kron(Ix, sp.diags(inv_stretch(ny, npml, h, omega, True, "y")) @ _deriv(ny, h, True))
    Dyb = sp.kron(Ix, sp.diags(inv_stretch(ny, npml, h, omega, False, "y")) @ _deriv(ny, h, False))
    lap = Dxb @ Dxf + Dyb @ Dyf
    return (-lap - omega**2 * sp.identity(nx * ny)).tocsc()


@dataclass
class LdosProblem:
    geom: LdosGeometry
    G: np.ndarray        # G0 restricted to design x design (N x N complex)
    g_src: np.ndarray    # G0[source, design] (N,)
    E_i: np.ndarray      # incident field on design pixels (N,), normalized max|E_i| = 1
    rho_vac: float       # vacuum LDOS with the same normalization
    scale: float         # source amplitude that makes max|E_i| = 1 on the design
    design_xy: np.ndarray
    src_xy: tuple
    dims: tuple


def build_problem(geom: LdosGeometry) -> LdosProblem:
    h = geom.h
    p, mg, Lc, dc = geom.pml_cells, geom.margin_cells, geom.L_cells, geom.d_cells
    # x: [pml][margin][source column][d_cells - 1 gap][design][margin][pml]
    x0 = p + mg + dc                     # first design column index
    nx = x0 + Lc + mg + p
    ny = p + mg + Lc + mg + p
    y0 = p + mg
    src = (x0 - dc, y0 + Lc // 2 + geom.src_row_offset)
    design = [(x0 + i, y0 + j) for i in range(Lc) for j in range(Lc)]
    idx = lambda ix, iy: ix * ny + iy  # noqa: E731
    M = vacuum_operator(nx, ny, h, p)
    lu = spla.splu(M)
    cols = [idx(*src)] + [idx(*q) for q in design]
    rhs = np.zeros((nx * ny, len(cols)), dtype=np.complex128)
    rhs[cols, np.arange(len(cols))] = 1.0
    Minv = lu.solve(rhs)                 # columns of M^-1
    rows = np.array([idx(*q) for q in design])
    G = OMEGA**2 * Minv[rows, 1:]
    g_src = OMEGA**2 * Minv[idx(*src), 1:]
    # J = e_s / h^2, so E_i = i omega M^-1[:, s] / h^2.
    E_i = 1j * OMEGA * Minv[rows, 0] / h**2
    E_i_src = 1j * OMEGA * Minv[idx(*src), 0] / h**2
    scale = 1.0 / np.max(np.abs(E_i))
    E_i = E_i * scale
    rho_vac = -0.5 * float(np.real(E_i_src)) * scale**2
    return LdosProblem(geom, G, g_src, E_i, rho_vac, scale, np.array(design), src, (nx, ny))


def forward_ldos(prob: LdosProblem, chi: complex, mask: np.ndarray) -> float:
    """LDOS enhancement 1 + rho_sca / rho_vac of a binary design (mask over pixels)."""
    N = prob.G.shape[0]
    D = np.diag(mask.astype(float) * chi)
    E = np.linalg.solve(np.eye(N) - prob.G @ D, prob.E_i)
    P = mask * chi * E
    # The source amplitude is `scale`, so rho_sca = -(1/2) scale Re (G0 P)(r_s).
    rho_sca = -0.5 * prob.scale * float(np.real(prob.g_src @ P))
    return 1.0 + rho_sca / prob.rho_vac, P


def herm_real(H):
    """Real symmetric embedding of a Hermitian form on w = u + i v."""
    return np.block([[H.real, -H.imag], [H.imag, H.real]])


def sdp_data(prob: LdosProblem, chi: complex):
    """Returns real symmetric F0 with x^T F0 x = rho_sca / (scale rho_vac), so
    eta = 1 + scale x^T F0 x (instances record this in sense.scale), the list of
    constraint matrices C_k (2N of them), and the (A, b) pieces for the
    normalization direction. Real coordinates x = (Re P, Im P, s)."""
    G, E, g = prob.G, prob.E_i, prob.g_src
    N = G.shape[0]
    n = 2 * N + 1
    ci = 1.0 / chi
    # w = (z, s) with s real: the 2(N+1) real embedding is (Re z, Re s, Im z, Im s);
    # drop Im s and reorder to (Re z, Im z, s).

    def emb(K):
        H = herm_real(0.5 * (K + K.conj().T))
        sel = np.r_[np.arange(N), np.arange(N + 1, 2 * N + 1), N]
        return H[np.ix_(sel, sel)]

    # objective: w^H Ko w = s * (-1/2) g^T z
    Ko = np.zeros((N + 1, N + 1), dtype=np.complex128)
    Ko[N, :N] = -0.5 * g
    F0 = emb(Ko) / prob.rho_vac
    # per-pixel constraint matrices: K_j has row j = chi^-1 e_j - G[j,:], and -E_j at (j, s)
    Cs = []
    for j in range(N):
        K = np.zeros((N + 1, N + 1), dtype=np.complex128)
        K[j, :N] = -G[j, :]
        K[j, j] += ci
        K[j, N] = -E[j]
        Cs.append(emb(K))          # Re part:  w^H Herm(K) w = Re(w^H K w)
        Cs.append(emb(-1j * K))    # Im part:  Re(w^H (-iK) w) = Im(w^H K w)
    return F0, Cs, n


def normalization_direction(Cs, n, kappa):
    """F_nu = -sum_j Im-constraint_j + kappa e_s e_s^T (s is the last coordinate)."""
    A = -sum(Cs[1::2])
    A = A.copy()
    A[n - 1, n - 1] += kappa
    return A


def _quad(n, i, j, v):
    """Symmetric sparse M with x^T M x = sum_k v_k x_{i_k} x_{j_k}."""
    T = sp.coo_matrix((v, (i, j)), shape=(n, n)).tocsr()
    return ((T + T.T) * 0.5).tocsr()


def sdp_data_sparse(prob: LdosProblem, chi: complex):
    """Sparse version of sdp_data, same matrices. Coordinates x = (Re P, Im P, s):
    a_j = x_j, b_j = x_{N+j}, s = x_{2N}. For constraint row k = K[j, :] = p + i q
    over w = (z, s): Re(conj(z_j) k.w) = sum_l a p_l u_l - a q_l v_l + b p_l v_l + b q_l u_l
    and Im(conj(z_j) k.w) = sum_l a p_l v_l + a q_l u_l - b p_l u_l + b q_l v_l,
    with u_l, v_l the real and imaginary coordinates of w_l (v_s = 0)."""
    G, E, g = prob.G, prob.E_i, prob.g_src
    N = G.shape[0]
    n = 2 * N + 1
    lN = np.arange(N)
    u = np.r_[lN, 2 * N]                  # real coordinate of w_l, l = 0..N (s last)
    v = np.r_[N + lN]                     # imaginary coordinates of z_l
    Cs = []
    for j in range(N):
        k = np.r_[-G[j, :], -E[j]]
        k[j] += 1.0 / chi
        p, q = k.real, k.imag
        a, b = j, N + j
        pz, qz = p[:N], q[:N]
        ones_u = np.ones(N + 1, dtype=int)
        ones_v = np.ones(N, dtype=int)
        # Re part
        i_re = np.r_[a * ones_u, a * ones_v, b * ones_v, b * ones_u]
        j_re = np.r_[u, v, v, u]
        v_re = np.r_[p, -qz, pz, q]
        # Im part
        i_im = np.r_[a * ones_v, a * ones_u, b * ones_u, b * ones_v]
        j_im = np.r_[v, u, u, v]
        v_im = np.r_[pz, q, -p, qz]
        Cs.append(_quad(n, i_re, j_re, v_re))
        Cs.append(_quad(n, i_im, j_im, v_im))
    # objective: Re(s * (-1/2) g.z) = -(1/2) sum_l (Re g_l u_l - Im g_l v_l) s
    s = 2 * N
    F0 = _quad(n, np.full(2 * N, s), np.r_[lN, N + lN],
               np.r_[-0.5 * g.real, 0.5 * g.imag] / prob.rho_vac)
    return F0, Cs, n
