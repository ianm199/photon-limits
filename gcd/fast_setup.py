"""The 2504.10469 Fig. 2a LDOS problem as a dolphindes sparse QCQP, built as in gcd/calib_run.py.

Uses dolphindes (MIT License, Copyright (c) 2025 DolphinDes contributors;
github.com/physical-design-bounds/dolphindes, git 759ef85ab2a29c628a4481619f7b52aff583a50f).
setup(L, imchi, eps) returns (Q, VAC, n, mask, ei_design, info): Q holds A0, A1, A2, s0, s1, c0 and the
two global projectors [I, -iI]; the GCD loop itself runs in gcd/fast.py.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

# G = Gs + (the dense block B on rows x cols), filled by the patched get_GaaInv.
SPLIT = {}
# With operator="spec": the vacuum operator of the certifier's spec and its 1/omega^2.
SPEC = {}


def _GaaInv_perimeter(self, A_mask, chigrid=None):
    """dolphindes TM_FDFD.get_GaaInv (maxwell_fdfd.py at 759ef85, MIT License,
    Copyright (c) 2025 DolphinDes contributors) with A^-1 B solved only for the nonzero columns
    of B, as in gcd/gcd_run.py."""
    M = self._assemble_M(chigrid)
    flat_A_mask = A_mask.flatten()
    designInd = np.nonzero(flat_A_mask)[0]
    backgroundInd = np.nonzero(~flat_A_mask)[0]
    A = (M[:, backgroundInd])[backgroundInd, :]
    B = sp.csc_array((M[:, designInd])[backgroundInd, :])
    C = (M[:, backgroundInd])[designInd, :]
    D = (M[designInd, :])[:, designInd]
    cols = np.nonzero(np.diff(B.indptr))[0]
    lu = spla.splu(sp.csc_matrix(A))
    X = lu.solve(B[:, cols].toarray())
    CXd = (C @ X)
    nzr = np.nonzero(np.any(CXd != 0, axis=1))[0]
    blk = CXd[nzr, :]
    ii, jj = np.meshgrid(nzr, cols, indexing="ij")
    CA = sp.csc_array((blk.ravel(), (ii.ravel(), jj.ravel())), shape=(len(designInd), len(designInd)))
    Gfac = SPEC["gfac"] if SPEC else self.MU_0 / self.k**2
    SPLIT.update(Gs=sp.csc_array(D) * Gfac, rows=nzr, cols=cols, B=-blk * Gfac)
    return (D - CA) * Gfac, M


def setup(L, imchi, eps=0.0, operator="dolphindes"):
    """operator="spec" replaces dolphindes' vacuum operator (its own PML, periodic edges) by the M
    of the sparse-ldos spec that gcd/make_spec_and_y.py writes for this L and Im chi, so GCD keeps
    the certifier's operator feasible."""
    from dolphindes import photonics, geometry
    from dolphindes.maxwell import maxwell_fdfd
    from dolphindes.cvxopt import qcqp
    # gcd/fast.py factorizes A(lambda) itself; skip dolphindes' symbolic analysis.
    qcqp.SparseSharedProjQCQP._initialize_Acho = lambda self: None
    maxwell_fdfd.TM_FDFD.get_GaaInv = _GaaInv_perimeter
    chi = complex(5.0, imchi); omega = 2 * np.pi; dl = 1 / 40
    Npmlsep = int(0.5 / dl); Npmlx = Npmly = int(0.5 / dl); Mx = My = int(round(L / dl)); Dx = int(round(0.2 / dl))
    Nx, Ny = Npmlx * 2 + Npmlsep * 2 + Dx + Mx, Npmly * 2 + Npmlsep * 2 + My
    cx, cy = Npmlx + Npmlsep, Ny // 2
    ji = np.zeros((Nx, Ny), complex); ji[cx, cy] = 1 / dl / dl
    if operator == "spec":
        import make_spec_and_y as msy
        spec = msy.build_spec(Mx, imchi, 1e11)[0]
        g = spec["grid"]
        assert (g["nx"], g["ny"]) == (Nx, Ny), (g["nx"], g["ny"], Nx, Ny)
        c = lambda k: np.asarray(g[k]["re"]) + 1j * np.asarray(g[k]["im"])
        M = msy.operator(c("inv_s_x_int"), c("inv_s_x_half"), c("inv_s_y_int"), c("inv_s_y_half"), g["inv_h2"], g["omega_sq"])
        SPEC.update(M=sp.csc_array(M), gfac=1.0 / g["omega_sq"])
        maxwell_fdfd.TM_FDFD._assemble_M = lambda self, chigrid=None: SPEC["M"]
    elif operator != "dolphindes":
        raise ValueError(operator)
    mask = np.zeros((Nx, Ny), bool); mask[cx + Dx: cx + Dx + Mx, Npmly + Npmlsep: Npmly + Npmlsep + My] = True
    geo = geometry.CartesianFDFDGeometry(Nx=Nx, Ny=Ny, Npmlx=Npmlx, Npmly=Npmly, dx=dl, dy=dl)
    p = photonics.Photonics_TM_FDFD(omega=omega, geometry=geo, chi=chi, des_mask=mask, ji=ji,
                                    chi_background=np.zeros((Nx, Ny), complex), sparseQCQP=True)
    ei = p.get_ei(ji, update=True)
    VAC = float(-np.sum(0.5 * np.real(ji.conj() * ei) * dl * dl))
    n = int(mask.sum())
    A0 = sp.csc_array((n, n), dtype=complex) if eps == 0 else (-eps) * sp.eye_array(n, dtype=complex, format="csc")
    p.set_objective(s0=-(1 / 4) * 1j * omega * ei[p.des_mask].conj(), A0=A0, c0=VAC, denseToSparse=True)
    p.setup_QCQP(Pdiags="global", verbose=0)
    info = dict(grid=[Nx, Ny], Dx=Dx, w=dl * dl, cbar=np.conj(1 / chi), split=dict(SPLIT))
    return p.QCQP, VAC, n, mask, ei[p.des_mask], info
