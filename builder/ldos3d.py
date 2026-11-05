"""3D vector FDFD for LDOS (Purcell) bound instances.

Physics (units c = eps0 = mu0 = 1, wavelength 1, omega = k = 2 pi):
  curl curl E - omega^2 (1 + chi(r)) E = i omega J.
Yee grid of spacing h with a stretched-coordinate PML. Components sit on cell
edges: Ex at ((i+1/2)h, jh, kh), Ey at (ih, (j+1/2)h, kh), Ez at (ih, jh, (k+1/2)h).
A voxel is a Yee cell (i, j, k) with its three edge components above.

With M = C_h C_e - omega^2 (vacuum, PML included):
  G0 = omega^2 M^-1,  E_i = i omega M^-1 J,  E = E_i + G0 P,  P = chi E.
LDOS rho = -(1/2) Re (conj(J) . E) h^3 summed; for J = e_s / h^3 this is
-(1/2) Re E_s. In the continuum rho_vac = omega^2 / (12 pi).

Unknown order: component-major, (c, ix, iy, iz) -> c * N + (ix * ny + iy) * nz + iz,
c = 0, 1, 2 for x, y, z, N = nx ny nz.
"""

from __future__ import annotations

import math
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

OMEGA = 2 * math.pi
RHO_VAC_CONTINUUM = OMEGA**2 / (12 * math.pi)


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


def _deriv1(n, h, s, forward):
    e = np.ones(n)
    if forward:
        D = sp.diags([-e, e[:-1]], [0, 1], shape=(n, n)) / h
    else:
        D = sp.diags([e, -e[:-1]], [0, -1], shape=(n, n)) / h
    return sp.diags(1 / s) @ D


def vacuum_operator(dims, h, npml, omega=OMEGA):
    """M = C_h C_e - omega^2 I with SC-PML on all six faces, PEC outside."""
    nx, ny, nz = dims
    Ix, Iy, Iz = (sp.identity(n, format="csr") for n in dims)

    def ops(forward):
        dx = _deriv1(nx, h, _pml_stretch(nx, npml, h, omega, forward), forward)
        dy = _deriv1(ny, h, _pml_stretch(ny, npml, h, omega, forward), forward)
        dz = _deriv1(nz, h, _pml_stretch(nz, npml, h, omega, forward), forward)
        return (sp.kron(sp.kron(dx, Iy), Iz), sp.kron(sp.kron(Ix, dy), Iz),
                sp.kron(sp.kron(Ix, Iy), dz))

    def curl(Dx, Dy, Dz):
        return sp.bmat([[None, -Dz, Dy], [Dz, None, -Dx], [-Dy, Dx, None]])

    Ce = curl(*ops(True))    # E (edges) -> H (faces), forward differences
    Ch = curl(*ops(False))   # H -> E, backward differences
    n3 = 3 * nx * ny * nz
    return (Ch @ Ce - omega**2 * sp.identity(n3)).tocsc()


def positions(dims, h):
    """(3N, 3) coordinates of every E component, in the unknown order."""
    nx, ny, nz = dims
    ix, iy, iz = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    base = np.stack([ix.ravel(), iy.ravel(), iz.ravel()], axis=1).astype(float)
    out = []
    for c in range(3):
        p = base.copy()
        p[:, c] += 0.5
        out.append(p * h)
    return np.concatenate(out)


def unknown(dims, c, ix, iy, iz):
    nx, ny, nz = dims
    return c * nx * ny * nz + (ix * ny + iy) * nz + iz


class _MklComplex:
    """MKL PARDISO on a complex unsymmetric CSR matrix (mtype 13), through pypardiso's mkl_rt."""

    def __init__(self, M):
        import ctypes

        import pypardiso
        c_int_p = ctypes.POINTER(ctypes.c_int32)
        self._ct = ctypes
        self._lib = pypardiso.PyPardisoSolver().libmkl
        self._f = ctypes.CDLL(self._lib._name).pardiso  # own handle: pypardiso sets argtypes on its copy
        self._f.restype = None
        A = M.tocsr()
        A.sort_indices()
        self.n = A.shape[0]
        self.a = np.ascontiguousarray(A.data, dtype=np.complex128)
        self.ia = np.ascontiguousarray(A.indptr, dtype=np.int32)
        self.ja = np.ascontiguousarray(A.indices, dtype=np.int32)
        self.pt = np.zeros(64, dtype=np.int64)
        self.iparm = np.zeros(64, dtype=np.int32)
        ip = self.iparm
        ip[0] = 1    # no solver defaults
        ip[1] = 3    # parallel nested dissection (METIS)
        ip[7] = 2    # iterative refinement steps
        ip[9] = 13   # pivot perturbation 1e-13
        ip[10] = 1   # scaling
        ip[12] = 1   # weighted matching
        ip[17] = -1  # report factor nonzeros
        ip[23] = 1   # two-level parallel factorization
        ip[34] = 1   # zero-based indices
        self._int_p = c_int_p
        self._call(12, np.zeros(1, np.complex128), np.zeros(1, np.complex128), 1)
        self.fill = int(ip[17])
        self.peak_kb = int(max(ip[14], ip[15] + ip[16]))
        self.perturbed = int(ip[13])

    def _call(self, phase, b, x, nrhs):
        ct = self._ct
        p = lambda arr: arr.ctypes.data_as(ct.c_void_p)  # noqa: E731
        i32 = lambda v: ct.byref(ct.c_int32(v))  # noqa: E731
        err = ct.c_int32(0)
        self._f(p(self.pt), i32(1), i32(1), i32(13), i32(phase), i32(self.n), p(self.a), p(self.ia),
                p(self.ja), ct.c_void_p(), i32(nrhs), p(self.iparm), i32(0), p(b), p(x), ct.byref(err))
        if err.value != 0:
            raise RuntimeError(f"pardiso phase {phase} error {err.value}")

    def solve(self, b):
        shape = b.shape
        B = np.asfortranarray(b.reshape(self.n, -1), dtype=np.complex128)
        X = np.zeros_like(B, order="F")
        self._call(33, B, X, B.shape[1])
        return X.reshape(shape)

    def free(self):
        z = np.zeros(1, np.complex128)
        self._call(-1, z, z, 1)


class Factor:
    """A factorization of a sparse complex matrix with a named backend; records timings."""

    def __init__(self, M, backend="mkl", threads=1):
        self.backend, self.n, self.nnz = backend, M.shape[0], M.nnz
        self.peak_kb = self.perturbed = None
        t = time.perf_counter()
        if backend == "mkl":
            self._mkl = _MklComplex(M)
            self.fill, self.peak_kb, self.perturbed = self._mkl.fill, self._mkl.peak_kb, self._mkl.perturbed
            self._solve = self._mkl.solve
        elif backend == "splu":
            self._lu = spla.splu(M, permc_spec="COLAMD")
            self.fill = self._lu.L.nnz + self._lu.U.nnz
            self._solve = self._lu.solve
        elif backend == "mumps":
            import mumps  # python-mumps
            self._ctx = mumps.Context()
            self._ctx.factor(M.tocsc())
            self.fill = None
            self._solve = self._ctx.solve
        elif backend == "pardiso":
            # Real 2x2 embedding [[A, -B], [B, A]] of A + iB for MKL PARDISO via pypardiso.
            import pypardiso
            A, B = M.real.tocsr(), M.imag.tocsr()
            R = sp.bmat([[A, -B], [B, A]]).tocsr()
            self._ps = pypardiso.PyPardisoSolver()
            self._ps.factorize(R)
            self._R = R
            self.fill = None

            def solve(b):
                b2 = b.reshape(self.n, -1)
                rhs = np.concatenate([b2.real, b2.imag])
                x = self._ps.solve(self._R, rhs)
                x = x.reshape(2 * self.n, -1)
                out = x[: self.n] + 1j * x[self.n:]
                return out.reshape(b.shape)
            self._solve = solve
        else:
            raise ValueError(backend)
        self.factor_s = time.perf_counter() - t
        self.solve_s = 0.0

    def solve(self, b):
        t = time.perf_counter()
        x = self._solve(np.asarray(b, dtype=np.complex128))
        self.solve_s += time.perf_counter() - t
        return x

    def free(self):
        if self.backend == "mkl":
            self._mkl.free()
        elif self.backend == "pardiso":
            self._ps.free_memory(everything=True)


def box_dims(extent_cells, margin_cells, npml):
    """Grid dims for a payload box of extent_cells per axis plus margin and PML on each side."""
    return tuple(int(e) + 2 * (margin_cells + npml) for e in extent_cells)


def point_source_ldos(fac, dims, h, s_index):
    """rho = -(1/2) Re E_s for J = e_s / h^3, plus the field E (3N,)."""
    rhs = np.zeros(3 * int(np.prod(dims)), dtype=np.complex128)
    rhs[s_index] = 1.0 / h**3
    E = 1j * OMEGA * fac.solve(rhs)
    return -0.5 * float(np.real(E[s_index])), E


def material_operator(M0, chi_vec):
    """M0 - omega^2 diag(chi) for a per-unknown susceptibility vector (0 off the material)."""
    return (M0 - OMEGA**2 * sp.diags(chi_vec)).tocsc()


def green_block(fac, idx):
    """G0 restricted to the unknowns idx (omega^2 M^-1 columns), shape (len(idx), len(idx))."""
    n = fac.n
    rhs = np.zeros((n, len(idx)), dtype=np.complex128)
    rhs[idx, np.arange(len(idx))] = 1.0
    X = fac.solve(rhs)
    return OMEGA**2 * X[idx, :]
