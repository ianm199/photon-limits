"""Loader for the Schur-lab dataset (research/schur-lab/README.md).

Run it under the sparse environment, which provides numpy, scipy and scikit-sparse:

    completion/run.sh -c "import sys; sys.path.insert(0, 'research/schur-lab'); import load; ..."
    completion/run.sh research/schur-lab/load.py            # lists what is saved and self-checks one system

    M, rhs, dy, apply_M = load.load_system("1", "final")

`size` is 0.5, 1, 1.5, 2 (or "L1p5"); `it` is an iteration number or a role name:
"early" (it 1), "mid" (it 20; 25 at 2λ), "transition" (first gap < 0.5; not saved at 2λ), "late" (the last gap role),
"final". M is symmetric positive definite, (2N+1)^2 real, rows ordered (Re pixel 0..N-1,
Im pixel 0..N-1, t). rhs is the corrector right side and dy = M^-1 rhs from the solver's
Cholesky of M. apply_M(v) returns M v from the factors of X̂⁻¹ and S, without M.
"""

from __future__ import annotations

import functools
import json
import os
import sys

import numpy as np
import scipy.sparse as sp

LAB = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(LAB, "..", ".."))
DATA = os.path.join(LAB, "data")
for _p in (os.path.join(ROOT, "completion"), LAB):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import field as F  # noqa: E402  (completion/field.py, read only)
from chordal import Supernodal  # noqa: E402
from cipm import CompletionIPM, field_pattern  # noqa: E402  (completion/cipm.py)
from capture import unpack_blocks  # noqa: E402

TAGS = {"0.5": "L0p5", "1": "L1", "1.5": "L1p5", "2": "L2"}


def tag(size):
    s = str(size)
    if s in TAGS.values():
        return s
    s = ("%g" % float(s))
    return TAGS[s]


def run_dir(size):
    return os.path.join(DATA, tag(size))


def iterations(size):
    """{iteration: [roles]} of the saved systems of one size."""
    sj = json.load(open(os.path.join(run_dir(size), "saver.json")))
    return {int(k): v for k, v in sorted(sj["saved"].items(), key=lambda kv: int(kv[0]))}


def resolve(size, it):
    """An iteration number from a number or a role name (early, mid, transition, late, final)."""
    its = iterations(size)
    if isinstance(it, (int, np.integer)):
        if int(it) not in its:
            raise KeyError(f"{tag(size)} has iterations {sorted(its)}")
        return int(it)
    ks = sorted(its)
    want = {"early": lambda: ks[0], "final": lambda: ks[-1],
            "mid": lambda: next(k for k in ks if any(r.startswith("it=") and r != "it=1" for r in its[k])),
            "transition": lambda: next(k for k in ks if "gap<0.5" in its[k]),
            "late": lambda: next(k for k in reversed(ks) if any(r.startswith("gap<") and r != "gap<0.5" for r in its[k]))}
    try:
        return want[it]()
    except StopIteration:
        raise KeyError(f"{tag(size)} has no iteration with role {it!r}; saved: {its}") from None


def geometry(size):
    """xy (N, 2) pixel grid coordinates (row-major, k = i * L_cells + j), con_pixel (2N+1) the pixel of each
    constraint (-1 for t), con_part (0 Re, 1 Im, 2 t), perm of the chordal ordering."""
    z = np.load(os.path.join(run_dir(size), "geometry.npz"))
    return {k: z[k] for k in z.files}


@functools.lru_cache(maxsize=4)
def problem(size_tag, block=512):
    """The CPU CompletionIPM of one instance (operators A, A*, the block solves) and its run.json."""
    info = json.load(open(os.path.join(run_dir(size_tag), "run.json")))
    inst = os.path.join(ROOT, info["instance"])
    meta, U, r = F.load(inst)
    eps = 1e-10                                   # the --eps of every dataset run
    pr = F.FieldProblem(meta, U, r, eps)
    sym = Supernodal(field_pattern(pr), order="metis", relax=None if info["relax"] == "none" else info["relax"])
    g = np.load(os.path.join(run_dir(size_tag), "geometry.npz"))
    if not np.array_equal(sym.perm, g["perm"]):
        raise RuntimeError("chordal ordering differs from the one the factors were saved with")
    return CompletionIPM(pr, sym, block=block, device="cpu"), info


class System:
    """One saved Newton system: arrays are read when first used."""

    def __init__(self, size, it, mmap=True):
        self.size, self.tag, self.it = size, tag(size), resolve(size, it)
        self.dir = os.path.join(run_dir(size), f"it{self.it:04d}")
        self.meta = json.load(open(os.path.join(self.dir, "meta.json")))
        self.N = self.meta["N"]
        self.mmap = mmap
        self._M = None
        self._v = None
        self._st = None
        self.ip, self.info = problem(self.tag)

    @property
    def M(self):
        if self._M is None:
            self._M = np.load(os.path.join(self.dir, "M.npy"), mmap_mode="r" if self.mmap else None)
        return self._M

    @property
    def vecs(self):
        if self._v is None:
            self._v = dict(np.load(os.path.join(self.dir, "vecs.npz")))
        return self._v

    @property
    def rhs(self):
        return self.vecs["rhs"]

    @property
    def dy(self):
        return self.vecs["dy"]

    @property
    def state(self):
        if self._st is None:
            z = np.load(os.path.join(self.dir, "state.npz"))
            self._st = dict(x=z["x"], S=z["S"], LD=(unpack_blocks(z["LD_flat"], z["LD_shapes"]), z["D"]),
                            LS=unpack_blocks(z["LS_flat"], z["LS_shapes"]))
        return self._st

    # ---- M v without M --------------------------------------------------------------
    def apply_M(self, v):
        """M v for a real vector of length 2N+1: A(herm(X̂ A*(v) W)) with the saved factors (two block
        solves per column of the n x n matrices; see README.md for the cost)."""
        ip, st = self.ip, self.state
        G = ip.dev.make_G(ip.At(np.asarray(v, dtype=float)))
        K = ip.dev.pass_xgw(st["LD"], st["LS"], G)[0]
        return ip.A(K)

    def apply_M_multi(self, V):
        """M V for the columns of V (2N+1, k). The columns of W = S⁻¹ are solved once for all k vectors,
        so the cost per vector falls from 2n solves toward n."""
        ip, st, dev = self.ip, self.state, self.ip.dev
        V = np.asarray(V, dtype=float)
        n, b = ip.pr.n, dev.b
        Gs = [dev.make_G(ip.At(V[:, k])) for k in range(V.shape[1])]
        Ks = [np.empty(len(ip.sym.E.data), dtype=np.complex128) for _ in Gs]
        for j0 in range(0, n, b):
            j1 = min(n, j0 + b)
            w = dev.chol_solve(st["LS"], dev.eye_cols(j0, j1))
            for G, K in zip(Gs, Ks):
                dev.gather_cols(dev.xhat_solve(st["LD"], dev.apply_G(G, w)), j0, j1, K)
        return np.stack([ip.A(dev.herm(K)) for K in Ks], axis=1)

    # ---- dense objects (small sizes) -------------------------------------------------
    def dense(self):
        """(X̂, W): the maximum-determinant completion of X and S⁻¹ as dense n x n complex matrices.
        Read from dense.npz when saved (0.5 and 1), else computed with n solves."""
        f = os.path.join(self.dir, "dense.npz")
        if os.path.exists(f):
            z = np.load(f)
            return z["Xhat"], z["W"]
        dev, st, n = self.ip.dev, self.state, self.ip.pr.n
        return dev.xhat_solve(st["LD"], dev.eye_cols(0, n)), dev.chol_solve(st["LS"], dev.eye_cols(0, n))

    def pieces(self):
        """The eight N x N complex matrices the Schur matrix is made of, for X̂ and for W:
        vu = V H Uᴴ, vv = V H Vᴴ, uu = U H Uᴴ, uv = U H Vᴴ (V = U/chi - [I 0]). Returns (Xp, Wp) dicts."""
        pr = self.ip.pr
        U, V = pr.U, pr.V

        def proj(H):
            Yu, Yv = H @ pr.Uh, H @ pr.Vh
            return dict(vu=np.asarray(V @ Yu), vv=np.asarray(V @ Yv), uu=np.asarray(U @ Yu), uv=np.asarray(U @ Yv))

        Xh, W = self.dense()
        return proj(Xh), proj(W)


def pieces_to_M(Xp, Wp):
    """The 2N x 2N pixel block of M from the pieces (devops.py DevOps.schur); the t row and column are not formed."""
    N = Xp["vu"].shape[0]
    T1 = Xp["vu"] * np.conj(Wp["uv"]) + np.conj(Xp["uv"]) * Wp["vu"]
    T2 = Xp["vv"] * np.conj(Wp["uu"])
    T3 = Xp["uu"] * np.conj(Wp["vv"])
    M = np.empty((2 * N, 2 * N))
    M[:N, :N] = 0.25 * (T1.real + T2.real + T3.real)
    M[N:, N:] = 0.25 * (T2.real + T3.real - T1.real)
    M[:N, N:] = 0.25 * (T1.imag - T2.imag + T3.imag)
    M[N:, :N] = 0.25 * (T1.imag + T2.imag - T3.imag)
    return M


def load_system(size, it="final", mmap=True):
    """(M, rhs, dy, apply_M) of one saved Newton system. M is a read-only memory map unless mmap=False."""
    s = System(size, it, mmap=mmap)
    return s.M, s.rhs, s.dy, s.apply_M


def main():
    for size in ("0.5", "1", "1.5", "2"):
        try:
            its = iterations(size)
        except FileNotFoundError:
            continue
        print(tag(size), {k: v for k, v in its.items()})
    size = sys.argv[1] if len(sys.argv) > 1 else "0.5"
    s = System(size, "final")
    M, rhs, dy, apply_M = s.M, s.rhs, s.dy, s.apply_M
    rng = np.random.default_rng(0)
    v = rng.standard_normal(M.shape[0])
    print("it", s.it, "M", M.shape, "|M dy - rhs|/|rhs| =", np.linalg.norm(M @ dy - rhs) / np.linalg.norm(rhs))
    print("|apply_M(v) - M v|/|M v| =", np.linalg.norm(apply_M(v) - M @ v) / np.linalg.norm(M @ v))


if __name__ == "__main__":
    main()
