"""mf_cipm.py (PCG Newton solves on the exact Schur matrix, M v products counted) with a matrix-free HODLR preconditioner.

The HODLR is built from products M Omega only (hlib.peel) every COMBO_REFRESH-th Newton step and applied as a PCG
preconditioner on the exact M. Products are charged as batched M V vectors (mv_batch in the report, 0.09 build each on one
CPU thread); PCG iterations as M v (0.14). Use with --mf-prec hodlr. Environment:
  COMBO_SIZE     size tag of the instance in load.py (0.5, 1, 1.5, 2)
  COMBO_SCHED    "gap_threshold:tol,..." first entry whose threshold is <= the iteration's gap sets the tolerance (default 0.5:1e-4,1e-3:1e-6,0:1e-10)
  COMBO_REFRESH  rebuild every R-th step, reuse the factorization in between (default 1)
  COMBO_SCALE    jacobi (exact diag(M), not available matrix-free) or jpeel (diagonal from a tol 1e-2 peel, charged)
"""
import os, sys, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, LAB); sys.path.insert(0, os.path.join(LAB, "compress")); sys.path.insert(0, HERE)
import mf_solve, mf_cipm  # noqa: E402
import hodlr, hlib, step_test as T  # noqa: E402
import load  # noqa: E402


def parse_sched(s):
    out = []
    for part in s.split(","):
        thr, tol = part.split(":")
        out.append((float(thr), float(tol)))
    return sorted(out, reverse=True)


class HodlrMF(mf_solve.MatrixFree):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        self.size = os.environ.get("COMBO_SIZE", "1")
        s_ = os.environ.get("COMBO_SCHED", "0.5:1e-4,1e-3:1e-6,0:1e-10")
        self.auto = s_.startswith("auto")
        self.tol_cur = float(s_.split(":")[1]) if self.auto and ":" in s_ else 1e-4
        self.sched = [] if self.auto else parse_sched(s_)
        self.R = int(os.environ.get("COMBO_REFRESH", "1"))
        self.scale = os.environ.get("COMBO_SCALE", "jacobi")
        self.H = None
        self.nstep = 0
        self._geo = None

    def _tol(self, gap):
        if self.auto:
            # controller on the previous step's PCG counts: finer after a slow or capped step, coarser after a very fast one
            if self.log:
                sv = self.log[-1]["solves"]
                itn = max(s["iters"] for s in sv)
                if itn > 25 or any(not s["reached"] for s in sv):
                    self.tol_cur = max(self.tol_cur * 1e-2, 1e-12)
                elif itn <= 4:
                    self.tol_cur = min(self.tol_cur * 10, 1e-2)
            return self.tol_cur
        for thr, tol in self.sched:
            if gap >= thr:
                return tol
        return self.sched[-1][1]

    def _build(self, M, d, ip, LD, LS, info):
        self.nstep += 1
        m = M.shape[0]
        N = (m - 1) // 2
        if self._geo is None:
            xy = load.geometry(self.size)["xy"]
            assert len(xy) == N
            import tree
            perm, nodes = tree.build(xy, 16)
            self._geo = (nodes, np.concatenate([tree.con_perm(perm, N), [2 * N]]))
        nodes, cp = self._geo
        refresh = self.H is None or (self.nstep - 1) % self.R == 0
        if refresh:
            tol = self._tol(info["gap"])
            Mp = np.ascontiguousarray(M[np.ix_(cp, cp)])
            ds, prod0 = T.scale_from(Mp, self.scale, nodes, N)
            Ms = (Mp * ds[:, None]) * ds[None, :]
            root = hodlr.tree_from_pixels(nodes, N, 50)
            pi = hlib.peel(lambda X: Ms @ X, root, tol)
            shift, tries = hlib.factor_spd(root)
            prod = pi["products"] + prod0
            if shift is None:
                self.H = None
                dd = np.diag(M).copy()
                desc = f"hodlr tol={tol:g} FAILED (not SPD); jacobi fallback"
                return (lambda r: r / dd), desc, prod, 0
            self.H = (root, ds, tol, shift)
            self.Pinv = T.make_pinv(root, cp, ds)
            desc = f"hodlr tol={tol:g} shift={shift} top={pi['ranks'][0][0]} frac={pi['floats'] / m ** 2:.2f}"
            self._pinv = self.Pinv
            return self._pinv, desc, prod, 0
        root, ds, tol, shift = self.H
        return self._pinv, f"hodlr stale tol={tol:g} shift={shift}", 0, 0


_orig = mf_solve.MatrixFree.from_args.__func__


def from_args(cls, a):
    if a.mf_prec.startswith("hodlr"):
        return HodlrMF(a.mf_prec, mf_solve.parse_rule(a.mf_rule), a.mf_cap, a.mf_tag, a.mf_recycle)
    return _orig(cls, a)


mf_solve.MatrixFree.from_args = classmethod(from_args)

if __name__ == "__main__":
    mf_cipm.main()
