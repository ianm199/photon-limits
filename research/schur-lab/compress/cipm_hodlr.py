"""The completion IPM of research/schur-lab/cipm_trace.py with the Schur solve replaced by a HODLR solve.

The dense M is still built (this is a test of whether Newton steps tolerate a compressed solve, not of how to build the
compression without M). Environment:
  HODLR_TOL     truncation tolerance (default 1e-6)
  HODLR_MODE    rel (per block, relative to its largest singular value) or abs (relative to the 1-norm of the scaled M)
  HODLR_SCALE   jacobi (default) or none: symmetric diagonal scaling before compressing
  HODLR_REFINE  n > 0: n steps of stationary refinement against the exact M inside every solve; n < 0: PCG on the exact M
                with the HODLR solve as preconditioner, at most -n steps to 1e-8 (default 0)
  HODLR_GEOM    geometry.npz with the pixel coordinates (default data/L1/geometry.npz)
  HODLR_LOG     path of a jsonl written with one record per factorization and per solve
Everything else is cipm_trace.py's command line (use --no-capture).
"""
import json, os, sys, time
import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
import cipm_trace  # noqa: E402
import hodlr, tree  # noqa: E402

TOL = float(os.environ.get("HODLR_TOL", "1e-6"))
MODE = os.environ.get("HODLR_MODE", "rel")
SCALE = os.environ.get("HODLR_SCALE", "jacobi")
NREF = int(os.environ.get("HODLR_REFINE", "0"))
GEOM = os.environ.get("HODLR_GEOM", os.path.join(HERE, "..", "data", "L1", "geometry.npz"))
LOG = os.environ.get("HODLR_LOG")
LEAF = 50

DevOps = cipm_trace.DevOps
_geo = {}


def log(rec):
    if LOG:
        with open(LOG, "a") as f:
            f.write(json.dumps(rec) + "\n")


def factor_schur(self):
    M = np.asarray(self.M)
    n = M.shape[0]
    N = (n - 1) // 2
    if "perm" not in _geo:
        xy = np.load(GEOM)["xy"]
        assert len(xy) == N, (len(xy), N)
        perm, nodes = tree.build(xy, 16)
        _geo.update(perm=perm, nodes=nodes, cp=np.concatenate([tree.con_perm(perm, N), [2 * N]]))
    cp = _geo["cp"]
    Mp = M[np.ix_(cp, cp)]
    d = 1.0 / np.sqrt(np.abs(np.diag(Mp))) if SCALE == "jacobi" else np.ones(n)
    Ms = (Mp * d[:, None]) * d[None, :]
    root = hodlr.tree_from_pixels(_geo["nodes"], N, LEAF)
    t0 = time.process_time()
    st = hodlr.build(Ms, root, TOL, MODE, norm=float(np.linalg.norm(Ms, 1)))
    t1 = time.process_time()
    ok = True
    try:
        hodlr.factor(root)
    except Exception as e:                       # singular capacitance matrix
        ok = False
        log(dict(event="factor_failed", err=str(e)))
    t2 = time.process_time()
    self._h = dict(root=root, d=d, cp=cp, ok=ok, M=M, Mc=None)
    if not ok:
        self._h["Mc"] = sla.cho_factor(M, lower=True, check_finite=False)
    log(dict(event="factor", n=n, frac=st["floats"] / n ** 2, ranks={int(k): int(max(v)) for k, v in st["ranks"].items()},
             t_build=t1 - t0, t_factor=t2 - t1, ok=ok))
    self.Mc = True
    return 0.0


def hsolve(h, r):
    if not h["ok"]:
        return sla.cho_solve(h["Mc"], r, check_finite=False)
    cp, d = h["cp"], h["d"]
    b = r[cp] * d
    x = hodlr.solve(h["root"], b.reshape(-1, 1)).ravel() * d
    out = np.empty_like(x)
    out[cp] = x
    return out


def msolve(self, r):
    h = self._h
    r = np.asarray(r, dtype=float)
    nr = np.linalg.norm(r)
    if NREF < 0:                                  # PCG on the exact M, at most -NREF steps, HODLR solve as preconditioner
        x, _ = hodlr.pcg(lambda v: h["M"] @ v, lambda v: hsolve(h, v), r, 1e-8, -NREF)
    else:
        x = hsolve(h, r)
        for _ in range(NREF):
            x = x + hsolve(h, r - h["M"] @ x)
    res = float(np.linalg.norm(h["M"] @ x - r) / nr) if nr else 0.0
    log(dict(event="solve", resid=res, xnorm=float(np.linalg.norm(x))))
    return x


DevOps.factor_schur = factor_schur
DevOps.msolve = msolve

if __name__ == "__main__":
    cipm_trace.main()
