"""GCD variants for gcd/calib_run.py. Each variant patches the dolphindes QCQP or GCD module in
place. A variant that only changes how the same numbers are computed must reproduce stock GCD's
trajectory; one that changes the search must still certify.

Variants:
  diagA   A(lambda) = A0 + Sym(A1 diag(d) A2) with d = Pdata lambda, assembled once per call and
          A_k v from the projector diagonals. Memory O(k n) instead of the k stored A_k plus the
          (nnz x k) assembly map; the same math as stock.
  newt    damped Newton inner solve with full first steps (see _newt).
  tiles   GCD with the max-violation direction split over spatial tiles (see _tiles).
  aref    adaptive spatial refinement of block constraints in place of GCD (see _aref).
"""
import numpy as np, scipy.sparse as sp


def _diagA(Q, gcd, trace, mask=None):
    A1, A2 = sp.csc_array(Q.A1), sp.csc_array(Q.A2)
    A1h, A2h = sp.csc_array(A1.conj().T), sp.csc_array(A2.conj().T)
    assert Q.Proj.is_diagonal() and Q.n_gen_constr == 0
    cls = type(Q)

    def total_A(self, lags):
        d = self.Proj.get_Pdata_column_stack() @ lags[: self.n_proj_constr]
        M = A1 @ sp.diags_array(d) @ A2
        return sp.csc_array(self.A0 + 0.5 * (M + M.conj().T))

    def allA_at_v(self, v):
        P = self.Proj.get_Pdata_column_stack()
        a = (A2 @ v)[:, None] * P
        b = (A1h @ v)[:, None] * P.conj()
        return 0.5 * (A1 @ a + A2h @ b)

    def precompute(self):
        self._invalidate_factor_cache()
        self.precomputed_As = _Lazy(self)
        k = self.n_proj_constr
        self.Fs = np.zeros((self.A2.shape[1], k), dtype=complex)
        if k > 0:
            self.Fs[:, :k] = self.A2.conj().T @ self.Proj.allP_at_v(self.s1, dagger=True)
        self._initialize_Acho()

    class _Null:
        """Absorbs the in-place arithmetic merge_lead_constraints applies to precomputed_As."""
        def __imul__(self, o): return self
        __iadd__ = __itruediv__ = __imul__
        def __mul__(self, o): return self
        __rmul__ = __mul__

    class _Lazy(list):
        """Stands in for precomputed_As: length k, no stored matrices, edits ignored."""
        def __init__(self, q): super().__init__(); self.q = q
        def __len__(self): return self.q.n_proj_constr
        def __getitem__(self, i): return _Null()
        def __setitem__(self, i, v): pass
        def __delitem__(self, i): pass
        def insert(self, i, v): pass
        def __bool__(self): return True

    cls._get_total_A = total_A
    cls._allA_at_v = allA_at_v
    cls.compute_precomputed_values = precompute
    # merge_lead_constraints edits precomputed_As in place; A(lambda) is rebuilt from the
    # projectors, which merge updates, so those edits can be dropped.
    precompute(Q)
    trace(phase="variant", name="diagA")


VARIANTS = {"diagA": _diagA}


def _pixel_violation(Q):
    """Per-pixel constraint residual at x*: (2 s1 - A1^H x*)_j conj(A2 x*)_j, the gradient of the dual
    with respect to a multiplier on pixel j alone (Re part for P_j, Im part for -i P_j)."""
    x = Q.current_xstar
    return (2 * Q.s1 - Q.A1.conj().T @ x) * (Q.A2 @ x).conj()


def _aref(Q, gcd, trace, mask=None):
    """Adaptive spatial refinement in place of GCD. Constraints are the pairs (P_b, -i P_b) of a set of
    disjoint rectangular blocks b, starting from the whole design. After each dual solve, every block
    with more than one pixel is scored by |sum of the pixel residual over its first half| (split along
    its longer side; the block sum itself is ~0 at a solved dual), and the top-scoring blocks are split
    until the constraint count grows by AREF_GROW (default 1.5) or reaches --max-c. Children inherit the
    parent multipliers, so the dual value is unchanged by a split. No merging; k only grows."""
    import os
    from dolphindes.util import Projectors
    grow = float(os.environ.get("AREF_GROW", "1.5"))
    coords = np.argwhere(mask)  # C order, the design-pixel order of the QCQP
    n = len(coords)
    Pstruct = Q.Proj.Pstruct

    def proj(ix, phase):
        v = np.zeros(n, complex); v[ix] = phase
        return sp.diags_array(v, format="csc")

    def run(gcd_params):
        opt = gcd.OptimizationHyperparameters(opttol=1e-2, gradConverge=False, min_inner_iter=5, max_restart=1,
                                              penalty_ratio=1e-2, penalty_reduction=0.1, break_iter_period=20)
        kmax = gcd_params.max_proj_cstrt_num
        blocks = [np.arange(n)]
        lagsb = None  # per block (a, b) multipliers on (P_b, -i P_b)

        def install(lagsb_):
            Q.Proj = Projectors([proj(b, ph) for b in blocks for ph in (1.0, -1j)], Pstruct)
            Q.n_proj_constr = 2 * len(blocks)
            Q.compute_precomputed_values()
            Q.current_lags = None if lagsb_ is None else np.asarray(lagsb_, float).ravel()

        install(None)
        Q.current_lags = Q.find_feasible_lags()
        it = 0; prev = np.inf
        while True:
            it += 1
            Q.solve_current_dual_problem("newton", init_lags=Q.current_lags, opt_params=opt)
            gcd.print(f"At GCD iteration #{it}, best dual bound found is {Q.current_dual}.")
            k = 2 * len(blocks)
            if k >= kmax or it > gcd_params.max_gcd_iter_num:
                break
            if it % gcd_params.gcd_iter_period == 0:
                if prev - Q.current_dual < gcd_params.gcd_tol * abs(prev):
                    break
                prev = Q.current_dual
            v = _pixel_violation(Q)
            lagsb = Q.current_lags.reshape(-1, 2)
            halves, scores = [], []
            for b in blocks:
                if len(b) < 2:
                    halves.append(None); scores.append(-1.0); continue
                c = coords[b]; ext = c.max(0) - c.min(0)
                ax = int(np.argmax(ext)); order = np.argsort(c[:, ax], kind="stable")
                h1, h2 = b[order[: len(b) // 2]], b[order[len(b) // 2:]]
                halves.append((h1, h2)); scores.append(abs(v[h1].sum()))
            nsplit = max(1, min(int(np.ceil((grow - 1) * len(blocks))), (kmax - k) // 2))
            pick = set(np.argsort(scores)[::-1][:nsplit].tolist())
            nb, nl = [], []
            for i, b in enumerate(blocks):
                if i in pick and halves[i] is not None:
                    nb += list(halves[i]); nl += [lagsb[i], lagsb[i]]
                else:
                    nb.append(b); nl.append(lagsb[i])
            blocks[:] = nb
            install(nl)
            trace(phase="aref_split", it=it, blocks=len(blocks), k=2 * len(blocks), top_score=float(max(scores)))
    Q.run_gcd = run
    trace(phase="variant", name="aref")


VARIANTS["aref"] = _aref





def _newt(Q, gcd, trace, mask=None):
    """Damped Newton in place of dolphindes' alternating Newton / gradient inner solve. Each step takes
    the full Newton step d = -H^-1 g first and halves it until A(lambda) factorizes and the Armijo
    condition holds; stock normalizes d to unit length and searches with 0.7x backtracking, which costs
    several factorizations per step. A step cut short by the PSD wall adds dolphindes' boundary
    penalty vector, as stock does. Stops when the Newton decrement g^T H^-1 g / 2 falls below
    NEWT_TOL (default 1e-4) times |f|, or after NEWT_MAXIT (default 20) steps. Returns the penalized
    value as stock does; the multipliers are what gets certified."""
    import os
    from dolphindes.cvxopt import optimization
    tol = float(os.environ.get("NEWT_TOL", "1e-4")); maxit = int(os.environ.get("NEWT_MAXIT", "20"))

    def run(self, x0):
        x = np.asarray(x0, dtype=np.float64).copy()
        pen = []
        f = g = H = None
        for _ in range(maxit):
            f, g, H, _a = self.optfunc(x, get_grad=True, get_hess=True, penalty_vectors=pen)
            try:
                d = np.linalg.solve(H, -g)
                if not np.isfinite(d).all() or g @ d >= 0:
                    raise np.linalg.LinAlgError
            except np.linalg.LinAlgError:
                d = -g * (np.linalg.norm(x) / max(np.linalg.norm(g), 1e-300)) * 1e-2
            dec = -(g @ d) / 2
            if dec < tol * abs(f):
                break
            a = 1.0
            while not self.feasible_func(x + a * d):
                a *= 0.5
                if a < 1e-12:
                    break
            wall = a < 1.0
            ft = self.optfunc(x + a * d, get_grad=False, get_hess=False, penalty_vectors=pen)[0]
            while ft > f + 1e-4 * a * (g @ d) and a > 1e-12:
                a *= 0.5
                ft = self.optfunc(x + a * d, get_grad=False, get_hess=False, penalty_vectors=pen)[0]
            if a <= 1e-12:
                break
            if wall:
                v, _ = self.penalty_vector_func(x + a * d)
                pv = self.optfunc(x, get_grad=False, get_hess=False, penalty_vectors=[v])[0]
                pen.append(np.sqrt(self.opt_params.penalty_ratio * abs(f / pv)) * v)
            x = x + a * d
        f, g, H, _a = self.optfunc(x, get_grad=True, get_hess=False, penalty_vectors=pen)
        self.opt_x, self.opt_fx, self.xgrad = x, f, g
        return x, f, g, None

    optimization.Alt_Newton_GD.run = run
    trace(phase="variant", name="newt", tol=tol, maxit=maxit)


VARIANTS["newt"] = _newt

def _tiles(Q, gcd, trace, mask=None):
    """GCD whose max-violation direction is split over a TILES x TILES grid of the design (TILES env,
    default 2): each iteration adds one constraint per tile (the pixel residual restricted to that
    tile) plus the min-eigenvalue direction, so a dual step can scale the residual region by region.
    The loop is dolphindes' run_gcd (gcd.py at 759ef85, MIT License, Copyright (c) 2025 DolphinDes
    contributors) with that one change; orthonormalization and merging are dolphindes'."""
    import os
    import scipy.linalg as la
    T = int(os.environ.get("TILES", "2"))
    c = np.argwhere(mask)
    lo, hi = c.min(0), c.max(0) + 1
    tid = (((c[:, 0] - lo[0]) * T) // (hi[0] - lo[0])) * T + ((c[:, 1] - lo[1]) * T) // (hi[1] - lo[1])

    def run(gcd_params):
        opt = gcd.OptimizationHyperparameters(opttol=1e-2, gradConverge=False, min_inner_iter=5, max_restart=1,
                                              penalty_ratio=1e-2, penalty_reduction=0.1, break_iter_period=20)
        Q.current_lags = Q.find_feasible_lags()
        gcd._orthonormalize_hs(Q)
        it = 0; prev = np.inf
        while True:
            it += 1
            Q.solve_current_dual_problem(gcd_params.method, init_lags=Q.current_lags, opt_params=opt)
            gcd.print(f"At GCD iteration #{it}, best dual bound found is {Q.current_dual}.")
            if it > gcd_params.max_gcd_iter_num:
                break
            if it % gcd_params.gcd_iter_period == 0:
                if prev - Q.current_dual < gcd_params.gcd_tol * abs(prev):
                    break
                prev = Q.current_dual
            r, cc = Q.Proj.Pstruct.nonzero()
            x = Q.current_xstar
            viol = (2 * Q.s1 - (Q.A1.conj().T @ x))[r] * (Q.A2 @ x).conj()[cc]
            new = []
            for t in range(T * T):
                v = np.where(tid == t, viol, 0)
                if la.norm(v) >= 1e-14:
                    new.append(v)
            w, _ = Q._get_PSD_penalty(Q.current_lags)
            e = (Q.A1.conj().T @ w)[r] * (Q.A2 @ w).conj()[cc]
            if la.norm(e) >= 1e-14:
                new.append(e / la.norm(e))
            Q.add_constraints(new, orthonormalize=True, metric="hilbert_schmidt")
            if len(Q.Proj) > gcd_params.max_proj_cstrt_num:
                Q.merge_lead_constraints(merged_num=len(Q.Proj) - gcd_params.max_proj_cstrt_num + 1, metric="hilbert_schmidt")
    Q.run_gcd = run
    trace(phase="variant", name="tiles", tiles=T)


VARIANTS["tiles"] = _tiles


def apply(names, Q, gcd, trace, mask):
    for nm in names:
        VARIANTS[nm](Q, gcd, trace, mask=mask)
