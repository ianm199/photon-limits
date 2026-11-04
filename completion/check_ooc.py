"""CPU checks of ooc_cholesky.py with tiny tiles and tiny device budgets.

  completion/run.sh completion/check_ooc.py [--gpu] [--skip-saved]

1. Random SPD matrices, uniform and Schur-shaped tiles: factor against numpy.linalg.cholesky,
   solves (one and several right sides, device and hybrid modes, cached panels) against
   scipy cho_solve, and a matrix that is not positive definite.
2. Saved Schur matrices of the completion IPM (research/schur-lab/data/), early and final
   iterations at 0.5λ and 1λ.
3. The tiled Schur build (DevOps.schur_ooc) against the in-core build, for the plain 0.5λ
   instance and the two mirror blocks of the 21-cell symmetric instance: lower triangles
   and A(W) must agree bit for bit on the CPU, and to 1e-15 of their largest entry on the
   GPU, whose build is not bit-stable between repeats.
Each line is one check; the last line is a JSON summary with "ok".
"""

import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

import ooc_cholesky as oc

TOL_L = 1e-12          # factor, relative to max |L| (well conditioned) ...
TOL_BACK = 1e-14       # ... backward error ||L Lᵀ - M|| / ||M||, or 10x numpy's on the same matrix
results = []


def record(name, ok, **kw):
    kw = {k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in kw.items()}
    results.append(dict(name=name, ok=bool(ok), **kw))
    print(json.dumps(results[-1]), flush=True)


def check_matrix(name, M, bounds, backend, device_gb, chunk, tol_l=TOL_L, cache_gb=0.0, rhs=3, seed=0):
    m = M.shape[0]
    rng = np.random.default_rng(seed)
    t0 = time.time()
    Lref = np.linalg.cholesky(M)
    cf = sla.cho_factor(M, lower=True)
    nM = np.linalg.norm(M)
    back_ref = np.linalg.norm(Lref @ Lref.T - M) / nM
    bref = rng.standard_normal(m)
    xref = sla.cho_solve(cf, bref)
    res_ref = np.linalg.norm(M @ xref - bref) / (nM * np.linalg.norm(xref))
    # pass when within 10x of numpy's own backward error and residual on the same matrix
    tol_back, tol_res = max(TOL_BACK, 10 * back_ref), max(TOL_BACK, 10 * res_ref)
    for mode in ("device", "hybrid"):
        st = oc.TiledSPD.from_dense(M, bounds, backend=backend, device_gb=device_gb, cache_gb=cache_gb,
                                    chunk_rows=chunk, solve=mode)
        ok = st.factor()
        L = st.lower_dense()
        back = np.linalg.norm(L @ L.T - M) / nM
        lerr = np.abs(L - Lref).max() / np.abs(Lref).max()
        errs, res_ = [], []
        for k in (None, rhs):
            b = rng.standard_normal(m) if k is None else rng.standard_normal((m, k))
            for _rep in range(2):                     # the second solve uses the panels cached by the first
                x = st.solve(b)
                xr = sla.cho_solve(cf, b)
                errs.append(np.abs(x - xr).max() / np.abs(xr).max())
                res_.append(np.linalg.norm(M @ x - b) / (nM * np.linalg.norm(x)))
        cond_ok = lerr < tol_l
        good = ok and back < tol_back and cond_ok and max(res_) < tol_res
        record(f"{name} [{mode}]", good, m=m, tiles=len(bounds) - 1, superpanels=st.stats["superpanels"],
               widths=st.stats["widths"][:6], L_err=lerr, backward=back, backward_numpy=back_ref,
               solve_vs_scipy=max(errs), solve_residual=max(res_), residual_scipy=res_ref, cached_panels=len(st.cache), h2d_gb=round(st.stats["h2d_gb"], 6),
               s=round(time.time() - t0, 2))


def random_spd(m, cond, seed):
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.standard_normal((m, m)))
    ev = np.logspace(0, np.log10(cond), m)
    M = (Q * ev) @ Q.T
    return 0.5 * (M + M.T)


def check_random(backend):
    M = random_spd(1000, 1e4, 1)
    # one panel per super-panel up to the whole matrix in core
    for budget_cols, chunk in ((40, 50), (130, 7), (400, 1000), (1000, 1000)):
        gb = 8 * 1000 * budget_cols / 1e9
        check_matrix(f"random m=1000 tiles=37 budget={budget_cols} cols chunk={chunk}", M,
                     oc.uniform_bounds(1000, 37), backend, gb + 8 * 2 * (budget_cols + chunk) * 37 / 1e9, chunk,
                     cache_gb=8 * 1000 * 120 / 1e9)
    N = 400
    M = random_spd(2 * N + 1, 1e6, 2)
    check_matrix("random Schur-shaped m=801 block 48", M, oc.schur_bounds(N, 48), backend, 8 * 801 * 150 / 1e9, 64,
                 tol_l=1e-10, cache_gb=8 * 801 * 100 / 1e9)
    # not positive definite: the factorization reports it
    Mb = M.copy()
    Mb[700, 700] = -1.0
    st = oc.TiledSPD.from_dense(Mb, oc.schur_bounds(N, 48), backend=backend, device_gb=8 * 801 * 150 / 1e9,
                                chunk_rows=64)
    record("not positive definite is reported", st.factor() is False)


def check_saved(backend):
    for tag, its in (("L0p5", ("it0001", "it0056")), ("L1", ("it0001", "it0061"))):
        for it in its:
            f = os.path.join(ROOT, "research", "schur-lab", "data", tag, it, "M.npy")
            if not os.path.exists(f):
                record(f"saved {tag} {it}", False, missing=f)
                continue
            M = np.load(f)
            N = (M.shape[0] - 1) // 2
            b = 64 if tag == "L0p5" else 128
            cols = 3 * b
            gb = 8 * M.shape[0] * cols / 1e9 + 8 * 2 * (cols + 256) * b / 1e9
            cond = float(np.linalg.cond(M)) if M.shape[0] <= 1000 else None
            # Factor agreement is cond-limited late in the run; the backward error is the test.
            check_matrix(f"saved {tag} {it} block {b}", M, oc.schur_bounds(N, b), backend, gb, 256,
                         tol_l=1e-6 if it != "it0001" else 1e-12, cache_gb=8 * M.shape[0] * 2 * b / 1e9)
            if cond is not None:
                results[-1]["cond"] = cond


def factors(pr, sym, rng):
    """A random S on its pattern (positive definite) and a random X on E', as check_ops.py builds them."""
    n = pr.n
    y = rng.standard_normal(pr.m) * 0.1
    S = (pr.At(y) - pr.C).toarray()
    S = S + (1 - np.linalg.eigvalsh(S)[0]) * np.eye(n)
    LS = sym.cholesky(sym.from_sparse(sp.csr_matrix(S * (np.abs(S) > 0))))
    Z = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    LD = sym.inverse_factor(sym.from_sparse(sp.csr_matrix(Z @ Z.conj().T / n + np.eye(n))))
    return LD, LS


def check_build(backend):
    import field as F
    from chordal import Supernodal
    from cipm import CompletionIPM, field_pattern
    from mirror import Mirror

    rng = np.random.default_rng(5)
    for inst, b in (("field-L0p5-imchi2", 48), ("field-sym-L21-imchi2", 40)):
        meta, U, r = F.load(os.path.join(ROOT, "instances", "field", inst + ".json"))
        probs = Mirror(meta, U, r, 1e-10).blocks if meta["L_cells"] % 2 else [F.FieldProblem(meta, U, r, 1e-10)]
        syms = [Supernodal(field_pattern(p_), relax=None) for p_ in probs]
        ipms = [CompletionIPM(p_, sy, block=b, device=backend) for p_, sy in zip(probs, syms)]
        devs = [ip_.dev for ip_ in ipms]
        fs = [factors(p_, sy, rng) for p_, sy in zip(probs, syms)]
        fs = [(d.upload_inv(ld), d.upload_chol(ls)) for d, (ld, ls) in zip(devs, fs)]
        AW = devs[0].schur(*fs[0])
        for d, f in zip(devs[1:], fs[1:]):
            AW = AW + d.schur(*f, into=devs[0])
        M = devs[0].M if backend == "cpu" else devs[0].M.get()
        N = probs[0].N
        st = oc.TiledSPD(oc.schur_bounds(N, b), backend=backend, device_gb=8 * (2 * N + 1) * 3 * b / 1e9 + 1e-3,
                         chunk_rows=100)
        AWo = devs[0].schur_ooc(st, *fs[0], peers=[(d, *f) for d, f in zip(devs[1:], fs[1:])])
        Lo = st.lower_dense()
        if backend == "cpu":
            same = np.array_equal(np.tril(M), Lo) and np.array_equal(AW, AWo)
        else:
            # The GPU build differs from itself between repeats by about 1e-17 of max |M|.
            same = (np.abs(np.tril(M) - Lo).max() <= 1e-15 * np.abs(M).max()
                    and np.abs(AW - AWo).max() <= 1e-15 * np.abs(AW).max())
        record(f"tiled Schur build = in-core build, {inst} ({len(probs)} block{'s' * (len(probs) > 1)})", same,
               m=2 * N + 1, max_diff=float(np.abs(np.tril(M) - Lo).max()), rel_diff=float(np.abs(np.tril(M) - Lo).max() / np.abs(M).max()),
               aw_diff=float(np.abs(AW - AWo).max()))
        ok = st.factor()
        x = st.solve(AW)
        cf = sla.cho_factor(M, lower=True)
        xr = sla.cho_solve(cf, AW)
        record(f"tiled factor and solve of that M, {inst}", ok and np.abs(x - xr).max() / np.abs(xr).max() < 1e-9,
               solve_vs_scipy=float(np.abs(x - xr).max() / np.abs(xr).max()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", action="store_true", help="the same checks on the CuPy backend")
    ap.add_argument("--skip-saved", action="store_true")
    a = ap.parse_args()
    backend = "gpu" if a.gpu else "cpu"
    t0 = time.time()
    check_random(backend)
    if not a.skip_saved:
        check_saved(backend)
    check_build(backend)
    print(json.dumps(dict(ok=all(r["ok"] for r in results), checks=len(results),
                          failed=[r["name"] for r in results if not r["ok"]], s=round(time.time() - t0, 1))))


if __name__ == "__main__":
    main()
