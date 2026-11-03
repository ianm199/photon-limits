"""Mirror-reduced solve of a transmission-floor mode-converter SDP (builder/modeconv_floor.py --phase).

The instance is invariant under the mirror about the waveguide axis: the pixel map sigma takes
G_design, b_design and the output norm to themselves, and the odd target mode only to its negative,
which purity does not see (research/modeconv/mirror_check.py: 1e-15 to 2e-14). A design that
converts mode 1 to mode 2 is not mirror-symmetric, but the relaxation is: its optimum can be taken
invariant, so X splits into an even block and an odd block of about n/2 each.

Reduction. Coordinates x = (u, v, alpha) map by T (u_i -> u_sigma(i), v_i -> v_sigma(i), alpha
fixed). The basis (e_k + e_Tk)/sqrt2, (e_k - e_Tk)/sqrt2 (e_k alone when Tk = k) makes invariant
matrices block-diagonal. Constraint i and its mirror partner are summed, with one multiplier mu:
y_i = y_sigma(i) = mu then gives sum_i y_i F_i = the reduced dual slack in the old basis, so every
reduced dual expands to a dual of the full problem with the same objective. The reduction drops
the cross blocks that the 1e-15 asymmetry of the data leaves; that only changes which y the solver
finds. The certificate is always checked on the full, unreduced SDPA file.

Usage: research/modeconv/mirror_solve.py --n 60 --d-size 1 --tau 0.1 --kind main|aux --out RUN
       [--eps 1e-9] [--x0 100] [--max-iter 250] [--time-limit S] [--corr-min 0] [--center 0.1] [--compare-full ITERS]
Writes RUN/y.npy (full length; for kind aux, padded with z_nu = 0 as a --trace-dual for the main
file), RUN/trace.jsonl and RUN/result.json.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "builder"))
sys.path.insert(0, os.path.join(ROOT, "ipm"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import block_ipm  # noqa: E402
import modeconv_floor as mf  # noqa: E402
import sdpa_ipm  # noqa: E402
from mirror_check import mirror_perm  # noqa: E402


def coordinate_mirror(d):
    p = d.p
    sig = mirror_perm(p.phys.design_idx, p.params["grid_dims"][0])
    assert np.all(sig >= 0) and np.all(sig[sig] == np.arange(len(sig))), "pixel set is not mirror-closed"
    npx = len(sig)
    T = np.concatenate([sig, npx + sig, [2 * npx]])
    return sig, T


def reduce(full, d, kind):
    """Even/odd blocks of a full sdpa_ipm.Problem built from modeconv_floor.arrays."""
    sig, T = coordinate_mirror(d)
    npx, nd, n = len(sig), d.nd, d.N
    # original 0-based constraint index -> mirror partner
    m_orig = full.m_full
    part = np.arange(m_orig)
    part[:nd] = T[:nd]
    part[nd:nd + npx] = nd + sig
    kept = full.keep - 1
    pos = np.full(m_orig, -1)
    pos[kept] = np.arange(len(kept))
    pk = pos[part[kept]]
    assert np.all(pk >= 0)
    rep = np.minimum(np.arange(len(kept)), pk)
    reps, orbit = np.unique(rep, return_inverse=True)
    m2 = len(reps)
    Sc = sp.csr_matrix((np.ones(len(kept)), (np.arange(len(kept)), orbit)), shape=(len(kept), m2))
    # basis
    ev, od = np.full(n, -1), np.full(n, -1)
    ne = no = 0
    Be_r, Be_c, Be_v, Bo_r, Bo_c, Bo_v = [], [], [], [], [], []
    h = 1 / np.sqrt(2)
    for c in range(n):
        if T[c] == c:
            ev[c] = ne
            Be_r += [c]; Be_c += [ne]; Be_v += [1.0]  # noqa: E702
            ne += 1
        elif c < T[c]:
            ev[c] = ev[T[c]] = ne
            od[c] = od[T[c]] = no
            Be_r += [c, T[c]]; Be_c += [ne, ne]; Be_v += [h, h]  # noqa: E702
            Bo_r += [c, T[c]]; Bo_c += [no, no]; Bo_v += [h, -h]  # noqa: E702
            ne += 1
            no += 1
    Be = sp.csr_matrix((Be_v, (Be_r, Be_c)), shape=(n, ne))
    Bo = sp.csr_matrix((Bo_v, (Bo_r, Bo_c)), shape=(n, no))
    # row terms, grouped by orbit then by row
    terms = {}
    for t in range(len(full.R)):
        o = orbit[full.R[t]]
        k = int(full.k[t])
        dct = terms.setdefault(o, {})
        dct[k] = dct.get(k, 0) + full.U[t]
    E = dict(R=[], k=[], U=[])
    O = dict(R=[], k=[], U=[])
    dropped = 0.0
    for o, dct in terms.items():
        done = set()
        for k, u in dct.items():
            if k in done:
                continue
            Tk = int(T[k])
            if Tk == k:
                ue, uo = Be.T @ u, Bo.T @ u
                E["R"].append(o); E["k"].append(ev[k]); E["U"].append(ue)  # noqa: E702
                dropped = max(dropped, np.abs(uo).max() / max(np.abs(ue).max(), 1e-300) if no else 0.0)
                done.add(k)
                continue
            a, b = (k, Tk) if k < Tk else (Tk, k)
            ua, ub = dct.get(a, 0), dct.get(b, 0)
            s, df = (ua + ub) * h, (ua - ub) * h
            se, so_, de, do = Be.T @ s, Bo.T @ s, Be.T @ df, Bo.T @ df
            E["R"].append(o); E["k"].append(ev[a]); E["U"].append(se)  # noqa: E702
            O["R"].append(o); O["k"].append(od[a]); O["U"].append(do)  # noqa: E702
            scale = max(np.abs(se).max(), np.abs(do).max(), 1e-300)
            dropped = max(dropped, max(np.abs(so_).max(), np.abs(de).max()) / scale)
            done.update((a, b))
    dense_e, dense_o = [], []
    for i, F in full.D:
        o = orbit[i]
        assert pk[i] == i, "dense constraints must be mirror-invariant"
        FBe, FBo = (Be.T @ (Be.T @ F).T).T, (Bo.T @ (Bo.T @ F).T).T
        dense_e.append((o, np.asarray(FBe)))
        dense_o.append((o, np.asarray(FBo)))
    F0e = np.asarray((Be.T @ (Be.T @ full.F0).T).T)
    F0o = np.asarray((Bo.T @ (Bo.T @ full.F0).T).T)
    blocks = [block_ipm.Block(ne, m2, E["R"], E["k"], E["U"], dense_e, F0e),
              block_ipm.Block(no, m2, O["R"], O["k"], O["U"], dense_o, F0o)]
    AL = full.AL @ Sc
    b = Sc.T @ full.b
    info = dict(n_even=ne, n_odd=no, m_reduced=m2, m_full=len(kept), terms_even=len(E["R"]), terms_odd=len(O["R"]),
                dropped_cross_rel=float(dropped))
    return blocks, b, AL, Sc, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--d-size", required=True)
    ap.add_argument("--tau", type=float, required=True)
    ap.add_argument("--b-scale", type=float)
    ap.add_argument("--cap", type=float)
    ap.add_argument("--kind", choices=["main", "aux"], default="main")
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=1e-9)
    ap.add_argument("--x0", type=float, default=100.0)
    ap.add_argument("--max-iter", type=int, default=250)
    ap.add_argument("--time-limit", type=float)
    ap.add_argument("--corr-min", type=float, default=0.0, help="block_ipm.solve corr_min")
    ap.add_argument("--center", type=float, default=0.1, help="block_ipm.solve center")
    ap.add_argument("--compare-full", type=int, default=0, help="also run the full solver this many iterations")
    a = ap.parse_args()
    a.phase = True
    t0 = time.time()
    d, d_size, b_scale, p_ref, K = mf.setup(a)
    m_, sizes, c, ent = mf.arrays(d, K, True, a.kind, cap=a.cap)
    fix = [m_] if a.kind == "main" else []
    eps = a.eps if a.kind == "main" else 0.0
    full = sdpa_ipm.Problem(m_, sizes, c, ent, fix_zero=fix, eps=0.0)
    blocks, b, AL, Sc, info = reduce(full, d, a.kind)
    pr = block_ipm.Problem(blocks, b, AL, full.f0, eps=eps)
    t_setup = time.time() - t0
    os.makedirs(a.out, exist_ok=True)

    def expand(mu):
        y = np.zeros(full.m_full)
        y[full.keep - 1] = Sc @ mu
        return np.concatenate([y, [0.0]]) if a.kind == "aux" else y

    with open(os.path.join(a.out, "trace.jsonl"), "w") as log:
        X, xl, mu, hist = block_ipm.solve(pr, max_iter=a.max_iter, x0=a.x0, s0=a.x0, log=log, time_limit=a.time_limit,
                                         corr_min=a.corr_min, center=a.center,
                                         on_iter=lambda it, mu: np.save(os.path.join(a.out, "y_last.npy"), expand(mu)))
    y = expand(mu)
    np.save(os.path.join(a.out, "y.npy"), y)
    res = dict(kind=a.kind, n=a.n, d_size=a.d_size, tau=a.tau, cap=a.cap, K=K, P_ref=p_ref, b_scale=b_scale, eps=eps,
               corr_min=a.corr_min, center=a.center, **info,
               setup_s=round(t_setup, 1), iters=len(hist), wall_s=round(time.time() - t0, 1), final=hist[-1],
               dual_raw=float(b @ mu), trace_X=float(sum(np.trace(x) for x in X)),
               y_sha256=hashlib.sha256(open(os.path.join(a.out, "y.npy"), "rb").read()).hexdigest())
    if a.compare_full:
        prf = sdpa_ipm.Problem(m_, sizes, c, ent, fix_zero=fix, eps=eps)
        _, _, yf, hf = sdpa_ipm.solve(prf, max_iter=a.compare_full, x0=a.x0, s0=a.x0)
        # pinf is left out: the reduced problem measures the residual of summed constraint pairs
        keys = ("pobj", "dobj", "dinf", "mu", "ap", "ad")
        worst = max(abs(hf[i][k] - hist[i][k]) / max(abs(hf[i][k]), 1e-300)
                    for i in range(min(len(hf), len(hist)) - 1) for k in keys if k in hf[i] and k in hist[i])
        res["compare_full"] = dict(iters=len(hf), worst_rel=worst, full_last=hf[-1], reduced_at_same=hist[len(hf) - 1])
    with open(os.path.join(a.out, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("final",)}))


if __name__ == "__main__":
    main()
