"""Pointwise high-frequency test of zone multipliers: a necessary condition for continuum feasibility.

  zone_symbol.py --lam LAM.npy --bands 4 --nr 16 [--band-edges-deg ...] [--backoff t ...]

At high spatial frequency q the operator U = chi^-1 I - G acts on a polarization localized inside one
zone as the symbol chi^-1 I + q q^T. The zone dual matrix then acts as

  S(q) = beta I - Herm[L1 (chi^-1 I + q q^T)] - Asym[L2 (chi^-1 I + q q^T)],

with L1, L2 the zone's 3x3 weights in the local (r, theta, phi) frame. A negative eigenvalue of S(q)
for any zone and unit q means the multipliers are infeasible for the continuum problem, whatever the
finite basis shows. Sampled q cannot prove S(q) >= 0, so a pass is evidence only. The anchor backoff
(l2 += t / gamma on the diagonal weights) adds exactly t I to every S(q).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(HERE)  # after the stdlib: research/3d/select.py would shadow select
import sphere_zones as sz  # noqa: E402


def directions(n):
    """n quasi-uniform unit vectors (Fibonacci sphere)."""
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    ph = math.pi * (1 + 5**0.5) * i
    s = np.sqrt(1 - z * z)
    return np.stack([s * np.cos(ph), s * np.sin(ph), z], axis=1)


def herm(X):
    return (X + X.conj().swapaxes(-1, -2)) / 2


def asym(X):
    return (X - X.conj().swapaxes(-1, -2)) / 2j


def symbol_min(L1, L2, beta, chi, q):
    """min over q of lambda_min S(q), and the minimizing q."""
    M = np.eye(3) / chi + np.einsum("ni,nj->nij", q, q)
    S = beta * np.eye(3) - herm(L1 @ M) - asym(L2 @ M)
    ev = np.linalg.eigvalsh(S)[:, 0]
    k = int(np.argmin(ev))
    return float(ev[k]), q[k]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lam", required=True)
    ap.add_argument("--bands", type=int, default=4)
    ap.add_argument("--band-edges-deg", type=float, nargs="*", default=None)
    ap.add_argument("--nr", type=int, default=16)
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--weights", default="diag", choices=["diag"])
    ap.add_argument("--samples", type=int, default=20000)
    ap.add_argument("--backoff", type=float, nargs="*", default=[0.0])
    a = ap.parse_args()
    lam = np.load(a.lam)
    nb = len(a.band_edges_deg) - 1 if a.band_edges_deg else a.bands
    ws = sz.weight_tensors(a.weights)
    nw = len(ws)
    Z = nb * nw * a.nr
    assert lam.shape == (2 * Z,), (lam.shape, Z)
    chi = complex(a.chi)
    gm = chi.imag / abs(chi) ** 2
    beta = sz.K * gm / (2 * sz.RHO0)
    l1 = lam[:Z].reshape(nb, nw, a.nr)
    l2 = lam[Z:].reshape(nb, nw, a.nr)
    q = directions(a.samples)
    worst = []
    for b in range(nb):
        for k in range(a.nr):
            L1 = sum(l1[b, w, k] * ws[w] for w in range(nw))
            L2 = sum(l2[b, w, k] * ws[w] for w in range(nw))
            ev, qk = symbol_min(L1, L2, beta, chi, q)
            worst.append((ev, b, k, qk, float(np.abs(L1).max()), float(np.abs(L2).max())))
    worst.sort(key=lambda t: t[0])
    ev, b, k, qk, n1, n2 = worst[0]
    neg = sum(1 for t in worst if t[0] < 0)
    print(json.dumps({"case": "zone-symbol", "lam": a.lam, "bands": nb, "nr": a.nr, "beta": beta,
                      "min_symbol": ev, "zone_band": b, "zone_radial": k, "q_local": [round(x, 4) for x in qk],
                      "zones_negative": neg, "zones": len(worst), "max_abs_L1": max(t[4] for t in worst),
                      "max_abs_L2": max(t[5] for t in worst),
                      "backoff_needed_abs": max(0.0, -ev),
                      "per_backoff": {str(t): ev + t for t in a.backoff},
                      "five_worst": [[round(t[0], 6), t[1], t[2]] for t in worst[:5]]}))


if __name__ == "__main__":
    main()
