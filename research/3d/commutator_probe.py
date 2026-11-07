"""How fast does the electrostatic commutator term of the continuum complement decay with l?

  commutator_probe.py --cells 2000 --l 1 2 4 8 ... [--tau-knots ...] [--tau-scale 1 0.5 ...]
                      [--tau-smooth 8 4 ...] [--lam LAM.npy --b B [--tau-fit C0 ...]]

docs/derivation-2026-11-06-continuum-complement.md bounds the margin c on the omitted modes through
J_a = (H a - a H)/2 + a N H - H N a + H^2, H = [N, a], with a = sqrt(tau(r)) radial and N the
electrostatic (gradient) projection. Both preserve (l, m), so J_a splits into one radial operator
per l. Its crude tail bound decays like 1/l. This probe computes the per-l spectrum in a
piecewise-constant Galerkin basis on uniform radial cells, in L^2(dr) after f -> r f, where the
static kernel r s N_l(r, s) = (s/r)^l / r * u v^T / (2l + 1) (r > s) has closed-form cell integrals.
Exploration only: Galerkin compression is not an enclosure.

Comparison functions. Each run probes a set of tau variants, all piecewise linear on uniform knots:
the seed (or --tau-knots), tau_s = mean + s (tau - mean) for each --tau-scale s, the seed resampled
on K + 1 knots for each --tau-smooth K, and for each --tau-fit c0 the tau with the smallest
max r |tau'| whose pointwise margin (10) is at least c0 (needs --lam). With --lam, every variant
also reports its margin c0 from (10) at the zone endpoints, for 16 uniform radial zones, 4 bands
and diagonal weights, the layout of the 16.489803 certificate.

Checks: 0 <= eig(N_l) <= 1, and N - N^2 is rank one with eigenvalue l(l+1)/(2l+1)^2.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import time

import numpy as np

RUN_DIR = os.environ.get("RUN_DIR", ".")
T0 = time.time()
R = 0.3
K = 2 * math.pi
RHO0 = K**2 / (12 * math.pi)
# Comparison-function seed from the derivation, section 9: tau at r/R = j/16.
TAU = [0.01966, 0.01966, 0.01981, 0.02033, 0.02148, 0.02535, 0.02819, 0.03633, 0.04339, 0.05118,
       0.06021, 0.06236, 0.06308, 0.06709, 0.08776, 0.11379, 0.11960]


def emit(rec):
    line = json.dumps({"wall_s": round(time.time() - T0, 2), **rec})
    with open(os.path.join(RUN_DIR, "trace.jsonl"), "a") as f:
        f.write(line + "\n")
    print(line, flush=True)


def static_block(l, edges):
    """Galerkin matrix of N_l^N on orthonormal cell indicators in L^2(dr), components (Psi, Y)."""
    a, b = edges[:-1], edges[1:]
    h = b - a
    n = len(h)
    # c_out[i, j] = int_{cell i} int_{cell j} (s/r)^l / r ds dr for cell j entirely below cell i.
    with np.errstate(divide="ignore", invalid="ignore"):
        qa = np.where(b > 0, a / b, 0.0)
    # c = b_j (b_j/a_i)^l (1 - (a_i/b_i)^l) (1 - (a_j/b_j)^{l+1}) / (l (l + 1)), free of overflow.
    fj = b * (1 - qa ** (l + 1))
    C = np.zeros((n, n))
    for i in range(1, n):
        ratio = (b[:i] / a[i]) ** l                 # (b_j / a_i)^l <= 1
        C[i, :i] = fj[:i] * ratio * (1 - (a[i] / b[i]) ** l) / (l * (l + 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        cd = np.where(a > 0, ((b - a) - a * (1 - (a / b) ** l) / l) / (l + 1), b / (l + 1))
    nu = l * (l + 1)
    u = np.array([l, -math.sqrt(nu)])
    v = np.array([l + 1, math.sqrt(nu)])
    UV, VU = np.outer(u, v) / (2 * l + 1), np.outer(v, u) / (2 * l + 1)
    s = 1 / np.sqrt(h)
    Cn = C * np.outer(s, s)
    M = np.kron(Cn, UV) + np.kron(Cn.T, VU) + np.kron(np.diag(cd / h), UV + VU)
    M += np.kron(np.eye(n), np.diag([0.0, 1.0]))
    return 0.5 * (M + M.T)


def a_cells(edges, knots):
    """Cell averages of a = sqrt(tau), tau piecewise linear in the knots on [0, R]."""
    rk = np.linspace(0, R, len(knots))
    x = np.linspace(0, 1, 9)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        r = lo + (hi - lo) * x
        out.append(np.sqrt(np.interp(r, rk, knots)).mean())
    return np.array(out)


def tau_stats(knots):
    """A_a, M_a (section 3 formulas) and max r |tau'|, the slope that sets J_a at large l."""
    t = np.asarray(knots, dtype=float)
    rk = np.linspace(0, R, len(t))
    dt, dr = np.diff(t), np.diff(rk)
    ma = np.abs(dt) / (2 * dr * np.sqrt(np.minimum(t[:-1], t[1:])))
    return {"A_a": float(math.sqrt(t.max())), "M_a": float(ma.max()),
            "max_r_dtau": float((rk[1:] * np.abs(dt) / dr).max())}


class Margin:
    """Pointwise comparison margin (10) of a saved diagonal zone multiplier, zones (band, weight, radial)."""

    def __init__(self, path, chi, nb=4, nr=16):
        lam = np.load(path)
        Z = nb * 3 * nr
        assert lam.shape == (2 * Z,), (lam.shape, Z)
        inv = 1 / chi
        self.alpha, self.gamma = inv.real, -inv.imag
        self.beta = K * self.gamma / (2 * RHO0)
        # (band * weight, radial) -> per radial zone, the 12 scalar (lambda_1, lambda_2) pairs.
        self.l1 = lam[:Z].reshape(nb * 3, nr).T
        self.l2 = lam[Z:].reshape(nb * 3, nr).T
        self.nr = nr
        self.d = self.beta - self.alpha * self.l1 + self.gamma * self.l2

    def at(self, k, tau, b):
        """min over the zone's bands and components of the left side of (10) at this tau."""
        return float((self.d[k] - ((self.l1[k] + tau) ** 2 + (self.l2[k] - b) ** 2) / (4 * tau)).min())

    def c0(self, knots, b):
        """margin of tau at both endpoints of every radial zone; tau must be linear inside each zone."""
        t = np.interp(np.linspace(0, R, self.nr + 1), np.linspace(0, R, len(knots)), knots)
        vals = [(self.at(k, t[j], b), k, j) for k in range(self.nr) for j in (k, k + 1)]
        return min(vals)

    def interval(self, k, c0, b):
        """tau range where zone k meets (10) at margin c0: tau^2 - 4 E tau + A <= 0 per scalar."""
        E = self.d[k] - self.l1[k] / 2 - c0
        A = self.l1[k] ** 2 + (self.l2[k] - b) ** 2
        disc = 4 * E**2 - A
        if (E <= 0).any() or (disc < 0).any():
            return None
        sq = np.sqrt(disc)
        lo, hi = float((2 * E - sq).max()), float((2 * E + sq).min())
        return (lo, hi) if lo <= hi else None

    def knot_intervals(self, c0, b):
        """admissible tau at each of the nr + 1 zone edges (both adjacent zones), or None."""
        out = []
        for j in range(self.nr + 1):
            lo, hi = 0.0, math.inf
            for k in (j - 1, j):
                if 0 <= k < self.nr:
                    iv = self.interval(k, c0, b)
                    if iv is None:
                        return None
                    lo, hi = max(lo, iv[0]), min(hi, iv[1])
            if lo > hi:
                return None
            out.append((lo, hi))
        # Constant near the origin: tau_0 = tau_1.
        lo, hi = max(out[0][0], out[1][0]), min(out[0][1], out[1][1])
        if lo > hi:
            return None
        out[0] = out[1] = (lo, hi)
        return out

    def flattest(self, c0, b):
        """knots in the admissible intervals minimizing max_j r_{j+1} |tau_{j+1} - tau_j| / dr."""
        iv = self.knot_intervals(c0, b)
        if iv is None:
            return None
        dr = R / self.nr
        rr = dr * np.arange(1, self.nr + 1)

        def sweep(S):
            fw = [iv[0]]
            for j in range(self.nr):
                w = S * dr / rr[j]
                lo, hi = max(iv[j + 1][0], fw[-1][0] - w), min(iv[j + 1][1], fw[-1][1] + w)
                if lo > hi:
                    return None
                fw.append((lo, hi))
            t = [0.0] * (self.nr + 1)
            t[-1] = 0.5 * (fw[-1][0] + fw[-1][1])
            for j in range(self.nr - 1, -1, -1):
                w = S * dr / rr[j]
                t[j] = min(max(t[j + 1], fw[j][0], t[j + 1] - w), fw[j][1], t[j + 1] + w)
            t[0] = t[1]
            return t

        lo, hi = 0.0, 100.0
        if sweep(hi) is None:
            return None
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if sweep(mid) is not None else (mid, hi)
        return sweep(hi)

    def c0_max(self, b):
        """largest c0 for which some continuous piecewise-linear tau meets (10)."""
        lo, hi = -1.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if self.knot_intervals(mid, b) is not None else (lo, mid)
        return lo


def variants(a_, margin):
    seed = np.asarray(a_.tau_knots, dtype=float)
    out = [("seed", seed, a_.b)]
    for s in a_.tau_scale:
        out.append((f"scale{s:g}", seed.mean() + s * (seed - seed.mean()), a_.b))
    for k in a_.tau_smooth:
        out.append((f"smooth{k}", np.interp(np.linspace(0, R, k + 1), np.linspace(0, R, len(seed)), seed), a_.b))
    for c0 in a_.tau_fit:
        best = None
        for b in np.linspace(a_.b * (1 - a_.b_span), a_.b * (1 + a_.b_span), 41):
            t = margin.flattest(c0, b)
            if t is not None:
                sl = tau_stats(t)["max_r_dtau"]
                if best is None or sl < best[0]:
                    best = (sl, b, t)
        if best is None:
            emit({"case": "tau-fit-infeasible", "c0": c0})
            continue
        out.append((f"fit{c0:g}", np.asarray(best[2]), float(best[1])))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=2000)
    ap.add_argument("--l", type=int, nargs="*", default=[1, 2, 4, 8, 16, 32, 64, 128, 256])
    ap.add_argument("--tau-knots", type=float, nargs="*", default=TAU)
    ap.add_argument("--tau-scale", type=float, nargs="*", default=[],
                    help="variants mean(tau) + s (tau - mean(tau))")
    ap.add_argument("--tau-smooth", type=int, nargs="*", default=[],
                    help="variants resampling tau on K + 1 uniform knots (K divides 16 keeps zone alignment)")
    ap.add_argument("--tau-fit", type=float, nargs="*", default=[],
                    help="variants: flattest tau meeting (10) with margin c0, b searched over --b-span")
    ap.add_argument("--lam", default=None, help="saved multiplier (4 bands, diag weights, 16 radial zones)")
    ap.add_argument("--chi", type=complex, default=10 + 0.01j)
    ap.add_argument("--b", type=float, default=2.56249)
    ap.add_argument("--b-span", type=float, default=0.2)
    ap.add_argument("--base-cells", type=int, nargs="*", default=[],
                    help="also report lambda_min of J on the complement of this many base cells (for l <= --lmax)")
    ap.add_argument("--lmax", type=int, default=24)
    a_ = ap.parse_args()
    margin = Margin(a_.lam, complex(a_.chi)) if a_.lam else None
    if a_.tau_fit and margin is None:
        raise SystemExit("--tau-fit needs --lam")
    vs = variants(a_, margin)
    if margin is not None:
        emit({"case": "margin-setup", "lam": a_.lam, "beta": margin.beta, "alpha": margin.alpha,
              "gamma": margin.gamma, "c0_max_any_tau": {f"{b:g}": margin.c0_max(b)
                                                        for b in np.linspace(a_.b * 0.8, a_.b * 1.2, 9)}})
    edges = np.linspace(0, R, a_.cells + 1)
    acells = {}
    for name, knots, b in vs:
        acells[name] = a_cells(edges, knots)
        rec = {"case": "probe-tau", "tau": name, "b": b, "tau_knots": [round(float(x), 6) for x in knots],
               **tau_stats(knots)}
        if margin is not None:
            c0, k, j = margin.c0(knots, b)
            rec.update({"c0": c0, "c0_zone": k, "c0_knot": j})
        emit(rec)
    emit({"case": "probe-setup", "cells": a_.cells, "variants": [v[0] for v in vs]})
    for l in a_.l:
        t = time.perf_counter()
        N = static_block(l, edges)
        ev = np.linalg.eigvalsh(N)
        NN = N - N @ N
        evr = np.linalg.eigvalsh(0.5 * (NN + NN.T))
        evn = ev[(ev > 1e-3) & (ev < 1 - 1e-3)]
        emit({"case": "probe-l", "l": l, "n": len(N), "N_eig_min": float(ev[0]), "N_eig_max": float(ev[-1]),
              "NmN2_top": float(evr[-1]), "NmN2_second": float(evr[-2]),
              "NmN2_expected": l * (l + 1) / (2 * l + 1) ** 2,
              "N_interior_eigs": [round(float(x), 9) for x in evn[:6]], "seconds": round(time.perf_counter() - t, 1)})
        for name, _, _ in vs:
            t = time.perf_counter()
            A = np.kron(np.diag(acells[name]), np.eye(2))
            H = N @ A - A @ N
            J = 0.5 * (H @ A - A @ H) + A @ N @ H - H @ N @ A + H @ H
            J = 0.5 * (J + J.conj().T)
            ej = np.linalg.eigvalsh(J)
            P = A @ NN @ A
            ejp = np.linalg.eigvalsh(J + 0.5 * (P + P.T))
            extra = {}
            if l <= a_.lmax:
                for nb in a_.base_cells:
                    k = a_.cells // nb
                    assert k * nb == a_.cells, "cells must be a multiple of base cells"
                    Pb = np.kron(np.kron(np.eye(nb), np.full((k, k), 1.0 / k)), np.eye(2))
                    extra[f"J_min_complement_{nb}"] = float(np.linalg.eigvalsh(J + 10.0 * Pb)[0])
            emit({**extra, "case": "probe-lt", "l": l, "tau": name, "H_norm": float(np.linalg.norm(H, 2)),
                  "J_min": float(ej[0]), "J_max": float(ej[-1]), "J_plus_aNmN2a_min": float(ejp[0]),
                  "seconds": round(time.perf_counter() - t, 1)})


if __name__ == "__main__":
    main()
