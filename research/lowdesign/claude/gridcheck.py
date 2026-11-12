"""Score a binary mask on a grid k times finer, with every pixel split into k x k cells.

The physical instance is the same (builder/ldos.refined). A finer grid moves the resonance in
frequency, so the mask is scored at its own resonance: the modes near f = 1 are located by
shift-invert on the standard-form operator (K - sigma B)^-1 B, and eta(f) is maximized near
each one. Reported per mask: eta at f = 1, and the frequency, height and Q of the best peak.

Usage: python3 gridcheck.py DESIGNS.jsonl --refine 3 --out DIR [--window 6e-3] [--modes 12]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "builder"))
import ldos  # noqa: E402


class Fine:
    def __init__(self, L_cells, k):
        g = ldos.refined(ldos.LdosGeometry(L_cells=L_cells), k)
        p, mg, dc, Lc = g.pml_cells, g.margin_cells, g.d_cells, g.L_cells
        x0, y0 = p + mg + dc, p + mg
        self.g, self.nx, self.ny = g, x0 + Lc + mg + p, p + mg + Lc + mg + p
        self.n = self.nx * self.ny
        self.s = (x0 - dc) * self.ny + y0 + Lc // 2 + g.src_row_offset
        self.idx = np.array([(x0 + i) * self.ny + y0 + j for i in range(Lc) for j in range(Lc)])
        self.es = np.zeros(self.n, complex)
        self.es[self.s] = 1.0
        self.solves = 0

    def M(self, f):
        return ldos.vacuum_operator(self.nx, self.ny, self.g.h, self.g.pml_cells, omega=ldos.OMEGA * f)

    def eta(self, chi, rho, f):
        M = self.M(f)
        d = np.zeros(self.n, complex)
        d[self.idx] = (ldos.OMEGA * f) ** 2 * chi * rho
        x = spla.splu((M - sp.diags(d)).tocsc()).solve(self.es)[self.s].imag
        x0 = spla.splu(M.tocsc()).solve(self.es)[self.s].imag
        self.solves += 1
        return x / x0

    def modes(self, chi, rho, f0, k):
        """(frequency, Q) of the resonances nearest f0, PML frozen at f0."""
        w0 = ldos.OMEGA * f0
        K = (self.M(f0) + w0**2 * sp.identity(self.n)).tocsc()
        b = np.ones(self.n, complex)
        b[self.idx] += chi * rho
        lu = spla.splu((K - w0**2 * sp.diags(b)).tocsc())
        op = spla.LinearOperator((self.n, self.n), matvec=lambda v: lu.solve(b * v), dtype=complex)
        mu = spla.eigs(op, k=k, which="LM", return_eigenvectors=False)
        w = np.sqrt(w0**2 + 1.0 / mu)
        return sorted(((float(v.real / ldos.OMEGA), float(abs(v.real / (2 * v.imag)))) for v in w), key=lambda t: abs(t[0] - f0))


def peak_near(fine, chi, rho, f, q):
    """Maximize eta(f) within three linewidths of a located mode."""
    hw = 3 * f / (2 * q)
    a, b = f - hw, f + hw
    gr = (5**0.5 - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    ec, ed = fine.eta(chi, rho, c), fine.eta(chi, rho, d)
    while b - a > f / (200 * q):
        if ec > ed:
            b, d, ed = d, c, ec
            c = b - gr * (b - a)
            ec = fine.eta(chi, rho, c)
        else:
            a, c, ec = c, d, ed
            d = a + gr * (b - a)
            ed = fine.eta(chi, rho, d)
    fp = (a + b) / 2
    return fp, fine.eta(chi, rho, fp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("designs")
    ap.add_argument("--refine", type=int, default=3)
    ap.add_argument("--window", type=float, default=6e-3)
    ap.add_argument("--modes", type=int, default=12)
    ap.add_argument("--min-q", type=float, default=500)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    json.dump(dict(vars(a), predicted_s=1200), open(os.path.join(a.out, "config.json"), "w"))
    r = [json.loads(s) for s in open(a.designs) if s.strip()][-1]
    L, chi = r["L_cells"], complex(5.0, r["imchi"])
    base = (np.frombuffer(r["mask"].encode(), dtype="S1") == b"1").reshape(L, L).astype(float)
    t0 = time.time()
    for k in (1, a.refine):
        fine = Fine(L, k)
        rho = np.kron(base, np.ones((k, k))).ravel()
        e1 = float(fine.eta(chi, rho, 1.0))
        ms = [(f, q) for f, q in fine.modes(chi, rho, 1.0, a.modes) if abs(f - 1) <= a.window and q >= a.min_q]
        peaks = []
        for f, q in ms:
            fp, ep = peak_near(fine, chi, rho, f, q)
            peaks.append(dict(f_mode=f, Q=q, f_peak=float(fp), eta_peak=float(ep)))
        best = max(peaks, key=lambda p: p["eta_peak"]) if peaks else None
        rec = dict(L_cells=L, refine=k, res=fine.g.res, unknowns=fine.n, eta_f1=e1, best_peak=best, peaks=peaks,
                   solves=fine.solves, seconds=round(time.time() - t0, 1), source=a.designs, optimizer_eta=r["eta_polished"])
        with open(os.path.join(a.out, "results.jsonl"), "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
