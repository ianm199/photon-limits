"""Independent score of binary LDOS designs written by ldos_topopt.py.

Each mask is scored two ways, neither using optimizer state:
  fdfd   a fresh sparse solve of (M - omega^2 chi D) E = e_s on the full grid,
         eta = Im E_s / Im E0_s.
  dense  when instances/dense/ldos-L<k>.spec.json and its G file exist, the
         dense-ldos form the certifier uses: E = (I - G D)^-1 E_i,
         eta = 1 - (scale / 2) Re(g_src . chi D E) / rho_vac.
The reported score is the dense one when present, else fdfd. A score above the
supplied ceiling is a bug and exits non-zero.

Usage: python3 builder/ldos_score.py DESIGNS.jsonl [--ceiling C] [--dense-dir instances/dense]
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ldos  # noqa: E402


def fdfd_eta(L_cells, chi, mask):
    _, _, _, design_xy, src, nx, ny, M = _layout(L_cells)
    d = np.zeros(nx * ny, complex)
    rows = [ix * ny + iy for ix, iy in design_xy]
    d[rows] = (2 * np.pi) ** 2 * chi * mask
    b = np.zeros(nx * ny, complex)
    s = src[0] * ny + src[1]
    b[s] = 1.0
    E = spla.spsolve((M - sp.diags(d)).tocsc(), b)
    E0 = spla.spsolve(M, b)
    return float(E[s].imag / E0[s].imag)


_cache = {}


def _layout(L_cells):
    if L_cells not in _cache:
        g = ldos.LdosGeometry(L_cells=L_cells)
        p, mg, dc = g.pml_cells, g.margin_cells, g.d_cells
        x0, y0 = p + mg + dc, p + mg
        nx, ny = x0 + L_cells + mg + p, p + mg + L_cells + mg + p
        design = [(x0 + i, y0 + j) for i in range(L_cells) for j in range(L_cells)]
        src = (x0 - dc, y0 + L_cells // 2)
        _cache[L_cells] = (g, x0, y0, design, src, nx, ny, ldos.vacuum_operator(nx, ny, g.h, p))
    return _cache[L_cells]


def dense_eta(dense_dir, L_cells, chi, mask):
    tag = f"L{L_cells // 40}" if L_cells % 40 == 0 else None
    spec_path = os.path.join(dense_dir, f"ldos-{tag}.spec.json") if tag else ""
    if not tag or not os.path.exists(spec_path):
        return None
    spec = json.load(open(spec_path))
    base = os.path.join(dense_dir, f"ldos-{tag}")
    if not os.path.exists(base + ".G.c128"):
        return None
    N = L_cells**2
    G = np.fromfile(base + ".G.c128", dtype="<c16").reshape(N, N)
    Ei = np.fromfile(base + ".Ei.c128", dtype="<c16")
    gs = np.fromfile(base + ".gsrc.c128", dtype="<c16")
    norm = spec["normalization"] if "normalization" in spec else spec
    scale, rho_vac = norm["scale"], norm["rho_vac"]
    d = chi * mask
    A = -G * d[None, :]
    A[np.diag_indices(N)] += 1.0
    E = np.linalg.solve(A, Ei)
    return float(1.0 - 0.5 * scale * np.real(gs @ (d * E)) / rho_vac)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("designs")
    ap.add_argument("--ceiling", type=float)
    ap.add_argument("--dense-dir", default=os.path.join(os.path.dirname(__file__), "..", "instances", "dense"))
    ap.add_argument("--no-dense", action="store_true")
    a = ap.parse_args()
    bad = False
    out = os.path.splitext(a.designs)[0] + ".scores.jsonl"
    with open(out, "w") as fo:
        for line in open(a.designs):
            r = json.loads(line)
            mask = np.array([c == "1" for c in r["mask"]], dtype=float)
            chi = complex(5.0, r["imchi"])
            e_f = fdfd_eta(r["L_cells"], chi, mask)
            e_d = None if a.no_dense else dense_eta(a.dense_dir, r["L_cells"], chi, mask)
            score = e_d if e_d is not None else e_f
            rec = dict(L_cells=r["L_cells"], imchi=r["imchi"], radius=r.get("radius"), seed=r.get("seed"),
                       start=r.get("start"), optimizer_eta=r["eta_polished"], fdfd_eta=e_f, dense_eta=e_d,
                       score=score, score_source="dense" if e_d is not None else "fdfd",
                       ceiling=a.ceiling, over_ceiling=bool(a.ceiling and score > a.ceiling))
            bad |= rec["over_ceiling"]
            fo.write(json.dumps(rec) + "\n")
            print(json.dumps(rec), flush=True)
    if bad:
        print("BUG: a binary design scores above its proven ceiling", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
