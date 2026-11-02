"""How far is the dense LDOS Green's matrix from translation-invariant (2D block Toeplitz)?

For every displacement (di, dj) between design pixels, compare G[a, b] across all pixel
pairs with that displacement against the value for the pair closest to the region center.
Reports max |dev| / max|G|, max |dev| / |g(di, dj)|, and the same split by how close the
pair comes to the design-region edge (pixels within `edge` cells of the edge, nearest the PML).

  toeplitz_check.py --g G.c128 --L-cells 40 [--edge 4]
"""
import argparse, json
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--g", required=True)
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--edge", type=int, default=4)
a = ap.parse_args()
L = a.L_cells
N = L * L
G = np.fromfile(a.g, dtype="<c16").reshape(L, L, L, L)  # [ia, ja, ib, jb], k = i*L + j
gmax = np.abs(G).max()
c = (L - 1) / 2.0
I = np.arange(L)
dev_all, rel_all, dev_edge, dev_int = 0.0, 0.0, 0.0, 0.0
worst = None
for di in range(-(L - 1), L):
    ia = I[(I - di >= 0) & (I - di < L)]
    ib = ia - di
    for dj in range(-(L - 1), L):
        ja = I[(I - dj >= 0) & (I - dj < L)]
        jb = ja - dj
        v = G[ia[:, None], ja[None, :], ib[:, None], jb[None, :]]       # pairs with this displacement
        # reference: pair whose midpoint is closest to the center
        mi = np.abs((ia + ib) / 2 - c).argmin()
        mj = np.abs((ja + jb) / 2 - c).argmin()
        ref = v[mi, mj]
        d = np.abs(v - ref)
        m = d.max()
        dev_all = max(dev_all, m)
        if abs(ref) > 0:
            r = m / abs(ref)
            if r > rel_all:
                rel_all, worst = r, (di, dj, float(abs(ref)))
        # edge: either pixel within `edge` cells of the region boundary
        e = a.edge
        near = lambda x: (x < e) | (x >= L - e)
        mask_edge = near(ia)[:, None] | near(ib)[:, None] | near(ja)[None, :] | near(jb)[None, :]
        if mask_edge.any():
            dev_edge = max(dev_edge, d[mask_edge].max())
        if (~mask_edge).any():
            dev_int = max(dev_int, d[~mask_edge].max())
print(json.dumps(dict(L_cells=L, N=N, max_abs_G=float(gmax), max_dev=float(dev_all),
                      max_dev_over_maxG=float(dev_all / gmax), max_dev_over_kernel=float(rel_all),
                      worst_displacement=worst, edge_cells=a.edge,
                      max_dev_edge_over_maxG=float(dev_edge / gmax), max_dev_interior_over_maxG=float(dev_int / gmax))))
