"""Spatial bisection tree over the pixels of a design square, and the constraint order built from it.

Pixel order: recursive median bisection along the longer axis of the bounding box. Constraint order of the
permuted problem: for the k-th permuted pixel, rows 2k (Re) and 2k+1 (Im); the normalization row t is not
part of the tree (it is a one-row, one-column border).
"""
import numpy as np


def build(xy, leaf=16):
    """Returns (perm, nodes). perm[k] is the original pixel at permuted position k. nodes is a list of
    dicts (lo, hi, depth, box=(xmin,xmax,ymin,ymax), kids=(i,j) or None) in preorder; nodes[0] is the root."""
    N = len(xy)
    perm = np.arange(N)
    nodes = []

    def rec(lo, hi, depth):
        idx = perm[lo:hi]
        p = xy[idx]
        box = (p[:, 0].min(), p[:, 0].max(), p[:, 1].min(), p[:, 1].max())
        me = len(nodes)
        nodes.append(dict(lo=lo, hi=hi, depth=depth, box=box, kids=None))
        if hi - lo <= leaf:
            return me
        ax = 0 if (box[1] - box[0]) >= (box[3] - box[2]) else 1
        o = np.argsort(p[:, ax], kind="stable")
        perm[lo:hi] = idx[o]
        mid = (lo + hi) // 2
        a = rec(lo, mid, depth + 1)
        b = rec(mid, hi, depth + 1)
        nodes[me]["kids"] = (a, b)
        return me

    rec(0, N, 0)
    return perm, nodes


def con_perm(perm, N):
    """Original constraint index of each permuted constraint (2N, without t): (Re k, Im k) pairs."""
    cp = np.empty(2 * N, dtype=np.int64)
    cp[0::2] = perm
    cp[1::2] = perm + N
    return cp


def box_gap(a, b):
    """Chebyshev gap between two bounding boxes (0 when they touch or overlap), and the larger side."""
    gx = max(a[0] - b[1], b[0] - a[1], 0)
    gy = max(a[2] - b[3], b[2] - a[3], 0)
    side = max(a[1] - a[0], a[3] - a[2], b[1] - b[0], b[3] - b[2]) + 1
    return max(gx, gy), side
