"""HODLR storage and factorization projections from measured ranks.

rank(s) = min(s, r_ref * (s / s_ref)^alpha), anchored at the largest measured block (1.5 lambda, top level, s_ref = 3600)
for the iteration given. alpha = 0.5 is the growth of the top-level rank across sizes (interface length);
alpha = 0.75 is the steeper growth of the rank of smaller blocks inside one matrix. Storage per level is M * r_l floats
(U and V of every node), plus M * leaf for the dense leaves. Dense reference: M^2 floats (what the solver stores).
Factorization flops are the Woodbury recursion of hodlr.py: every node applies its children's solves to 2 r columns.

    completion/run.sh research/schur-lab/compress/project.py [TAG] [IT]
"""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SIZES = {"4": (160, False), "4m": (160, True), "7m": (280, True), "10m": (400, True), "10": (400, False)}   # side in pixels


def solve_flops(sizes_ranks, m):
    """Flops to apply the HODLR inverse to m columns: per node, four (s x r) by (r x m)-type products (2*s*r*m each) plus leaf solves."""
    return sum(2.0 * 4 * s * r * m for s, r in sizes_ranks)


def project(rtop, s_top_meas, alpha, side_px, mirror, leaf=50):
    N = side_px ** 2
    if mirror:
        Mdim = N + 1
        s = N // 2                     # child size at the top: M_dim / 2 rows
    else:
        Mdim = 2 * N + 1
        s = N
    lv = []
    size_node = Mdim
    while size_node > leaf:
        sc = size_node / 2
        r = min(sc, rtop * (sc / s_top_meas) ** alpha)
        lv.append((size_node, sc, r))
        size_node = sc
    floats = sum(sn * r for sn, sc, r in lv) + Mdim * leaf
    # factorization (hodlr.factor): a node of rank r solves its two children against r columns each, and forms and
    # factors a 2r x 2r capacitance matrix. Applying a subtree's inverse to m columns costs m * Q, where each node
    # adds 8 sc r + 8 r^2 and each leaf 2 leaf^2.
    nl = len(lv)
    q = [8.0 * sc * r + 8.0 * r * r for (sn, sc, r) in lv]
    def Q(i):                                   # coefficient of a subtree rooted at level i (i == nl: a leaf)
        if i >= nl:
            return 2.0 * leaf * leaf
        return q[i] + 2 * Q(i + 1)
    flops = 0.0
    for i, (sn, sc, r) in enumerate(lv):
        flops += (2 ** i) * (2 * Q(i + 1) * r + 4.0 * sc * r * r + (2 * r) ** 3 * 2 / 3)
    dense = float(Mdim) ** 2
    chol = Mdim ** 3 / 3.0
    return dict(Mdim=Mdim, top_rank=lv[0][2], floats=floats, GB=floats * 8 / 1e9, dense_GB=dense * 8 / 1e9,
                frac=floats / dense, flops=flops, chol_flops=chol, flop_ratio=flops / chol)


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "L1p5"
    its = [int(sys.argv[2])] if len(sys.argv) > 2 else None
    for f in sorted(glob.glob(os.path.join(HERE, "data", f"ranks_{tag}_it*_M.json"))):
        d = json.load(open(f))
        if its and d["it"] not in its:
            continue
        w = d["M"]["weak"]["0"]
        print(f"== {d['tag']} it{d['it']} gap={d.get('gap')} (anchor: top block size {w['size_median']:.0f})")
        for t in ("1e-06", "1e-08", "1e-10", "1e-12"):
            key = [k for k in w["block"] if abs(float(k) - float(t)) < 1e-20][0]
            rtop = w["block"][key]["med"]
            for alpha in (0.5, 0.75):
                line = f" tol {t} alpha {alpha}: "
                for nm, (side, mir) in SIZES.items():
                    p = project(rtop, w["size_median"], alpha, side, mir)
                    line += f"| {nm}λ: {p['GB']:.0f}/{p['dense_GB']:.0f} GB r0={p['top_rank']:.0f} fl={p['flop_ratio']:.3f} "
                print(line)


if __name__ == "__main__":
    main()
