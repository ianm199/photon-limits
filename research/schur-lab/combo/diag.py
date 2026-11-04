"""Why does PCG with the peeled HODLR fail? Eigenvalues of H and of H^-1 M at a saved system."""
import sys, os, time
import numpy as np, scipy.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); LAB = os.path.join(HERE, "..")
sys.path.insert(0, LAB); sys.path.insert(0, os.path.join(LAB, "compress")); sys.path.insert(0, HERE)
import hodlr, hlib, step_test as T, mf_lib as L
size, it, scale = sys.argv[1], int(sys.argv[2]), sys.argv[3]
tols = [float(t) for t in sys.argv[4].split(",")]
S = L.Sys(size, it)
nodes, N, cp, d, Ms = T.setup(S, scale)
w = np.linalg.eigvalsh(Ms)
print("cond(Ms)=%.2e  min eig %.2e max %.2e  n=%d" % (w[-1] / w[0], w[0], w[-1], len(w)))
for tol in tols:
    root = hodlr.tree_from_pixels(nodes, N, 50)
    info = hlib.peel(lambda X: Ms @ X, root, tol)
    H = hodlr.to_dense(root)
    H = 0.5 * (H + H.T)
    wh = np.linalg.eigvalsh(H)
    try:
        ev = sla.eigvalsh(Ms, H)
        c = ev[-1] / ev[0]; lo, hi = ev[0], ev[-1]
    except Exception as e:
        c = float("nan"); lo = hi = float("nan")
    print("tol=%g prod=%d H min eig %.2e (negative: %d) | gen eig of (M,H): min %.3g max %.3g cond %.2e" % (tol, info["products"], wh[0], (wh < 0).sum(), lo, hi, c))
