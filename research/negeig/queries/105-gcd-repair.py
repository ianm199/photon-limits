# Repair the low-loss 10λ GCD final dual with free pixel multipliers.
import repair, importlib, subprocess
importlib.reload(repair)
J = lambda n: os.path.join(QDIR, n)
y0G = yG["final-m1e-6"]
yi = core.y_internal(y0G, SG)
N = SG.N
tau, keep, kblk = 5e-11, 20.0, 32
w = repair.row_weights(UxG, SG.chi)
histG = []
sig = -1e-7
for rnd in range(8):
    F = core.form(probG, yi)
    n0 = core.count_below(F, IdG, 0.0, tag=f"G r{rnd}")
    nt = core.count_below(F, IdG, tau, tag=f"G r{rnd}")
    th, X, rr, _ = core.eig_near(F, IdG, sig, k=kblk, iters=60, tol=1e-12, tag=f"G r{rnd}")
    log(f"G round {rnd}: below 0 {n0}, below tau {nt}, bottom {th[:8]}, max res {rr[:12].max():.1e}")
    histG.append(dict(round=rnd, below0=n0, below_tau=nt, theta=th.tolist(), res=rr.tolist()))
    np.save(J(f"105-yint-r{rnd}.npy"), yi)
    if n0 == 0 and nt == 0:
        break
    G = repair.gradients(UxG, SG.chi, IdG, X)
    lo, use = repair.targets(th, tau, keep)
    d, lam, ach = repair.least_norm(G[use], lo[use], w)
    log(f"G round {rnd}: {use.sum()} constraints, max|d| {np.abs(d).max():.2e}, rel {np.abs(d).max()/np.abs(yi[:2*N]).max():.2e}, achieved-min {(ach-lo[use]).min():.2e}")
    histG[-1].update(n_constraints=int(use.sum()), max_d=float(np.abs(d).max()))
    yi[:2 * N] += d
    sig = min(-1e-9, 1.5 * th[0]) if th[0] < 0 else -1e-9
json.dump(histG, open(J("105-repair.json"), "w"), indent=1)
sys.path.insert(0, "/workspace/in"); import field as Fm2
yfixG = Fm2.sdpa_y(yi, N, dict(kappa=SG.kappa, w_re=SG.w_re, w_im=SG.w_im))
np.save(J("105-y-repaired.npy"), yfixG)
log("raw objective before", SG.kappa * y0G[2 * N], "after", SG.kappa * yfixG[2 * N])
cmd = ["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", J("gcd-spec.json"),
       "--y", J("105-y-repaired.npy"), "--out", J("105-cert.json"), "--threads", "24", "--verbose", "1"]
subprocess.Popen(cmd, stdout=open(J("105-cert.log"), "w"), stderr=subprocess.STDOUT)
log("certify started:", " ".join(cmd))
