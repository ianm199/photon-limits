# Repair the tight ε 1e-10 iteration-64 dual (dual value 55.518751) with free pixel multipliers.
import repair, importlib
importlib.reload(repair)
y64 = np.load("/workspace/in/duals/tight-e10-it64.npy")
yi = core.y_internal(y64, S)
N = S.N
prX = probs["X"]
tau, keep, kblk = 2e-10, 20.0, 32
w = repair.row_weights(Ux, S.chi)
hist = []
for rnd in range(8):
    F = core.form(prX, yi)
    n0 = core.count_below(F, Id, 0.0, tag=f"r{rnd}")
    nt = core.count_below(F, Id, tau, tag=f"r{rnd}")
    if rnd == 0:
        sig = -1.5e-7
    th, X, rr, _ = core.eig_near(F, Id, sig, k=kblk, iters=40, tol=1e-11, tag=f"r{rnd}")
    log(f"round {rnd}: below 0 {n0}, below tau {nt}, bottom {th[:8]}, max res {rr[:12].max():.1e}")
    hist.append(dict(round=rnd, below0=n0, below_tau=nt, theta=th.tolist(), res=rr.tolist()))
    np.save("q/005-yint-r%d.npy" % rnd, yi)
    if n0 == 0 and nt == 0:
        break
    G = repair.gradients(Ux, S.chi, Id, X)
    lo, use = repair.targets(th, tau, keep)
    d, lam, ach = repair.least_norm(G[use], lo[use], w)
    log(f"round {rnd}: {use.sum()} constraints, max|d| {np.abs(d).max():.2e}, rel to max|y| {np.abs(d).max()/np.abs(yi[:2*N]).max():.2e}, achieved-min {(ach-lo[use]).min():.2e}")
    hist[-1].update(n_constraints=int(use.sum()), max_d=float(np.abs(d).max()))
    yi[:2 * N] += d
    sig = min(-1e-9, 1.5 * th[0]) if th[0] < 0 else -1e-9
json.dump(hist, open("q/005-repair.json", "w"), indent=1)
nzm = dict(kappa=S.kappa, w_re=S.w_re, w_im=S.w_im)
sys.path.insert(0, "/workspace/in"); import field as Fm2
yfix = Fm2.sdpa_y(yi, N, nzm)
np.save("q/005-y-repaired.npy", yfix)
log("raw objective before", S.kappa * y64[2 * N], "after", S.kappa * yfix[2 * N])
import subprocess
cmd = ["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", "/workspace/in/field-sym-L401-imchi2.sparse-spec.json",
       "--y", "q/005-y-repaired.npy", "--out", "q/005-cert.json", "--threads", "24", "--verbose", "1"]
subprocess.Popen(cmd, stdout=open("q/005-cert.log", "w"), stderr=subprocess.STDOUT)
log("certify started:", " ".join(cmd))
