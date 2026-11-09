# Tight ε 1e-10 iteration-64 dual: subspace repair. Every round tracks the k eigenpairs nearest a
# shift below the spectrum and asks W^H F(y + d) W = diag(max(theta, tau)) to first order.
import sys, subprocess, importlib
sys.path.insert(0, "/workspace/in")
import field as Fm, repair
S = core.Spec("/workspace/in/field-sym-L401-imchi2.sparse-spec.json")
ext = core.Exterior(S, iters=2, threads=16)
Ux, rx = ext.U_r(True)
del ext
prX = core.field_problem(S.meta, Ux, rx)
Id = prX.Id.tocsc()
N = S.N
y64 = np.load("/workspace/in/duals/tight-e10-it64.npy")
yi = core.y_internal(y64, S)
tau, kblk = 2e-10, 64
w = repair.row_weights(Ux, S.chi)
hist = []
sig = -1.5e-8
for rnd in range(10):
    F = core.form(prX, yi)
    n0 = core.count_below(F, Id, 0.0, tag=f"s{rnd}")
    nt = core.count_below(F, Id, tau, tag=f"s{rnd}")
    th, X, rr, _ = core.eig_near(F, Id, sig, k=kblk, iters=40, tol=1e-11, tag=f"s{rnd}")
    log(f"sub round {rnd}: below 0 {n0}, below tau {nt}, bottom {th[:6]}, block top {th[-1]:.3e}, max res {rr[:16].max():.1e}")
    hist.append(dict(round=rnd, below0=n0, below_tau=nt, theta=th.tolist()))
    np.save(f"q3/201-yint-r{rnd}.npy", yi)
    json.dump(hist, open("q3/201-repair.json", "w"), indent=1)
    if n0 == 0 and nt == 0:
        break
    d, err = repair.subspace_step(Ux, S.chi, X, th, tau, w)
    log(f"sub round {rnd}: max|d| {np.abs(d).max():.2e}, rel {np.abs(d).max()/np.abs(yi[:2*N]).max():.2e}, linear residual {err:.1e}")
    yi[:2 * N] += d
    sig = min(-1e-9, 1.5 * th[0]) if th[0] < 0 else -2e-10
yfix = Fm.sdpa_y(yi, N, dict(kappa=S.kappa, w_re=S.w_re, w_im=S.w_im))
np.save("q3/201-y-repaired.npy", yfix)
log("raw objective before", S.kappa * y64[2 * N], "after", S.kappa * yfix[2 * N])
cmd = ["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", "/workspace/in/field-sym-L401-imchi2.sparse-spec.json",
       "--y", "q3/201-y-repaired.npy", "--out", "q3/201-cert.json", "--threads", "16", "--verbose", "1"]
subprocess.Popen(cmd, stdout=open("q3/201-cert.log", "w"), stderr=subprocess.STDOUT)
log("certify started")
