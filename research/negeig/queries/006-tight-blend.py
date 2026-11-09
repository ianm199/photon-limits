# Blend the tight ε 1e-10 iteration-64 dual with the certified fast-GCD dual on the same instance
# (56.296378626336996, runs/20261108T0500Z-H200-gcdfast-L401-e7-c600, y_nu raised to the certified
# 6.040310495199308e-10 at kappa 1e11). F is affine in the internal multipliers, so
# F((1-t) y + t y_g) = (1-t) F(y) + t F(y_g). Also: counts after plain y_nu raises of y.
yg = np.load("/workspace/in/gcd-L401-imchi2-final.npy")
Ng = S.N
ymg = 6.040310495199308e-10
ygi = np.concatenate([yg[0:2*Ng:2], yg[1:2*Ng:2] - ymg, [ymg * 1e11]])
y64 = np.load("/workspace/in/duals/tight-e10-it64.npy")
yti = core.y_internal(y64, S)
Fg = core.form(probs["X"], ygi)
Ft = core.form(probs["X"], yti)
log("internal t: tight", yti[-1], "gcd", ygi[-1])
out6 = dict(t_tight=float(yti[-1]), t_gcd=float(ygi[-1]))
out6["gcd_below0"] = core.count_below(Fg, Id, 0.0, tag="gcd")
thg, Xg, rg, _ = core.eig_near(Fg, Id, 0.0, k=8, iters=30, tol=1e-11, tag="gcd")
out6["gcd_bottom"] = thg.tolist()
th64, X64, r64, _ = core.eig_near(Ft, Id, -1.5e-8, k=8, iters=30, tol=1e-11, tag="it64")
v = X64[:, 0]
out6["it64_bottom"] = th64.tolist()
out6["vFgv"] = float(np.real(v.conj() @ (Fg @ v)) / np.real(v.conj() @ (Id @ v)))
log(json.dumps(out6))
d0 = core.diagnose(v, S, Ux, Id, Ft, th64[0], others={"s": core.form(probs["s"], yti)}, p_mirror=pm)[0]
out6["it64_v_diag"] = d0
log("it64 v", json.dumps(d0))
bl = {}
for tb in (0.002, 0.005, 0.01, 0.02, 0.05):
    Fb = (1 - tb) * Ft + tb * Fg
    bl[tb] = (core.count_below(Fb, Id, 0.0, tag=f"blend {tb}"), core.count_below(Fb, Id, 1e-10, tag=f"blend {tb}"))
    if bl[tb] == (0, 0):
        break
out6["blend"] = {str(k): v_ for k, v_ in bl.items()}
ra = {}
for r in (3e-3, 1e-2, 3e-2):
    yr = yti.copy(); dym = r * y64[2 * Ng]
    yr[Ng:2 * Ng] -= dym; yr[-1] += dym * S.kappa
    ra[r] = core.count_below(core.form(probs["X"], yr), Id, 0.0, tag=f"ynu x(1+{r})")
out6["ynu_raise"] = {str(k): v_ for k, v_ in ra.items()}
log(json.dumps(out6))
json.dump(out6, open("q/006-blend.json", "w"), indent=1)
