# Is the passivity form (pixel Im multipliers b = -1, the direction GCD's start raises) positive
# definite on the spec operator at Im χ 1e-4? GCD's feasibility loop never found a PD A(d) there.
U6, r6 = ext6.U_r(True)
pr6 = core.field_problem(S6.meta, U6, r6)
Id6 = pr6.Id.tocsc()
N6 = S6.N
yp = np.concatenate([np.zeros(N6), -np.ones(N6), [0.0]])
Fp = pr6.At(yp).tocsc()
Fp_x = Fp[:N6, :N6].tocsc()  # s = 0 block: A(d) for d = -i in w' coordinates
Id_x = Id6[:N6, :N6].tocsc()
r7 = {"below0_full": core.count_below(Fp, Id6, 0.0, tag="pass full"), "below0_s0": core.count_below(Fp_x, Id_x, 0.0, tag="pass s=0")}
th7, X7, rr7, _ = core.eig_near(Fp_x, Id_x, 0.0, k=8, iters=30, tol=1e-12, tag="pass")
r7["bottom_s0"] = th7.tolist(); r7["imchi_over_abs2"] = S6.chi.imag / abs(S6.chi) ** 2
d7 = core.diagnose(np.concatenate([X7[:, 0], [0]]), S6, U6, Id6, Fp, th7[0])[0]
r7["diag0"] = d7
log(json.dumps(r7)); json.dump(r7, open(os.path.join(QDIR, "107-result.json"), "w"), indent=1)
