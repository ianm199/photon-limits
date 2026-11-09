# Operators at the tight ε 1e-8 iteration-46 dual and inertia counts in the P-metric.
yname = "tight-e8-it46"
y = np.load(f"/workspace/in/duals/{yname}.npy")
yint = core.y_internal(y, S)
probs = {"X": core.field_problem(S.meta, Ux, rx), "s": core.field_problem(meta, Us, rs),
         "f": core.field_problem(meta, Uf, rf), "p": core.field_problem(S.meta, Up, rp)}
Fs = {}
for k, pr in probs.items():
    t = time.time(); Fs[k] = core.form(pr, yint); log(f"form {k}: nnz {Fs[k].nnz} {time.time()-t:.1f}s")
Id = probs["X"].Id.tocsc()
cnt = {}
for k, sig in [("X", 0.0), ("X", -1e-9), ("X", -1e-8), ("X", -1e-7), ("X", -1e-6), ("s", 0.0), ("s", 5e-9), ("s", 1e-8 * 0.99),
               ("f", 0.0), ("p", 0.0)]:
    cnt[f"{k}@{sig:g}"] = core.count_below(Fs[k], Id if k != "s" else probs["s"].Id.tocsc(), sig, tag=k)
log(json.dumps(cnt))
json.dump(cnt, open(f"q/002-counts-{yname}.json", "w"), indent=1)
