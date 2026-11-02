import numpy as np, sys
y = np.load(sys.argv[1]); out = sys.argv[2]
rng = np.random.default_rng(2026)
cases = {}
for f in (1e-2, 1e-4, 1e-6, 1e-9):
    z = y.copy(); z[-1] *= 1 - f; cases[f"ym-minus-{f:g}"] = z
for s in (1e-8, 1e-5, 1e-3):
    cases[f"rand-{s:g}"] = y + rng.normal(size=y.size) * s * np.abs(y).max()
cases["negated"] = -y
for k, z in cases.items():
    np.savetxt(f"{out}/{k}.txt", z, fmt="%.17g")
print(" ".join(cases))
