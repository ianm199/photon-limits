import numpy as np, ldos_qc as L, designs
prob, chi = L.build(8, 1e-4)
rng = np.random.default_rng(3)
m = rng.random(64) < 0.5
for obj in ("norm2", "eta"):
    fs = designs.FlipSearch(prob, chi, m, obj)
    c = fs.candidates()
    worst = 0
    for k in range(64):
        m2 = m.copy(); m2[k] = ~m2[k]
        P = L.forward(prob, chi, m2)
        ref = float(np.vdot(P, P).real) if obj == "norm2" else L.eta_of(prob, P)
        worst = max(worst, abs(c[k] - ref) / abs(ref))
    print(obj, "max rel err of candidates", worst)
    fs.flip(5); fs.flip(9)
    m2 = m.copy(); m2[5] = ~m2[5]; m2[9] = ~m2[9]
    P = L.forward(prob, chi, m2)
    print(" after flips", abs(fs.value() - (float(np.vdot(P, P).real) if obj == "norm2" else L.eta_of(prob, P))))
