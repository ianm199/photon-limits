# Certify the ln R -30 GCD duals at y_m margins 1e-4 and 1e-3 (best field), then the final field at 1e-4.
import subprocess
dbest = np.load("/workspace/in/lnr30-d_best.npy"); dfin = np.load("/workspace/in/lnr30-d_final.npy")
jobs = [("best", dbest, res9["best_eta"], 1e-4), ("best", dbest, res9["best_eta"], 1e-3), ("final", dfin, res9["eta"], 1e-4)]
cmds = []
for nm, d, eta, m in jobs:
    y = convert(d, eta, m); tag = f"110-{nm}-m{m:g}"
    np.save(J(tag + "-y.npy"), y)
    log(tag, "raw physical", 1 + scaleL * SL.kappa * y[-1])
    cmds.append(["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", "/workspace/in/gcd-lnR30-spec.json",
                 "--y", J(tag + "-y.npy"), "--out", J(tag + "-cert.json"), "--threads", "30", "--verbose", "1"])
script = " ; ".join(" ".join(c) + f" > {c[7][:-11]}-cert.log 2>&1" for c in cmds[2:])
p1 = subprocess.Popen(cmds[0], stdout=open(cmds[0][7][:-6] + "-cert.log", "w"), stderr=subprocess.STDOUT)
p2 = subprocess.Popen(["bash", "-c", " ".join(cmds[1]) + f" > {cmds[1][7][:-6]}-cert.log 2>&1; " + " ".join(cmds[2]) + f" > {cmds[2][7][:-6]}-cert.log 2>&1"])
log("started")
