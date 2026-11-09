# Certify y_0.04 and count y_0.035.
tb = 0.04
yb = yblend(tb); np.save("q/009-y-t0.04.npy", yb)
log(f"t {tb}: physical {1 + 0.9154558970153155 * S.kappa * yb[2*S.N]!r}")
cmd = ["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", "/workspace/in/field-sym-L401-imchi2.sparse-spec.json",
       "--y", "q/009-y-t0.04.npy", "--out", "q/009-cert-t0.04.json", "--threads", "24", "--verbose", "1"]
p9 = subprocess.Popen(cmd, stdout=open("q/009-cert-t0.04.log", "w"), stderr=subprocess.STDOUT)
Fb = 0.965 * Ft + 0.035 * Fg
c35 = (core.count_below(Fb, Id, 0.0, tag="blend 0.035"), core.count_below(Fb, Id, 1e-10, tag="blend 0.035"))
log("t 0.035 counts", c35)
json.dump({"0.035": c35}, open("q/009-counts.json", "w"))
