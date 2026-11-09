# Blended duals y_t = (1-t) y64 + t y_gcd: save each SDPA y, certify t = 0.05 and 0.03 at once,
# and count at the t between 0.02 and 0.05.
import subprocess
sys.path.insert(0, "/workspace/in"); import field as Fm2
nzm = dict(kappa=S.kappa, w_re=S.w_re, w_im=S.w_im)
def yblend(tb):
    return Fm2.sdpa_y((1 - tb) * yti + tb * ygi, S.N, nzm)
procs = {}
for tb in (0.05, 0.03):
    yb = yblend(tb); np.save(f"q/007-y-t{tb:g}.npy", yb)
    log(f"t {tb}: raw objective {S.kappa * yb[2*S.N]!r}, physical {1 + 0.9154558970153155 * S.kappa * yb[2*S.N]!r}")
    cmd = ["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", "/workspace/in/field-sym-L401-imchi2.sparse-spec.json",
           "--y", f"q/007-y-t{tb:g}.npy", "--out", f"q/007-cert-t{tb:g}.json", "--threads", "16", "--verbose", "1"]
    procs[tb] = subprocess.Popen(cmd, stdout=open(f"q/007-cert-t{tb:g}.log", "w"), stderr=subprocess.STDOUT)
bl7 = {}
for tb in (0.03, 0.04, 0.025):
    Fb = (1 - tb) * Ft + tb * Fg
    bl7[tb] = (core.count_below(Fb, Id, 0.0, tag=f"blend {tb}"), core.count_below(Fb, Id, 1e-10, tag=f"blend {tb}"))
log(json.dumps({str(k): v for k, v in bl7.items()}))
json.dump({str(k): v for k, v in bl7.items()}, open("q/007-blend-counts.json", "w"), indent=1)
