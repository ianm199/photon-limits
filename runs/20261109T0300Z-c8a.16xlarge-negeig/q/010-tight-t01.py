# y_0.1 for a second checker: certify, and verify2 --residual dd (refused y_0.05: residual bound
# 7.09e-10 against its shift 6.19e-10, inertia passed).
for tb in (0.1,):
    yb = yblend(tb); np.save(f"q/010-y-t{tb:g}.npy", yb)
    log(f"t {tb}: physical {1 + 0.9154558970153155 * S.kappa * yb[2*S.N]!r}")
    subprocess.Popen(["/workspace/src/certifier/target/release/certify", "sparse-ldos", "--spec", "/workspace/in/field-sym-L401-imchi2.sparse-spec.json",
                      "--y", f"q/010-y-t{tb:g}.npy", "--out", f"q/010-cert-t{tb:g}.json", "--threads", "24", "--verbose", "1"],
                     stdout=open(f"q/010-cert-t{tb:g}.log", "w"), stderr=subprocess.STDOUT)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", NUMBA_NUM_THREADS="16")
    subprocess.Popen(["/workspace/venv/bin/python", "verify2/sparse_ldos.py", "--spec", "/workspace/in/field-sym-L401-imchi2.sparse-spec.json",
                      "--y", os.path.abspath(f"q/010-y-t{tb:g}.npy"), "--residual", "dd", "--threads", "16", "--out", os.path.abspath(f"q/010-v2dd-t{tb:g}.json")],
                     cwd="/workspace/v2", env=env, stdout=open(f"q/010-v2dd-t{tb:g}.log", "w"), stderr=subprocess.STDOUT)
log("started")
