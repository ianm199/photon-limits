"""Warm job queue for ldos_ipm_gpu.py: instances and CUDA kernels stay loaded between jobs.

  bench_worker.py --queue Q --out O

Drop job files into Q (*.json, run in name order, moved to Q/done afterwards). Results are
appended to O/results.jsonl, one line per job. Write O/stop to end the worker.

  {"type": "time", "inst": [spec, g], "iters": 4,
   "module": "src/ipm/ldos_ipm_gpu.py",            # reloaded when its file changes
   "kop": {"gop": "fft", "lr_rank_cap": 128},       # K products; the cap truncates the remainder
   "solve": {"eps": 1e-8, "x0": 1000, "s0": 1000},  # solve keyword arguments; eps sets the problem
   "mirror": false}                                 # true: the mirror-reduced problem (solve_mirror)

  {"type": "match", "inst": [...], "iters": 5, "a": {module, kop, solve}, "b": {...}}

A time job reports seconds per iteration, the phase times of the last iteration, the
Lanczos matvec counts and the largest memory-pool size seen at a phase boundary. A match job
runs both configurations from the same start and the same random seeds and reports the
largest relative difference per trace field and of y after each iteration.
"""
import argparse
import glob
import importlib.util
import io
import json
import os
import shutil
import sys
import time
import traceback

import numpy as np

INST, MODS = {}, {}


def module(path):
    path = os.path.abspath(path)
    mt = os.path.getmtime(path)
    if path in MODS and MODS[path][0] == mt:
        return MODS[path][1]
    name = "ipm_" + str(abs(hash((path, mt))))
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.path.insert(0, os.path.dirname(path))
    spec.loader.exec_module(mod)
    MODS[path] = (mt, mod)
    return mod


def instance(mod, spec_path, g_path):
    key = (spec_path, g_path)
    if key not in INST:
        spec, G, E, g, chi = mod.load_instance(spec_path, g_path)
        INST[key] = (spec, np.ascontiguousarray(G), E, g, chi)
    return INST[key]


def run(cfg, inst, iters):
    import cupy as cp
    mod = module(cfg.get("module", "src/ipm/ldos_ipm_gpu.py"))
    spec, G, E, g, chi = instance(mod, *inst)
    sv = dict(cfg.get("solve", {}))
    eps = sv.pop("eps", 1e-8)
    be = mod.Backend("gpu", **cfg.get("backend", {}))
    pr = mod.Problem(be, G, E, g, chi, spec["rho_vac"], eps)
    kc = dict(cfg.get("kop", {}))
    cap = kc.pop("lr_rank_cap", 0)
    gop = kc.pop("gop", "fft")
    if gop == "fft":
        kop = mod.ToeplitzK(pr, G, **kc)
        if cap and kop.U.shape[1] > cap:
            kop.U, kop.Vh = kop.U[:, :cap].copy(), kop.Vh[:cap].copy()
            kop.Uc, kop.Vhc = cp.conj(kop.U), cp.conj(kop.Vh)
            kop.info["lr_rank_capped"] = cap
    else:
        kop = mod.DenseK(pr)
    ys = []
    log = io.StringIO()
    cp.random.seed(0)
    np.random.seed(0)
    pool = cp.get_default_memory_pool()
    peak = [0]
    orig = mod.PhaseTimer.__call__

    def mark(self, key):
        peak[0] = max(peak[0], pool.total_bytes())
        orig(self, key)

    mod.PhaseTimer.__call__ = mark
    try:
        sv.setdefault("x0", 1000.0)
        sv.setdefault("s0", 1000.0)
        if cfg.get("mirror"):
            prm = mod.MirrorProblem(pr, kop, gop=gop)
            pr.K = None
            be.free()
            mod.solve_mirror(prm, max_iter=iters + 1, log=log,
                             on_iter=lambda it, y: ys.append(prm.full_y(be.asnumpy(y))), **sv)
        else:
            mod.solve(pr, kop, max_iter=iters + 1, log=log, on_iter=lambda it, y: ys.append(be.asnumpy(y)), **sv)
    finally:
        mod.PhaseTimer.__call__ = orig
    allrecs = [json.loads(l) for l in log.getvalue().splitlines()[1:]]
    recs = [r for r in allrecs if "iter_s" in r]
    if cfg.get("save_y") and ys:
        nz = spec["normalization"]
        y = mod.sdpa_y(ys[-1], pr.N, nz["kappa"], nz["w_re"], nz["w_im"])
        os.makedirs(os.path.dirname(cfg["save_y"]), exist_ok=True)
        np.save(cfg["save_y"] + ".part.npy", y)
        os.replace(cfg["save_y"] + ".part.npy", cfg["save_y"])
        sc = spec["sense"]
        recs[-1]["final"] = dict(iters=len(allrecs), stop=allrecs[-1].get("stop"), dobj=allrecs[-1]["dobj"],
                                 eta_dual_raw=sc["offset"] + sc["scale"] * float(ys[-1][2 * pr.N]))
    lines = log.getvalue().splitlines()
    env = json.loads(lines[0]).get("env") if lines else None
    info = dict(kop.info, prof=getattr(kop, "prof", None), env=env)
    del pr, kop
    be.free()
    return recs, ys, info, peak[0]


def kbench(job):
    """Seconds for each K product and its parts on random inputs of the instance's size."""
    import cupy as cp
    mod = module(job.get("module", "src/ipm/ldos_ipm_gpu.py"))
    spec, G, E, g, chi = instance(mod, *job["inst"])
    be = mod.Backend("gpu")
    pr = mod.Problem(be, G, E, g, chi, spec["rho_vac"], 1e-8)
    kop = mod.ToeplitzK(pr, G, **job.get("kop", {}))
    n, N = pr.n, pr.N
    rs = cp.random.RandomState(0)
    Z = rs.standard_normal((n, n)) + 1j * rs.standard_normal((n, n))
    r = rs.standard_normal(N) + 1j * rs.standard_normal(N)
    P = kop.kmul(Z)
    ch = kop.chunk
    Zc = cp.ascontiguousarray(Z[:N, :ch])

    def t(f, reps=3):
        f()
        cp.cuda.Device().synchronize()
        t0 = time.time()
        for _ in range(reps):
            f()
        cp.cuda.Device().synchronize()
        return round((time.time() - t0) / reps, 4)

    out = dict(n=n, chunk=ch, rank=kop.U.shape[1],
               gemm=t(lambda: Z @ Z), kmul=t(lambda: kop.kmul(Z)), kxkh=t(lambda: kop.kxkh(P)),
               khmul=t(lambda: kop.khmul(Z[:N], r)),
               chunk_t=t(lambda: kop._t(Zc, False)), chunk_t_conj=t(lambda: kop._t(Zc, True)),
               chunk_lowrank=t(lambda: kop.U @ (kop.Vh @ Zc)),
               chunk_rowscale=t(lambda: cp.ascontiguousarray(r[:, None] * Z[:N, :ch])),
               chunk_ec=t(lambda: cp.conj(pr.E) @ Zc), chunk_copy=t(lambda: cp.ascontiguousarray(Z[:N, :ch])))
    del pr, kop, Z, P
    be.free()
    return dict(kbench=out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queue", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.queue, "done"), exist_ok=True)
    os.makedirs(a.out, exist_ok=True)
    while not os.path.exists(os.path.join(a.out, "stop")):
        jobs = sorted(glob.glob(os.path.join(a.queue, "*.json")))
        if not jobs:
            time.sleep(1)
            continue
        jf = jobs[0]
        t0 = time.time()
        res = dict(job=os.path.basename(jf), stamp=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        try:
            job = json.load(open(jf))
            res["spec"] = job
            iters = job.get("iters", 4)
            if job.get("type") == "kbench":
                res.update(kbench(job))
            elif job.get("type", "time") == "time":
                recs, ys, info, peak = run(job, job["inst"], iters)
                res.update(final=recs[-1].get("final"), n_mp=sum(1 for r in recs if r.get("mp")),
                           iter_s=[r["iter_s"] for r in recs], phase_s=recs[-1]["phase_s"],
                           lanczos=recs[-1].get("lanczos"), pool_peak_gb=round(peak / 1e9, 1), kop=info,
                           trace=[{k: r.get(k) for k in ("it", "dobj", "pinf", "dinf", "gap", "ap", "ad")} for r in recs])
            else:
                ra, ya, ia, _ = run(job["a"], job["inst"], iters)
                rb, yb, ib, _ = run(job["b"], job["inst"], iters)
                diff = {}
                for k in ("pobj", "dobj", "mu", "pinf", "dinf", "sigma", "ap", "ad"):
                    d = [abs(x[k] - y[k]) / max(abs(x[k]), 1e-300) for x, y in zip(ra, rb) if k in x and k in y]
                    diff[k] = max(d) if d else None
                diff["y"] = [float(np.linalg.norm(p - q) / max(np.linalg.norm(p), 1e-300)) for p, q in zip(ya, yb)]
                res.update(diff=diff, iter_s_a=[r["iter_s"] for r in ra], iter_s_b=[r["iter_s"] for r in rb],
                           kop_a=ia, kop_b=ib)
        except Exception as e:
            res["error"] = repr(e)
            res["traceback"] = traceback.format_exc()[-2000:]
        res["run_s"] = round(time.time() - t0, 1)
        with open(os.path.join(a.out, "results.jsonl"), "a") as f:
            f.write(json.dumps(res) + "\n")
        print(json.dumps({k: v for k, v in res.items() if k not in ("spec", "traceback", "trace")}), flush=True)
        shutil.move(jf, os.path.join(a.queue, "done", os.path.basename(jf)))


if __name__ == "__main__":
    main()
