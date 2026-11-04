"""Tables for the combination: per-step cost against direct and against the matrix-free track alone, end-to-end totals.

    completion/run.sh research/schur-lab/combo/summary.py [steps|e2e|all]
Cost unit: builds of M on one CPU thread. Batched product = 0.09, single M v = 0.14 (+ the HODLR apply, measured), direct = 1 + Cholesky/build.
"""
import glob, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
DATA = os.path.join(LAB, "data")
MVB, MV1 = 0.09, 0.14
GPU_MV = 0.65   # one M v (or one batched vector) in builds on an H100 (4 s / 6 s at 4 lambda)
TAGS = {"L0p5": 0.5, "L1": 1, "L1p5": 1.5, "L2": 2}


def cost_json(tag):
    fs = sorted(glob.glob(os.path.join(DATA, f"cost_{tag}_it*.json")))
    return json.load(open(fs[0])) if fs else None


def direct_cost(tag):
    c = cost_json(tag)
    if c:
        return 1.0 + c["chol_M_cpu_s"] / c["build_M_cpu_s"] + c["cho_solve_cpu_s"] / c["build_M_cpu_s"] * 3
    return 1.0 + 0.145 * (TAGS[tag] / 1.5) ** 2


def track2_best(tag, it):
    p = os.path.join(DATA, "mf", f"pcg_{tag}.json")
    if not os.path.exists(p):
        return None
    d = json.load(open(p)).get(str(it))
    if not d:
        return None
    best = None
    for name, r in d["runs"].items():
        ip_, ic_ = r.get("pred", {}).get("iters", {}), r.get("corr", {}).get("iters", {})
        kp, kc = ip_.get("op", ip_.get("ipm0.1")), ic_.get("op", ic_.get("ipm0.1"))
        kp = kc if kp is None else kp
        kc = kp if kc is None else kc
        if kp is None or kc is None:
            continue
        c = r["build_mv_batch"] * MVB + (kp + kc) * MV1
        if best is None or c < best[0]:
            best = (c, name, kp + kc)
    return best


def load_steps():
    """step_*.json merged by (tag, it): rows of the extra-tolerance files (suffix x12) join the main file's rows."""
    out = {}
    for f in sorted(glob.glob(os.path.join(HERE, "data", "step_*_jacobi*.json"))):
        d = json.load(open(f))
        k = (d["tag"], d["it"])
        if k in out:
            out[k]["rows"] = sorted(out[k]["rows"] + d["rows"], key=lambda r: -r["tol"])
        else:
            out[k] = d
    return out


def steps():
    print("| size | it | gap | direct | best matrix-free (track 2) | HODLR tol | products | PCG its pred+corr | combo builds (peel+PCG) | combo / direct | combo / track 2 | reuse R to tie track 2 | nested-basis lower bound (builds) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    rows = []
    for (tag, it), d in sorted(load_steps().items(), key=lambda kv: (TAGS[kv[0][0]], kv[0][1])):
        dc = direct_cost(tag)
        t2 = track2_best(tag, it)
        bcpu = d["build_cpu_s"]
        best = None
        for r in d["rows"]:
            if "pred" not in r or r["pred"]["op"] is None or r["corr"]["op"] is None:
                continue
            ap = (r.get("t_apply", 0.0) / bcpu) if bcpu else 0.0
            kk = r["pred"]["op"] + r["corr"]["op"]
            fac = (r["t_factor"] / bcpu) if bcpu else 0.0
            construct = (r["products"] + d["scale_products"]) * MVB + fac
            it_cost = kk * (MV1 + ap)
            tot = construct + it_cost
            if best is None or tot < best[0]:
                best = (tot, r, kk, construct, it_cost)
        if best is None:
            rows.append((tag, it, d["gap"], dc, t2, None))
            print(f"| {TAGS[tag]} | {it} | {d['gap']:.0e} | {dc:.2f} | " + (f"{t2[0]:.1f} ({t2[1]})" if t2 else "n/a") + " | no tolerance converged (cap 400) | | | | | | | |")
            continue
        tot, r, kk, construct, it_cost = best
        rt = ""
        if t2:
            gain = t2[0] - it_cost
            rt = f"{construct / gain:.0f}" if gain > 0 else "never"
        nb = (1.6 * r["top_rank"] + 10) * MVB + it_cost
        print(f"| {TAGS[tag]} | {it} | {d['gap']:.0e} | {dc:.2f} | " + (f"{t2[0]:.1f} ({t2[1]})" if t2 else "n/a") +
              f" | {r['tol']:g} | {r['products'] + d['scale_products']} | {kk} | {tot:.0f} | {tot / dc:.0f}x | " + (f"{tot / t2[0]:.1f}x" if t2 else "n/a") + f" | {rt} | {nb:.0f} |")
        rows.append((tag, it, d["gap"], dc, t2, tot))


def e2e():
    print("| run | iterations | PCG M v | batched products | builds per step (CPU) | capped solves | fallbacks | certified | vs control |")
    print("|---|---|---|---|---|---|---|---|---|")
    ctl = {"L1": 3.810093995851355, "L0p5": 1.6465721695587446}
    for dd in sorted(glob.glob(os.path.join(HERE, "data", "e2e", "*"))):
        if not os.path.isdir(dd):
            continue
        rp = os.path.join(dd, "mf_report.json")
        if not os.path.exists(rp):
            continue
        j = json.load(open(rp))
        its = j["iters"]
        n = len(its)
        mv = sum(s["iters"] for it in its for s in it["solves"])
        pb = sum(it["prec"]["mv_batch"] for it in its)
        capped = sum(0 if s["reached"] else 1 for it in its for s in it["solves"])
        fb = sum(1 for it in its if "FAILED" in (it["prec"]["desc"] or ""))
        builds = (mv * MV1 + pb * MVB) / max(n, 1)
        cert = "n/a"
        vs = ""
        cp = os.path.join(dd, "cert-sparse.json")
        if os.path.exists(cp):
            c = json.load(open(cp))
            cert = f"{c['certified_physical_bound']:.12g}"
            tag = os.path.basename(dd).split("-")[0]
            if tag in ctl:
                vs = f"{(c['certified_physical_bound'] - ctl[tag]) / ctl[tag]:+.1e} rel"
        print(f"| {os.path.basename(dd)} | {n} | {mv} | {pb} | {builds:.0f} | {capped} | {fb} | {cert} | {vs} |")


if __name__ == "__main__":
    w = sys.argv[1] if len(sys.argv) > 1 else "all"
    if w in ("steps", "all"):
        steps()
    if w in ("e2e", "all"):
        print()
        e2e()
