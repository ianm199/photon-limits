"""Projection of the combination (matrix-free HODLR + PCG) to 4, 7 and 10 lambda, from step_*.json and the end-to-end runs.

    completion/run.sh research/schur-lab/combo/project.py [E2E_RUN_DIR_NAME]
Cost model of research/schur-lab/mf_project.py (CPU builds; H100 seconds). A product (batched vector) and a single M v both cost
one M v: 0.14 build on CPU (0.09 batched), 0.65 build on an H100 (4 s against 6 s at 4 lambda).
"""
import glob, json, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.join(HERE, "..")
sys.path.insert(0, LAB)
import mf_project as P  # noqa: E402

TAGLAM = {"L0p5": 0.5, "L1": 1.0, "L1p5": 1.5, "L2": 2.0}


from summary import load_steps  # noqa: E402


def fit_products(steps):
    """products and top rank against lambda at fixed tolerance, for the early, mid and late saved iterations."""
    phases = {"early": {"L0p5": 1, "L1": 1, "L1p5": 1, "L2": 1}, "mid": {"L0p5": 20, "L1": 20, "L1p5": 20, "L2": 25},
              "late (gap<1e-2)": {"L0p5": 47, "L1": 48, "L1p5": 57, "L2": 44}}
    print("| phase | tol | products at 0.5 / 1 / 1.5 / 2 lambda | slope 1 to 1.5 | slope 1 to 2 | top rank 0.5 / 1 / 1.5 / 2 |")
    print("|---|---|---|---|---|---|")
    res = {}
    for ph, its in phases.items():
        for tol in (1e-4, 1e-6, 1e-10):
            pr, tr = {}, {}
            for tag, it in its.items():
                d = steps.get((tag, it))
                if not d:
                    continue
                for r in d["rows"]:
                    if abs(r["tol"] - tol) < 1e-15 * 10:
                        pr[TAGLAM[tag]], tr[TAGLAM[tag]] = r["products"], r["top_rank"]
            if 1.0 not in pr:
                continue
            s15 = np.log(pr[1.5] / pr[1.0]) / np.log(1.5) if 1.5 in pr else float("nan")
            s2 = np.log(pr[2.0] / pr[1.0]) / np.log(2.0) if 2.0 in pr else float("nan")
            res[(ph, tol)] = (s15, s2)
            print(f"| {ph} | {tol:g} | " + " / ".join(str(pr.get(x, "-")) for x in (0.5, 1.0, 1.5, 2.0)) + f" | {s15:.2f} | {s2:.2f} | " +
                  " / ".join(str(tr.get(x, "-")) for x in (0.5, 1.0, 1.5, 2.0)) + " |")
    return res


def fit_iterations(steps):
    """PCG iterations (pred+corr, rule op) at fixed tolerance against lambda: how the preconditioned solve grows with size."""
    phases = {"early": {"L0p5": 1, "L1": 1, "L1p5": 1, "L2": 1}, "mid": {"L0p5": 20, "L1": 20, "L1p5": 20, "L2": 25},
              "late (gap<1e-2)": {"L0p5": 47, "L1": 48, "L1p5": 57, "L2": 44}}
    print("| phase | tol | pred+corr iterations at 0.5 / 1 / 1.5 / 2 lambda |")
    print("|---|---|---|")
    for ph, its in phases.items():
        for tol in (1e-4, 1e-6, 1e-8):
            cells = []
            for tag in ("L0p5", "L1", "L1p5", "L2"):
                d = steps.get((tag, its[tag]))
                v = "-"
                if d:
                    for r in d["rows"]:
                        if abs(r["tol"] - tol) < tol * 1e-6 and r.get("pred") and r["pred"]["op"] is not None and r["corr"]["op"] is not None:
                            v = str(r["pred"]["op"] + r["corr"]["op"])
                        elif abs(r["tol"] - tol) < tol * 1e-6:
                            v = "fail"
                cells.append(v)
            print(f"| {ph} | {tol:g} | " + " / ".join(cells) + " |")


def memory(steps):
    """HODLR storage (fraction of the dense Schur matrix) at mid iterations against lambda, projected to 4, 7, 10 lambda."""
    mid = {"L1": 20, "L1p5": 20, "L2": 25}
    print("| tol | frac at 1 / 1.5 / 2 lambda (mid) | slope | 4 lambda GB (of 21) | 7 lambda mirror GB (of 49) | 10 lambda mirror GB (of 205) |")
    print("|---|---|---|---|---|---|")
    for tol in (1e-4, 1e-6, 1e-8, 1e-10):
        xs, ys = [], []
        for tag, it in mid.items():
            d = steps.get((tag, it))
            if not d:
                continue
            for r in d["rows"]:
                if abs(r["tol"] - tol) < tol * 1e-6:
                    xs.append(TAGLAM[tag]); ys.append(r["frac"])
        if len(xs) < 2:
            continue
        sl = np.polyfit(np.log(xs), np.log(ys), 1)
        f = lambda lam: float(np.exp(sl[1]) * lam ** sl[0])
        gb = [f(l) * P.schur_gb(l, mir) for l, mir in ((4, False), (7, True), (10, True))]
        print(f"| {tol:g} | " + " / ".join(f"{y:.2f}" for y in ys) + f" | {sl[0]:.2f} | " + " | ".join(f"{g:.1f}" for g in gb) + " |")


def run_totals(name):
    j = json.load(open(os.path.join(HERE, "data", "e2e", name, "mf_report.json")))
    its = j["iters"]
    n = len(its)
    mv = sum(s["iters"] for it in its for s in it["solves"])
    pb = sum(it["prec"]["mv_batch"] for it in its)
    tops = []
    for it in its:
        m = re.search(r"top=(\d+)", it["prec"]["desc"] or "")
        if m:
            tops.append(int(m.group(1)))
    nb = np.mean([1.6 * t + 10 for t in tops]) if tops else float("nan")
    return dict(n=n, mv_step=mv / n, prod_step=pb / n, nb_step=nb)


def project(t, a, b):
    """Per step at lambda: products P1 L^a, PCG iterations I1 L^b (a, b exponents)."""
    print(f"products per step at 1 lambda: {t['prod_step']:.0f}; PCG M v per step: {t['mv_step']:.1f}; nested-basis lower bound on products: {t['nb_step']:.0f}")
    print(f"exponents: products L^{a}, iterations L^{b}\n")
    print("| lambda | direct (builds CPU) | combo (builds CPU) | combo/direct | direct (s, H100) | combo (s, H100) | combo/direct | nested-basis bound (s, H100) |")
    print("|---|---|---|---|---|---|---|---|")
    for lam in (1, 1.5, 4, 7, 10):
        gam = 0.145 * (lam / 1.5) ** 2
        direct = 1 + gam
        prod = t["prod_step"] * lam ** a
        iters = t["mv_step"] * lam ** b
        nbp = t["nb_step"] * lam ** a
        cpu = prod * P.L.MVB_OVER_BUILD + iters * P.L.MV_OVER_BUILD
        row = f"| {lam} | {direct:.2f} | {cpu:,.0f} | {cpu / direct:,.0f}x |"
        if lam >= 4:
            g = P.gpu_times(lam)
            dg = g["build"] + g["chol"]
            gs = (prod + iters) * g["mv"]
            row += f" {dg:.0f} | {gs:,.0f} | {gs / dg:,.0f}x | {(nbp + iters) * g['mv']:,.0f} |"
        else:
            row += "  |  |  |  |"
        print(row)


if __name__ == "__main__":
    steps = load_steps()
    fit_products(steps)
    print()
    fit_iterations(steps)
    print()
    memory(steps)
    print()
    names = sys.argv[1:] or [os.path.basename(d) for d in sorted(glob.glob(os.path.join(HERE, "data", "e2e", "L1-*"))) if os.path.exists(os.path.join(d, "cert-sparse.json"))]
    for nm in names:
        t = run_totals(nm)
        print(f"== {nm}")
        for a, b in ((1.3, 0.0), (1.5, 1.0), (1.8, 2.0)):
            project(t, a, b)
            print()
