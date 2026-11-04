"""Tables of the matrix-free study (track 2) from data/mf/*.json and data/mf/e2e/*.

  completion/run.sh research/schur-lab/mf_report.py

Cost unit: one build of M. One M v is 0.14 of a build on one CPU thread (0.09 per vector in a batch of 8),
bench_cost.py. A direct Newton step costs one build plus one Cholesky of M (0.05 to 0.23 of a build,
bench_cost.py) and two back-solves. A matrix-free step costs 0.14 times its total M v count, plus the
preconditioner set-up. "op" is the stopping rule of the end-to-end runs (mf_solve.py): infeasibility
keeps contracting (||r|| <= 0.1 pinf (1 + ||b0||), floor 1e-8, at most 1e-3 ||b||).
"""
import glob
import json
import os

import numpy as np

import mf_lib as L

MV = L.MV_OVER_BUILD
MVB = L.MVB_OVER_BUILD
CHOL = {"L0p5": 0.05, "L1": 0.22, "L1p5": 0.145, "L2": 0.2}      # Cholesky of M over a build, bench_cost.py (2λ assumed)


def load(name):
    p = os.path.join(L.MFDIR, name)
    return json.load(open(p)) if os.path.exists(p) else {}


def fmt(v):
    return "NC" if v is None else str(v)


def table_iterations(tag, rule="op", which="corr"):
    d = load(f"pcg_{tag}.json")
    if not d:
        return
    precs = []
    for rec in d.values():
        for k in rec["runs"]:
            if k not in precs:
                precs.append(k)
    print(f"\n### PCG iterations, {tag}, {which} right side, rule {rule} (NC: target not reached in the cap)\n")
    print("| it | role | gap | pinf | " + " | ".join(precs) + " |")
    print("|---|---|---|---|" + "---|" * len(precs))
    for it, rec in d.items():
        row = []
        for p in precs:
            r = rec["runs"].get(p, {}).get(which)
            row.append("" if r is None else fmt(r["iters"].get(rule, r["iters"].get("ipm1e-3"))))
        print(f"| {it} | {','.join(rec['roles'])} | {rec['gap']:.1e} | {rec['pinf']:.1e} | " + " | ".join(row) + " |")


def table_spectra():
    print("\n### Spectrum of M and of its Jacobi scaling\n")
    print("| size | it | role | cond M | cond Jacobi | cond Jacobi after removing the top 9 | top 25 | bottom 25 | both 25 |")
    print("|---|---|---|---|---|---|---|---|---|")
    for tag in ("L0p5", "L1", "L1p5", "L2"):
        o = load(f"oracle_{tag}.json")
        sp = load(f"../spectra_{tag}.json")
        for it, r in o.items():
            t, b, bo = r["cond_after_removing_top_k"], r["cond_after_removing_bottom_k"], r["cond_after_removing_both_k"]
            if r["cond"] == r["cond_jacobi"] and it in sp:          # run with --skip-m: take cond M from spectra.py
                r = dict(r, cond=sp[it]["cond"])
            print(f"| {tag} | {it} | {','.join(r['roles'])} | {r['cond']:.1e} | {r['cond_jacobi']:.1e} | {t.get('9', 0):.1e} | "
                  f"{t.get('25', 0):.1e} | {b.get('25', 0):.1e} | {bo.get('25', 0):.1e} |")


SIZES = (("L0p5", 0.5), ("L1", 1.0), ("L1p5", 1.5), ("L2", 2.0))
STAGE = [("early", lambda r: r == ["it=1"]), ("mid", lambda r: any(x.startswith("it=") and x != "it=1" for x in r)),
         ("gap<0.5", lambda r: "gap<0.5" in r), ("gap<0.01", lambda r: "gap<0.01" in r),
         ("gap<1e-6", lambda r: "gap<1e-06" in r or "gap<1e-6" in r), ("final", lambda r: r == ["final"])]


def table_growth(rule="rel8", precs=("diag", "nys50q1", "struct4")):
    print(f"\n### PCG iterations (corrector, rule {rule}) against size at the same stage of the path, with the log-log slope in L\n")
    print("| stage | prec | " + " | ".join(f"{lam:g}λ" for _, lam in SIZES) + " | slope p (iterations ~ L^p) |")
    print("|---|---|" + "---|" * (len(SIZES) + 1))
    data = {tag: load(f"pcg_{tag}.json") for tag, _ in SIZES}
    for st, pred in STAGE:
        for pr in precs:
            vals = []
            for tag, lam in SIZES:
                v = None
                for it, rec in data[tag].items():
                    if pred(rec["roles"]) and pr in rec["runs"]:
                        v = rec["runs"][pr]["corr"]["iters"].get(rule)
                        break
                vals.append(v)
            pts = [(lam, v) for (tag, lam), v in zip(SIZES, vals) if v]
            slope = ""
            if len(pts) >= 2:
                x, y = np.log([a for a, _ in pts]), np.log([b for _, b in pts])
                slope = f"{np.polyfit(x, y, 1)[0]:.2f}"
            print(f"| {st} | {pr} | " + " | ".join(fmt(v) for v in vals) + f" | {slope} |")


def table_cost(rule="op"):
    print(f"\n### Cost of the predictor and corrector solves of one Newton step, in builds of M (rule {rule}; "
          "0.14 per M v, 0.09 per sketch vector; predictor taken equal to corrector where not run; refinement solves not counted)\n")
    PR = ("diag", "nys50q1", "nys200", "struct3", "struct4", "struct6")
    print("| size | it | role | direct (build + Cholesky) | " + " | ".join(PR) + " |")
    print("|---|---|---|---|" + "---|" * len(PR))
    for tag, lam in SIZES:
        d = load(f"pcg_{tag}.json")
        for it, rec in d.items():
            cells = []
            for pr in PR:
                r = rec["runs"].get(pr)
                if r is None:
                    cells.append("")
                    continue
                c = r["corr"]["iters"].get(rule)
                pd = (r.get("pred") or {}).get("iters", {}).get(rule) if "pred" in r else None
                pd = c if pd is None and "pred" not in r else pd
                if c is None or pd is None:
                    cells.append("NC")
                else:
                    cells.append(f"{MV * (c + pd) + MVB * r['build_mv_batch']:.1f}")
            print(f"| {tag} | {it} | {','.join(rec['roles'])} | {1 + CHOL.get(tag, 0.2):.2f} | " + " | ".join(cells) + " |")


def e2e():
    print("\n### End to end (PCG Newton solves inside the dataset solver)\n")
    print("| run | iterations | certified bound | vs control | M v total | M v per step | builds per step (0.14 M v + sketches) | direct builds per step |")
    print("|---|---|---|---|---|---|---|---|")
    ctrl = {}
    for tag in ("L0p5", "L1", "L1p5", "L2"):                  # the dataset run is the control: same solver, direct solves
        p = os.path.join(L.load.DATA, tag, "cert-sparse.json")
        if os.path.exists(p) and os.path.getsize(p):
            ctrl[tag] = json.load(open(p))["certified_physical_bound"]
    for d in sorted(glob.glob(os.path.join(L.MFDIR, "e2e", "*"))):
        if not os.path.isdir(d):
            continue
        name = os.path.basename(d)
        tag = name.split("-")[0]
        res = os.path.join(d, "result.json")
        cert = os.path.join(d, "cert-sparse.json")
        if not os.path.exists(res):
            continue
        its = json.load(open(res)).get("iters")
        cb = json.load(open(cert))["certified_physical_bound"] if os.path.exists(cert) and os.path.getsize(cert) else None
        rep = os.path.join(d, "mf_report.json")
        if os.path.exists(rep):
            t = json.load(open(rep))["totals"]
            mv, mvb = t["mv"], t["mv_batch"]
            steps = len(json.load(open(rep))["iters"])
            per = mv / steps
            bld = (MV * mv + MVB * mvb) / steps
            row = f"{mv} | {per:.0f} | {bld:.1f}"
        else:
            row = "- | - | 1.0 (direct)"
        rel = "" if cb is None or tag not in ctrl else f"{(cb - ctrl[tag]) / ctrl[tag]:+.1e}"
        print(f"| {name} | {its} | {cb} | {rel} | {row} | {1 + CHOL.get(tag, 0.2):.2f} |")


def main():
    table_spectra()
    for tag in ("L0p5", "L1", "L1p5", "L2"):
        for rule in ("op", "rel8"):
            table_iterations(tag, rule)
    table_cost("op")
    table_cost("rel8")
    table_growth("rel8")
    table_growth("op")
    e2e()


if __name__ == "__main__":
    main()
