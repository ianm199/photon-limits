"""Prints the markdown tables of README.md from data/: runs, certificates, controls, costs, spectra.

  completion/run.sh research/schur-lab/summarize.py
"""
import glob
import json
import os

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
TAGS = ["L0p5", "L1", "L1p5", "L2"]


def j(p):
    try:
        return json.load(open(os.path.join(D, p)))
    except FileNotFoundError:
        return None


print("| run | N | iterations | saved iterations | dual (raw) | certified bound | control bound | chunks |")
print("|---|---|---|---|---|---|---|---|")
for t in TAGS:
    r, c, s = j(f"{t}/result.json"), j(f"{t}/cert-sparse.json"), j(f"{t}/saver.json")
    if not r:
        continue
    cc = j(f"{t}-control/cert-sparse.json")
    ch = sum(1 for _ in open(os.path.join(D, f"{t}.progress"))) - 1 if os.path.exists(os.path.join(D, f"{t}.progress")) else 1
    saved = ", ".join(f"{k}" for k in s["saved"])
    print(f"| {t} | {r['N']} | {r['iters']} | {saved} | {r['eta_dual_raw']:.12f} | {c['certified_physical_bound']:.12f} | "
          f"{cc['certified_physical_bound']:.12f} | {ch} |" if c and cc else
          f"| {t} | {r['N']} | {r['iters']} | {saved} | {r['eta_dual_raw']:.12f} | {c['certified_physical_bound']:.12f} | - | {ch} |" if c else
          f"| {t} | {r['N']} | {r['iters']} | {saved} | {r['eta_dual_raw']:.12f} | - | - | {ch} |")
print()
print("CPU seconds, one thread")
print("| size | it | build M | Cholesky of M | M v | M V per vector (k=8) | M v / build | M V per vector / build | CG iters per solve to break even |")
print("|---|---|---|---|---|---|---|---|---|")
for f in sorted(glob.glob(os.path.join(D, "cost_*.json"))):
    c = json.load(open(f))
    if "build_M_cpu_s" not in c:
        continue
    print(f"| {c['size']} | {c['it']} | {c['build_M_cpu_s']:.3g} | {c['chol_M_cpu_s']:.3g} | {c['apply_M_cpu_s']:.3g} | "
          f"{c['apply_M_multi8_per_vec_cpu_s']:.3g} | {c['ratio_apply_over_build_cpu']:.2f} | {c['ratio_multi8_per_vec_over_build_cpu']:.2f} | "
          f"{c['breakeven_cg_iters_per_solve_cpu']:.1f} |")
print()
print("| size | it | roles | cond(M) | cond after Jacobi | CG iters to 1e-8 | Jacobi-PCG iters |")
print("|---|---|---|---|---|---|---|")
for t in TAGS:
    sp = j(f"spectra_{t}.json")
    for it, r in (sp or {}).items():
        ge = lambda k, v: (f">{v}" if r[k + "_rel_res"] > 1e-8 else str(v))
        print(f"| {t} | {it} | {','.join(r['roles'])} | {r.get('cond', float('nan')):.2g} | {r.get('cond_jacobi', float('nan')):.2g} | "
              f"{ge('cg', r['cg_iters'])} | {ge('pcg_jacobi', r['pcg_jacobi_iters'])} |")
