"""Time and memory per Newton step at 4λ, 7λ (mirror) and 10λ (mirror): matrix-free against building M.

  completion/run.sh research/schur-lab/mf_project.py [--mv-1l MVSTEP] [--p EXPONENT]

Inputs: M v per Newton step c(1λ) measured in the best end-to-end run at 1λ (data/mf/e2e/L1-*/mf_report.json),
its growth exponent p with size from the PCG tables (c ~ L^p), and the cost model below.

CPU model (one thread, measured by bench_cost.py): build 1, M v 0.14, Cholesky of M gamma(L) builds, gamma
= 0.145 (1.5λ) times (L / 1.5)^2 because the Cholesky is m^3 ~ L^6 and the build is L^4.

GPU model (one H100, measured at 4λ without mirror, docs/overnight-2026-11-03.md): Schur build 6.0 s,
one S-solve plus one X̂-solve per column over n columns (an M v) about 4 s (the predictor pass of 3 S-solves and 2 X̂-solves took 10.0 s, the corrector pass 5.3 s, so 4 s is the generous end), Schur Cholesky 2.0 s.
Scaling to 7λ with mirror: solves and passes n * nnz(L) x 10.1 and half of that for the mirror (x 5.05); the
Cholesky m^3 x 28.7 with a factor 8 fewer flops for the mirror (x 3.6). 10λ mirror from 7λ: n goes from
78,401 to 160,001, so solves x (160001/78401)^2 = 4.2 and the Cholesky x 8.5.
"""
import argparse
import glob
import json
import os

import numpy as np

import mf_lib as L

# H100, 4λ, no mirror (seconds)
GPU4 = dict(build=6.0, mv=4.0, chol=2.0)


def gpu_times(Lam):
    if Lam == 4:
        return dict(GPU4)
    f7 = dict(build=GPU4["build"] * 5.05, mv=GPU4["mv"] * 5.05, chol=GPU4["chol"] * 3.6)       # 7λ mirror
    if Lam == 7:
        return f7
    r = (160001 / 78401) ** 2
    return dict(build=f7["build"] * r, mv=f7["mv"] * r, chol=f7["chol"] * (160001 / 78401) ** 3)  # 10λ mirror


def n_of(Lam):
    return 40 * Lam * 40 * Lam + 1


def schur_gb(Lam, mirror):
    m = 2 * (40 * Lam) ** 2 + 1
    if mirror:
        m = m / 2
    return 8 * m * m / 1e9


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mv-1l", type=float, default=None, help="M v per Newton step at 1λ (default: best end-to-end run found)")
    a = ap.parse_args()
    best = None
    for d in glob.glob(os.path.join(L.MFDIR, "e2e", "L1-*")):
        rp = os.path.join(d, "mf_report.json")
        if os.path.exists(rp) and os.path.exists(os.path.join(d, "cert-sparse.json")):
            j = json.load(open(rp))
            c = j["totals"]["mv"] / len(j["iters"]) + (L.MVB_OVER_BUILD / L.MV_OVER_BUILD) * j["totals"]["mv_batch"] / len(j["iters"])
            print(f"1λ run {os.path.basename(d)}: {c:.1f} M v per step (sketch vectors counted at 0.09/0.14)")
            if best is None or c < best:
                best = c
    c1 = a.mv_1l or best
    print(f"\nc(1λ) = {c1} M v per Newton step; growth c ~ L^p with p = 0 (no growth), 1 (early and mid path) and 2 (late path, "
          f"measured slope 2 to 3)\n")
    print("| λ | direct step, builds (CPU) | matrix-free step, builds (CPU) p=0 / 1 / 2 | break-even M v per step (CPU) "
          "| direct step, s (H100) | matrix-free step, s (H100) p=0 / 1 / 2 | break-even M v per step (GPU) |")
    print("|---|---|---|---|---|---|---|")
    for Lam in (1, 1.5, 4, 7, 10):
        gam = 0.145 * (Lam / 1.5) ** 2
        direct = 1 + gam
        cs = [c1 * Lam ** q for q in (0, 1, 2)]
        row = f"| {Lam} | {direct:.2f} | " + " / ".join(f"{0.14 * c:.0f}" for c in cs) + f" | {direct / 0.14:.1f} |"
        if Lam >= 4:
            g = gpu_times(Lam)
            row += f" {g['build'] + g['chol']:.0f} | " + " / ".join(f"{g['mv'] * c:,.0f}" for c in cs) + f" | {(g['build'] + g['chol']) / g['mv']:.1f} |"
        else:
            row += " | | |"
        print(row)
    print("\n| λ | Schur matrix (GB, full) | Schur matrix (GB, mirror) | matrix-free resident GB (4 copies of the 164 per row E' data + 8 buffers n x 512 complex) |")
    print("|---|---|---|---|")
    for Lam in (4, 7, 10):
        n = n_of(Lam)
        ws = 8 * n * 512 * 16 / 1e9
        print(f"| {Lam} | {schur_gb(Lam, False):.0f} | {schur_gb(Lam, True):.1f} | {ws + 0.0105 * n / 1e3:.1f} |")


if __name__ == "__main__":
    main()
