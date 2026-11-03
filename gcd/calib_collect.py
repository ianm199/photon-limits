#!/usr/bin/env python3
"""Collects GCD calibration runs (runs/*-gcdcal-*) into site/data/gcd-calibration.json.

Per run: setup, size, loss, constraint cap, variant, stop reason, iterations, wall time, peak RSS,
phase split, the certified value of the final and best multiplier fields and its gap to the exact
pixel-level ceiling, and the eta-vs-wall trajectory (thinned). Only certified values carry a gap;
an uncertified run reports its GCD value under eta_uncertified.
Usage: calib_collect.py [RUNS_DIR] [OUT_JSON]
"""
import glob, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "runs")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "..", "site", "data", "gcd-calibration.json")
TIGHT = {(1, 1e-2): 3.8100940, (2, 1e-2): 12.693391, (3, 1e-2): 20.694913, (4, 1e-2): 27.601784,
         (1, 1e-4): 4.5733051, (2, 1e-4): 205.11629, (3, 1e-4): 687.16316}


def load_jsonl(p):
    out = []
    if os.path.exists(p):
        for line in open(p):
            try:
                out.append(json.loads(line))
            except ValueError:
                pass
    return out


points = []
for d in sorted(glob.glob(os.path.join(RUNS, "*-gcdcal-*"))):
    rp = os.path.join(d, "result.json")
    if not os.path.exists(rp):
        continue
    r = json.load(open(rp)); cfg = json.load(open(os.path.join(d, "config.json")))
    L = int(round(r["L"])); im = float(r["imchi"]); tight = TIGHT.get((L, im))
    certs = {c["which"]: c for c in load_jsonl(os.path.join(d, "certs.jsonl"))}
    for sub in glob.glob(os.path.join(d, "certs", "*", "cert.json")):  # status of proofs the summary line missed
        w = os.path.basename(os.path.dirname(sub))
        if w not in certs:
            c = json.load(open(sub))
            certs[w] = dict(which=w, status=c.get("status"), certified=c.get("certified_physical_bound"),
                            correction=(c.get("correction") or {}).get("applied"))
    ok = [c for c in certs.values() if c.get("status") == "certified" and c.get("certified") is not None]
    best = min(ok, key=lambda c: c["certified"]) if ok else None
    tr = [t for t in load_jsonl(os.path.join(d, "trace.jsonl")) if t.get("phase") == "gcd"]
    step = max(1, len(tr) // 60)
    traj = [[t["it"], round(t["wall"], 1), t["eta"]] for t in tr[::step]]
    if tr and traj[-1][0] != tr[-1]["it"]:
        traj.append([tr[-1]["it"], round(tr[-1]["wall"], 1), tr[-1]["eta"]])
    st = open(os.path.join(d, "solve_time.txt")).read().split() if os.path.exists(os.path.join(d, "solve_time.txt")) else []
    variant = list(r.get("variant", []))
    if "chain" in cfg:
        variant.append(f'chain-s{cfg["stage"]}')
    p = dict(run=os.path.basename(d), L=L, imchi=im, n_px=r["n_px"], k=r["gcd"]["max_c"], variant=variant,
             chain=cfg.get("chain"), stage=cfg.get("stage"),
             threads=int(cfg.get("threads", 0)), tol=r["gcd"]["tol"], eps=r.get("eps", 0), stop=r["stop"], iters=r["iters"],
             setup_s=r.get("setup_s"), gcd_s=round(r["seconds"] - (r.get("setup_s") or 0), 1), wall_s=r["seconds"],
             peak_rss_gb=round(int(st[1]) / 2**20, 3) if len(st) > 1 else r["peak_rss_gb"], phases=r["phases"], ncall=r["ncall"],
             tight=tight, eta_final_gcd=r["eta"], eta_best_gcd=r.get("best_eta"),
             certified=None if best is None else best["certified"], certified_which=None if best is None else best["which"],
             cert_correction=None if best is None else best["correction"],
             cert_status={k: c.get("status") for k, c in certs.items()}, trajectory=traj)
    if best is not None and tight:
        p["gap_rel"] = best["certified"] / tight - 1
        if best["certified"] < tight * (1 - 1e-7):
            p["BUG_below_tight"] = True
    points.append(p)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
json.dump(dict(schema="gcd-calibration/v1", tight=[dict(L=L, imchi=im, eta=v) for (L, im), v in TIGHT.items()],
               note="certified with certify sparse-ldos (certifier 6478382b); gap_rel = certified / tight - 1",
               points=points), open(OUT, "w"), indent=1)
for p in points:
    g = p.get("gap_rel")
    print(f'{p["run"][17:]:55s} it {p["iters"]:4d} {p["gcd_s"]:7.1f}s {p["peak_rss_gb"]:5.2f}GB cert {p["certified"]} '
          f'gap {"-" if g is None else f"{100*g:.2f}%"} {p["stop"]}{"  BUG" if p.get("BUG_below_tight") else ""}')
