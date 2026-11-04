"""speccheck.py SPEC... : each sparse-ldos spec agrees with its field instance JSON (sizes, material, normalization, rho_vac, sense)."""
import json, sys
bad = 0
for sp in sys.argv[1:]:
    s = json.load(open(sp)); i = json.load(open(sp.replace(".sparse-spec.json", ".json")))
    chk = {
        "n_px": s["n_px"] == i["N"],
        "chi": abs(s["chi"]["re"] - i["chi"]["re"]) == 0 and abs(s["chi"]["im"] - i["chi"]["im"]) == 0,
        "rho_vac": abs(s["rho_vac"] - i["rho_vac"]) <= 1e-15 * abs(i["rho_vac"]),
        "normalization": all(s["normalization"][k] == i["normalization"][k] for k in ("w_re", "w_im", "kappa")),
        "sense": s["sense"] == i["sense"],
    }
    ok = all(chk.values()); bad += not ok
    print(f"{'ok ' if ok else 'BAD'} {sp.split('/')[-1]:44s} n_px {s['n_px']:7d} kappa {s['normalization']['kappa']:<12.6g} "
          f"rho_vac {s['rho_vac']:.6f} {'' if ok else [k for k, v in chk.items() if not v]}")
sys.exit(1 if bad else 0)
