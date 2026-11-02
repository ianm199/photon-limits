"""Bound SDP (max eta) for the LDOS family with a given constraint set.
Usage: python3 rmath/bound_sets.py --L-cells 20 --imchi 1e-4 --sets base,nc --workdir DIR [--threads 4]"""
import argparse, json, time
import ldos_qc as L

ap = argparse.ArgumentParser()
ap.add_argument("--L-cells", type=int, required=True)
ap.add_argument("--imchi", type=float, required=True)
ap.add_argument("--sets", required=True)
ap.add_argument("--workdir", required=True)
ap.add_argument("--threads", type=int, default=4)
a = ap.parse_args()
t0 = time.time()
prob, chi = L.build(a.L_cells, a.imchi)
cons = L.constraints(prob, chi, tuple(a.sets.split(",")))
b = L.bound_sdp(prob, chi, cons, a.workdir, a.threads)
print(json.dumps(dict(L_cells=a.L_cells, imchi=a.imchi, sets=a.sets, eta_primal=b["eta_primal"], eta_dual=b["eta_dual"],
                      seconds=round(time.time() - t0, 1))))
