#!/usr/bin/env bash
# Null-space polish + certification for each (instance, dual, csdp primal) row; prints a TSV line per row.
# Usage: rmath/sf_table.sh INSTANCE_BASE Y_FILE CSDP_SOL TAG
set -eu
I=$1; Y=$2; X=$3; TAG=$4
OUT=rmath/results/sf/$TAG
builder/env.sh python3 rmath/null_polish.py --sdpa $I.dat-s --meta $I.json --y $Y --X $X --margin ${MARGIN:-1e-10} --out $OUT.npy > $OUT.json
certifier/bin/certify --sdpa $I.dat-s --meta $I.json --y $OUT.npy --out $OUT.cert.json > /dev/null
builder/env.sh python3 - "$OUT" "$Y" "$I" <<'PY'
import json, sys, os
o, y, inst = sys.argv[1:4]
p = json.load(open(o + ".json")); c = json.load(open(o + ".cert.json"))
old = os.path.join(os.path.dirname(y), "certificate.json")
oldb = json.load(open(old))["certified_physical_bound"] if os.path.exists(old) else None
s = p.get("scale", 1.0)
tr = p.get("trace_X_star_by_block", {})
print("\t".join(str(v) for v in [os.path.basename(o), p["delta"], tr.get("1"), p["identity_direction_R"],
      p["cost_cTy"] * float(s), p["identity_direction_cost_R_delta"] * float(s), c["status"], c["correction"]["applied"],
      c["certified_physical_bound"], oldb, c["blocks"][0]["proof_slack"], c["blocks"][0]["lambda_min_lower_bound"]]))
PY
