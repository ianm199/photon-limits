#!/bin/bash
# margins.sh RUN_DIR IT MARGIN... : on the pod. Certifies checkpoint IT of a 10λ fast.py run once per margin, in parallel.
cd /workspace; D=$1 IT=$2; shift 2
C=$D-ckpt$IT; mkdir -p $C; cp $(printf '%s/d_it%04d.npy' $D $IT) $C/d.npy
/workspace/dv/bin/python - $D $IT $C <<'PY'
import json, sys
D, it, C = sys.argv[1], int(sys.argv[2]), sys.argv[3]
rows = [json.loads(l) for l in open(D + "/trace.jsonl")]
r = [x for x in rows if x.get("phase") == "gcd" and x["it"] == it][-1]
json.dump(dict(L=10.0, imchi=0.01, vac=rows[0]["vac"], eta=r["eta"], best_eta=r["eta"], wall=r["wall"],
               note=f"checkpoint d_it{it:04d}.npy of {D.split('/')[-1]}"), open(C + "/result.json", "w"))
PY
for m in "$@"; do
  MARGIN=$m TAG=m$m CERT_THREADS=2 CERT_TIMEOUT=1500 nice -n 10 bash in/gcd/calib_cert.sh $C 400 1e-2 final > /dev/null 2>&1 &
done
wait
