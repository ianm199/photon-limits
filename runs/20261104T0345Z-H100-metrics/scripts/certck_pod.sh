#!/bin/bash
# certck_pod.sh RUN_DIR LCELLS : on the pod. Certifies every checkpoint d_itNNNN.npy of a fast.py run not yet certified
# (in RUN_DIR-ckptNN, MARGIN 1e-4), then the final and best fields once result.json exists. One at a time.
set -u
D=$1 LC=$2; W=/workspace; PY=$W/dv/bin/python
for f in $(ls $D/d_it*.npy 2>/dev/null); do
  it=$(basename $f .npy | sed 's/d_it0*//'); C=$D-ckpt$it
  [ -f $C/certs.jsonl ] && continue
  mkdir -p $C; cp $f $C/d.npy
  $PY - "$D" "$it" "$C" <<'PY'
import json, sys
D, it, C = sys.argv[1], int(sys.argv[2]), sys.argv[3]
rows = [json.loads(l) for l in open(D + "/trace.jsonl")]
cfg = json.load(open(D + "/config.json"))
eta = [r for r in rows if r.get("phase") == "gcd" and r["it"] == it][-1]["eta"]
wall = [r for r in rows if r.get("phase") == "gcd" and r["it"] == it][-1]["wall"]
json.dump(dict(L=cfg["L"], imchi=cfg["imchi"], vac=rows[0]["vac"], eta=eta, best_eta=eta, wall=wall,
               note=f"checkpoint d_it{it:04d}.npy of {D.split('/')[-1]}"), open(C + "/result.json", "w"))
PY
  MARGIN=1e-4 CERT_THREADS=${CERT_THREADS:-6} CERT_TIMEOUT=1800 nice -n 10 bash $W/in/gcd/calib_cert.sh $C $LC 1e-2 final
done
if [ -f $D/result.json ] && [ ! -f $D/certs.jsonl ]; then
  for w in final best; do MARGIN=1e-4 CERT_THREADS=${CERT_THREADS:-6} CERT_TIMEOUT=1800 nice -n 10 bash $W/in/gcd/calib_cert.sh $D $LC 1e-2 $w; done
fi
cat $D-ckpt*/certs.jsonl $D/certs.jsonl 2>/dev/null
