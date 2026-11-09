#!/usr/bin/env bash
# lowloss_cert.sh RUN_DIR L_CELLS IMCHI : runs on the pod beside a gcd/fast.py run. Certifies the newest
# checkpoint d_itNNNN.npy (skipping any superseded while a proof ran), then, once RUN_DIR/SOLVED exists,
# the final d.npy and the best d_best.npy, and touches RUN_DIR/DONE. Each dual is tried at y_m margin
# MARGIN (default 1e-6) and, if refused, at MARGIN2 (default 1e-4); the final and best fields at both. One line per proof in certs.jsonl:
# the shift sigma and proof error of the proven shift, or of the refused shift with the largest margin.
D=$1 LC=$2 IM=$3; MARGIN=${MARGIN:-1e-6}; MARGIN2=${MARGIN2:-1e-4}; TH=${CERT_THREADS:-8}
W=/workspace; CERT=$W/src/certifier/target/release/certify; PY=$W/dv/bin/python
certify_one() {  # tag res.json d.npy margin
  local C=$D/certs/$1-m$4
  mkdir -p $C
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RES_FILE=$2 D_FILE=$3 $PY $W/in/make_spec_and_y.py $LC $IM $D $C 1e11 $4 > $C/convert.log 2>&1
  /usr/bin/time -f "%e %M" -o $C/time.txt timeout ${CERT_TIMEOUT:-1500} $CERT sparse-ldos --spec $C/spec.json --y $C/y.npy \
    --out $C/cert.json --threads $TH > $C/cert.log 2> $C/cert.err
  rm -f $C/spec.json
  $PY - $C $1 $4 >> $D/certs.jsonl <<'PY'
import json, sys
C, tag, margin = sys.argv[1:]
c = json.load(open(C + "/convert.json"))
t = open(C + "/time.txt").read().split("\n")[-2].split()
try: d = json.load(open(C + "/cert.json"))
except Exception as e: d = {"status": "no cert.json: " + str(e)}
pr = d.get("corrected_proof") or d.get("proof") or {}
sh = pr.get("shifts", [])
pick = [s for s in sh if s.get("proven")] or sorted(sh, key=lambda s: -s.get("margin", 0))
s = pick[0] if pick else {}
print(json.dumps(dict(tag=tag, margin_ym=float(margin), eta_gcd=c["eta_gcd"], status=d.get("status"),
    certified=d.get("certified_physical_bound"), correction=(d.get("correction") or {}).get("applied"),
    sigma=s.get("sigma"), error_bound=s.get("error_bound"), proof_margin=s.get("margin"), beta=s.get("beta"),
    assembly_error=s.get("assembly_error"), residual=s.get("residual"), saddle=pr.get("saddle_size"),
    objective_increase=(d.get("correction") or {}).get("objective_increase"),
    inertia_excess=(d.get("proof") or {}).get("inertia_excess"),
    cert_s=float(t[0]), cert_rss_gb=int(t[1]) / 2**20)))
PY
  tail -n1 $D/certs.jsonl | grep -q '"status": "certified"'
}
certify() {  # tag res.json d.npy [both]: with "both", MARGIN2 runs even when MARGIN certified
  certify_one $1 $2 $3 $MARGIN; local ok=$?
  [ $ok -ne 0 ] || [ "${4:-}" = both ] && certify_one $1 $2 $3 $MARGIN2
  return 0
}
ckpt_res() {  # tag -> res json built from the trace line of that iteration
  $PY - $D $1 <<'PY'
import json, sys
D, tag = sys.argv[1:]; it = int(tag[2:])
for line in open(D + "/trace.jsonl"):
    r = json.loads(line)
    if r.get("phase") == "gcd" and r["it"] == it:
        json.dump(dict(eta=r["eta"], vac=r["dual"] / r["eta"], it=it), open(f"{D}/ckpt_{tag}.json", "w"))
PY
}
while true; do
  if [ -f $D/SOLVED ]; then
    [ -f $D/result.json ] || { touch $D/DONE; exit 0; }
    certify final $D/result.json $D/d.npy both
    $PY -c "import json; r=json.load(open('$D/result.json')); r['eta']=r['best_eta']; json.dump(r, open('$D/res_best.json','w'))"
    [ -f $D/d_best.npy ] && certify best $D/res_best.json $D/d_best.npy both
    touch $D/DONE; exit 0
  fi
  newest=$(ls $D/d_it*.npy 2>/dev/null | sort | tail -n1)
  if [ -n "$newest" ]; then
    tag=$(basename $newest .npy); tag=${tag#d_}
    if [ ! -d $D/certs/$tag-m$MARGIN ]; then ckpt_res $tag; certify $tag $D/ckpt_$tag.json $newest; fi
  fi
  sleep 20
done
