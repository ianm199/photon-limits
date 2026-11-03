#!/usr/bin/env bash
# cert_loop.sh RUN_DIR L_CELLS IMCHI : certify the newest GCD checkpoint (d_<tag>.npy + ckpt_<tag>.json),
# then the final d.npy. Skips checkpoints superseded while a proof ran. MARGIN (default 1e-6) is the
# relative raise of y_m above the GCD dual value.
# Writes RUN_DIR/certs/<tag>/{spec.json,y.npy,cert.json,cert.log,cert.err,time.txt}; one line per proof in RUN_DIR/certs.jsonl.
D=$1; LC=$2; IM=$3; MARGIN=${MARGIN:-1e-6}
CERT=/workspace/src/certifier/target/release/certify
certify_one() {
  local tag=$1 res=$2 dfile=$3 C=$D/certs/$1
  mkdir -p $C
  RES_FILE=$res D_FILE=$dfile /workspace/dv/bin/python /workspace/in/make_spec_and_y.py $LC $IM $D $C 1e11 $MARGIN > $C/convert.log 2>&1
  /usr/bin/time -f "%e %M" $CERT sparse-ldos --spec $C/spec.json --y $C/y.npy --out $C/cert.json --threads 8 --verbose 1 > $C/cert.log 2> $C/cert.err
  tail -n1 $C/cert.err > $C/time.txt
  /workspace/dv/bin/python -c "
import json; d=json.load(open('$C/cert.json')); t=open('$C/time.txt').read().split()[-2:]; c=json.load(open('$C/convert.json'))
print(json.dumps(dict(tag='$tag', eta_gcd=c['eta_gcd'], margin=c['margin'], status=d['status'], certified=d.get('certified_physical_bound'), correction=d['correction']['applied'], shift=d.get('shift'), proof_error=d.get('proof_error_bound'), cert_s=float(t[0]), cert_rss_gb=int(t[1])/2**20)))" >> $D/certs.jsonl
}
while true; do
  if [ -f $D/result.json ] && [ ! -f $D/certs/final/cert.json ]; then certify_one final $D/result.json $D/d.npy; break; fi
  newest=$(ls $D/ckpt_*.json 2>/dev/null | sort | tail -n1)
  if [ -n "$newest" ]; then
    tag=$(basename $newest .json); tag=${tag#ckpt_}
    [ -f $D/certs/$tag/cert.json ] || certify_one $tag $newest $D/d_$tag.npy
  fi
  sleep 30
done
