#!/usr/bin/env bash
# calib_cert.sh RUN_DIR L_CELLS IMCHI final|best : runs on the pod. Converts the run's multiplier field
# (d.npy or d_best.npy) into a sparse-ldos dual and certifies it. MARGIN (default 1e-6) raises y_m above
# the GCD value; KAPPA defaults to 1e11. TAG names the certs/ subdirectory (default: final|best). Appends one line to RUN_DIR/certs.jsonl.
set -uo pipefail
D=$1 LC=$2 IM=$3 WHICH=$4; MARGIN=${MARGIN:-1e-6}; KAPPA=${KAPPA:-1e11}; TH=${CERT_THREADS:-4}
W=/workspace; CERT=$W/src/certifier/target/release/certify; PY=$W/dv/bin/python
[ -f $D/result.json ] || exit 0
C=$D/certs/${TAG:-$WHICH}; mkdir -p $C
if [ $WHICH = best ]; then
  [ -f $D/d_best.npy ] || exit 0
  $PY -c "import json; r=json.load(open('$D/result.json')); r['eta']=r['best_eta']; json.dump(r, open('$C/res.json','w'))"
  RES=$C/res.json DF=$D/d_best.npy
else
  RES=$D/result.json DF=$D/d.npy
fi
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RES_FILE=$RES D_FILE=$DF $PY $W/in/make_spec_and_y.py $LC $IM $D $C $KAPPA $MARGIN > $C/convert.log 2>&1
/usr/bin/time -f "%e %M" -o $C/time.txt timeout ${CERT_TIMEOUT:-900} $CERT sparse-ldos --spec $C/spec.json --y $C/y.npy --out $C/cert.json --threads $TH \
  > $C/cert.log 2> $C/cert.err
rm -f $C/spec.json
$PY -c "
import json; c=json.load(open('$C/convert.json')); t=open('$C/time.txt').read().split('\n')[-2].split()
try: d=json.load(open('$C/cert.json'))
except Exception as e: d={'status': 'no cert.json: '+str(e), 'correction': {'applied': None}}
print(json.dumps(dict(which='${TAG:-$WHICH}', field='$WHICH', eta_gcd=c['eta_gcd'], margin=c['margin'], kappa=c['kappa'], status=d.get('status'),
  certified=d.get('certified_physical_bound'), correction=d.get('correction', {}).get('applied'), shift=d.get('shift'),
  proof_error=d.get('proof_error_bound'), cert_s=float(t[0]), cert_rss_gb=int(t[1])/2**20)))" >> $D/certs.jsonl
