#!/usr/bin/env bash
# cert_local.sh RUN_DIR IMCHI final|best : desktop. Converts a gcd/fast.py run's multiplier field (d.npy or
# d_best.npy) into a sparse-ldos dual with gcd/make_spec_and_y.py (kappa 1e11, margin 1e-6) and certifies it
# with certifier/bin/certify. Appends one line to RUN_DIR/certs.jsonl.
set -uo pipefail
D=$1 IM=$2 WHICH=$3; MARGIN=${MARGIN:-1e-6}; KAPPA=${KAPPA:-1e11}; TH=${CERT_THREADS:-8}
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/.." && pwd)
LC=$(jq -r '.L * 40 | round' $D/result.json)
C=$D/certs/$WHICH; mkdir -p $C
if [ $WHICH = best ]; then
  jq '.eta = .best_eta' $D/result.json > $C/res.json; RES=$C/res.json DF=$D/d_best.npy
else
  RES=$D/result.json DF=$D/d.npy
fi
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 RES_FILE=$RES D_FILE=$DF "$ROOT/pod/py.sh" "$HERE/make_spec_and_y.py" $LC $IM $D $C $KAPPA $MARGIN > $C/convert.log 2>&1
t0=$(date +%s.%N)
timeout ${CERT_TIMEOUT:-900} "$ROOT/certifier/bin/certify" sparse-ldos --spec $C/spec.json --y $C/y.npy \
  --out $C/cert.json --threads $TH > $C/cert.log 2> $C/cert.err
awk -v a=$t0 -v b=$(date +%s.%N) 'BEGIN { printf "%.1f\n", b - a }' > $C/time.txt
rm -f $C/spec.json
jq -c --arg w $WHICH --slurpfile c $C/convert.json --arg t "$(tail -1 $C/time.txt)" \
  '{which: $w, eta_gcd: $c[0].eta_gcd, status, certified: .certified_physical_bound, correction: .correction.applied,
    shift, proof_error: .proof_error_bound, margin_x: (.shift / .proof_error_bound), cert_s: ($t | tonumber)}' \
  $C/cert.json >> $D/certs.jsonl
tail -1 $D/certs.jsonl
