#!/usr/bin/env bash
# Re-certify saved low-loss (Im χ 1e-4) GCD duals with the merged master certifier (x3d pod, /workspace/b).
# research/3d/gcd_lowloss_recert.sh RUN_DIR...   (writes under $RUN_DIR/<run>/)
set -uo pipefail
cd /workspace/b
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
C=/workspace/b/certifier/target/release/certify
for D in "$@"; do
  out=$RUN_DIR/$(basename $D); mkdir -p $out
  LC=$(python3 -c "import json;print(round(json.load(open('$D/result.json'))['L']*40))")
  python3 - "$D" "$out" <<'PY'
import json,sys
r=json.load(open(sys.argv[1]+'/result.json')); r['eta']=r['best_eta']; json.dump(r,open(sys.argv[2]+'/res.json','w'))
PY
  RES_FILE=$out/res.json D_FILE=$D/d_best.npy /workspace/venv/bin/python gcd/make_spec_and_y.py $LC 1e-4 $D $out 1e11 1e-6 > $out/convert.log 2>&1
  echo "convert $(basename $D) exit $?" >> $RUN_DIR/summary.txt
  s=$(date +%s)
  $C sparse-ldos --spec $out/spec.json --y $out/y.npy --out $out/cert.json --threads 8 > $out/cert.log 2> $out/cert.err
  echo "cert $(basename $D) exit $? $(( $(date +%s)-s ))s $(python3 -c "import json;c=json.load(open('$out/cert.json'));print(c['status'],c.get('certified_physical_bound'),c.get('shift'),c.get('proof_error_bound'))" 2>&1 | tail -1)" >> $RUN_DIR/summary.txt
  rm -f $out/spec.json
done
