#!/usr/bin/env bash
# Review falsifiers: zone-source truncation for the capped layout, and symbol probes on the E34 points.
set -uo pipefail
E="0 10 30 50 70 90 110 130 150 170 180"
for s in 64 96; do
  RUN_DIR=$RUN_DIR/src$s python -B -I research/3d/zone_opt.py --device cpu --lmax 8 --nrad 16 --rzones 16 \
    --weights diag --source-lmax $s --bands 10 --band-edges-deg $E --band-smooth .04 --pole-iso \
    --symbol-margin 1e-6 --backoff 0 > $RUN_DIR/opt-src$s.log 2>&1
  echo "src$s $(python -c "import json;print(json.load(open('$RUN_DIR/src$s/result.json'))['D'])")" >> $RUN_DIR/summary.txt
done
for d in runs/20261108-H100-e34-*; do
  [ -f $d/lam.npy ] || continue
  edges=(); [[ $d == *caps* ]] && edges=(--band-edges-deg $E)
  python -B research/3d/continuum_certify.py --symbol-probe --lam $d/lam.npy --backoff 0 "${edges[@]}" \
    > $RUN_DIR/$(basename $d)-symbol.jsonl 2>&1
  echo "$(basename $d) $(grep -o '"status": "[a-z_]*"' $RUN_DIR/$(basename $d)-symbol.jsonl | head -1)" >> $RUN_DIR/summary.txt
done
