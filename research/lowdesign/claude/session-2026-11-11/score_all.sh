#!/usr/bin/env bash
# Re-score every finished exact-ascent design from the pod with the independent scorer.
PY=pod/py.sh   # run from the bounds/ directory
declare -A C=([2]=205.11629420071129 [3]=687.16316 [4]=1167.92 [5]=1610.41 [6]=2019.84 [7]=2395.20)
R=runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude
for L in "$@"; do
  for f in $R-fix-L$L/*/flip/designs.jsonl $R-fix-L$L/*/flip2/designs.jsonl; do
    [ -s "$f" ] || continue
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 10 $PY builder/ldos_score.py "$f" --no-dense --ceiling ${C[$L]} > /dev/null 2> "${f%.jsonl}.score-err.txt" || echo "SCORER FAILED $f"
    s="${f%.jsonl}.scores.jsonl"
    echo "L$L $(echo $f | sed -E "s#$R-fix-L$L/##; s#/designs.jsonl##") tracked=$(tail -1 $f | jq -r '.eta_polished') scored=$(tail -1 $s | jq -c '.') stop=$(tail -1 $f | jq -r '.stop') Q=$(tail -1 $f | jq -r '.peak.Q|floor')"
  done
done
