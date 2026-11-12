#!/usr/bin/env bash
# Runs on the pod: iterated local search from one mask, several kick settings.
set -u
STAMP=$1; MASK=$2; L=$3
cd /workspace
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1
for spec in patch:4:1 patch:9:2 sens:3:3 sens:8:4 patch:16:5 sens:5:6; do
  IFS=: read -r mode kick seed <<<"$spec"
  out="runs/${STAMP}-c8a.16xlarge-lowdesign-claude-ils-L$((L / 40))/$mode-k$kick"
  mkdir -p "$out"
  ( timeout 7500 nice -n 5 /workspace/venv/bin/python -I src/research/lowdesign/claude/ils.py --mask-file "$MASK" --L-cells "$L" \
      --out "$out" --mode "$mode" --kick "$kick" --seed "$seed" --rounds 400 --seconds 7000 > "$out/stdout.txt" 2>&1 ) &
done
wait
echo done > "runs/${STAMP}-lowdesign-claude-ils-L$((L / 40))-DONE"
