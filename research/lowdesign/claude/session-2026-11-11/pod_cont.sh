#!/usr/bin/env bash
# Continue exact ascents that stopped at a time limit or inside a candidate subset.
set -u
cd /workspace
export PYTHONUNBUFFERED=1
PY=/workspace/venv/bin/python
SRC=src/research/lowdesign/claude
R=runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude
END=$(date -d "19:14:00" +%s)
cont() { # L dir threads extra...
  local L=$1 d=$2 th=$3; shift 3
  while [ ! -s "$d/flip/designs.jsonl" ]; do sleep 20; [ $(date +%s) -gt $((END - 600)) ] && return; done
  local secs=$((END - $(date +%s)))
  OPENBLAS_NUM_THREADS=$th OMP_NUM_THREADS=$th nice -n 5 $PY -I $SRC/run_flip.py --designs "$d/flip/designs.jsonl" \
    --L-cells "$L" --out "$d/flip2" --max-moves 9000 --seconds "$secs" "$@" > "$d/flip2-stdout.txt" 2>&1
}
cont 160 $R-fix-L4/seedc-g4000-s75 8 &
cont 160 $R-fix-L4/seedc-g4000-s90 8 &
cont 200 $R-fix-L5/seed-g3000-s75 12 --refresh 400 &
cont 240 $R-fix-L6/seed-g3000-s75 6 --cand 22000 --refresh 600 &
wait
