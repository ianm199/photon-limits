#!/usr/bin/env bash
# 2 wavelengths: finer fixing schedules from the 8000-iteration grey design, then the exact ascent.
set -u
cd /workspace
export PYTHONUNBUFFERED=1
PY=/workspace/venv/bin/python
SRC=src/research/lowdesign/claude
R=runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L2
END=$(date -d "19:13:00" +%s)
job() { # tag shrink fixiter
  local out=$R/$1
  mkdir -p $out
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout $((END - 840 - $(date +%s))) nice -n 5 $PY -I $SRC/fixopt.py --L-cells 80 --out $out \
    --start $R/seed-g8000-s97/grey.npy --grey-iter 1 --shrink $2 --fix-iter $3 > $out/stdout.txt 2>&1
  [ -s $out/designs.jsonl ] || return
  OPENBLAS_NUM_THREADS=6 OMP_NUM_THREADS=6 nice -n 5 $PY -I $SRC/run_flip.py --designs $out/designs.jsonl --L-cells 80 \
    --out $out/flip --max-moves 6000 --seconds $((END - $(date +%s))) > $out/flip-stdout.txt 2>&1
}
job seed-g8000-s98-fi40 0.98 40 &
job seed-g8000-s985-fi25 0.985 25 &
job seed-g8000-s97-fi40 0.97 40 &
wait
