#!/usr/bin/env bash
# Runs on the pod: grey optimization plus incremental fixing (fixopt.py), then the exact
# 1-opt/2-opt ascent (run_flip.py) on sizes whose G matrix fits in memory.
# Usage: bash pod_fix.sh STAMP JOBS_FILE     (lines: L_cells tag start seed grey_iter shrink)
set -u
STAMP=${1:?stamp}
JOBS=${2:?jobs file}
cd /workspace
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
PY=/workspace/venv/bin/python
SRC=src/research/lowdesign/claude
while read -r L tag start seed giter shrink; do
  [ -z "${L:-}" ] && continue
  out="runs/${STAMP}-c8a.16xlarge-lowdesign-claude-fix-L$((L / 40))/$tag"
  mkdir -p "$out"
  (
    timeout 10800 nice -n 5 $PY -I $SRC/fixopt.py --L-cells "$L" --out "$out" --start "$start" --seed "$seed" \
      --grey-iter "$giter" --shrink "$shrink" > "$out/stdout.txt" 2>&1
    if [ -s "$out/designs.jsonl" ] && [ "$L" -le 160 ]; then
      OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 timeout 5400 nice -n 5 $PY -I $SRC/run_flip.py --designs "$out/designs.jsonl" \
        --L-cells "$L" --out "$out/flip" --max-moves 6000 --seconds 4800 > "$out/flip-stdout.txt" 2>&1
    fi
  ) &
done < "$JOBS"
wait
echo done > "runs/${STAMP}-lowdesign-claude-fix-$(basename "$JOBS")-DONE"
