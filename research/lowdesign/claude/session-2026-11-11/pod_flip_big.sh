#!/usr/bin/env bash
# Runs on the pod: for every 5, 6 and 7 wavelength fixing run, wait for its binary design and
# then run the exact ascent on a candidate subset of the most sensitive pixels.
set -u
cd /workspace
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 PYTHONUNBUFFERED=1
for d in runs/*lowdesign-claude-fix-L[567]/*; do
  L=$(( $(echo "$d" | sed 's/.*fix-L\([0-9]\).*/\1/') * 40 ))
  (
    until [ -s "$d/designs.jsonl" ]; do sleep 30; done
    timeout 5400 nice -n 5 /workspace/venv/bin/python -I src/research/lowdesign/claude/run_flip.py --designs "$d/designs.jsonl" \
      --L-cells "$L" --out "$d/flip" --cand 14000 --refresh 600 --max-moves 4000 --seconds 4500 > "$d/flip-stdout.txt" 2>&1
  ) &
done
wait
echo done > runs/20261111T154147Z-lowdesign-claude-flipbig-DONE
