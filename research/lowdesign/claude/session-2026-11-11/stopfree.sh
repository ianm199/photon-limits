#!/usr/bin/env bash
# 3 wavelengths on the desktop: stop the fixing early and let the exact flips finish the design.
cd .
export PYTHONUNBUFFERED=1
job() { # tag stop_free
  out=runs/20261111T194759Z-desktop-lowdesign-claude-stopfree-L3/$1; mkdir -p $out
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 10 pod/py.sh research/lowdesign/claude/fixopt.py --L-cells 120 --out $out --start ./runs/20261111T154147Z-c8a.16xlarge-lowdesign-claude-fix-L3/seed-g5000-s75/grey.npy --grey-iter 1 --shrink 0.75 --stop-free $2 > $out/stdout.txt 2>&1
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 nice -n 10 pod/py.sh research/lowdesign/claude/run_flip.py --designs $out/designs.jsonl --L-cells 120 --out $out/flip --max-moves 6000 --seconds 3300 > $out/flip-stdout.txt 2>&1
  echo "$1 fixed=$(tail -1 $out/designs.jsonl | jq -c '[.eta_polished,.seconds]') flip=$(tail -1 $out/flip/designs.jsonl | jq -c '[.eta_polished,.stop,.moves,.seconds]')"
}
job stop6pct 864 &
job stop20pct 2880 &
wait
