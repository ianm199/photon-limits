#!/usr/bin/env bash
# 10 wavelengths: grey optimization and fixing (one core each), then exact flips on a pixel subset.
set -u
cd /workspace
export PYTHONUNBUFFERED=1
PY=/workspace/venv/bin/python
SRC=src/research/lowdesign/claude
R=runs/20261111T195850Z-c8a.4xlarge-lowdesign-claude-fix-L10
job() { # tag grey_iter shrink stop_free
  local out=$R/$1
  mkdir -p $out
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 5 $PY -I $SRC/fixopt.py --L-cells 400 --out $out --start in/seed_rho_L10.npy \
    --grey-iter $2 --shrink $3 --stop-free $4 > $out/stdout.txt 2>&1
  [ -s $out/designs.jsonl ] || return
  OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=3 nice -n 5 $PY -I $SRC/run_flip.py --designs $out/designs.jsonl --L-cells 400 --out $out/flip \
    --cand 14000 --refresh 600 --max-moves 8000 --seconds 6000 --flat 0.005 --flat-window 200 > $out/flip-stdout.txt 2>&1
}
job seed-g2500-s75 2500 0.75 0 &
job seed-g2500-s75-stop6 2500 0.75 9600 &
job seed-g2500-s90-stop6 2500 0.90 9600 &
job seed-g4000-s75-stop6 4000 0.75 9600 &
wait
echo done > runs/20261111T195850Z-lowdesign-claude-L10-DONE
