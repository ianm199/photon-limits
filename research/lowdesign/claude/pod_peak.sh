#!/usr/bin/env bash
# Runs on the pod: peak-tracking topology optimization sweeps at 2 and 3 wavelengths.
# One single-threaded process per job. Usage: bash pod_peak.sh STAMP
set -u
STAMP=${1:?stamp}
cd /workspace
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
PY=/workspace/venv/bin/python
SRC=src/research/lowdesign/claude
ANNEAL="8:1e-2,16:3e-3,32:1e-3,64:3e-4,128:1e-4,256:1e-4"
CONST="8:1e-4,16:1e-4,32:1e-4,64:1e-4,128:1e-4,256:1e-4"

job() { # L tag start seed radius schedule fixed
  local out="runs/${STAMP}-c8a.16xlarge-lowdesign-claude-peak-L$(($1 / 40))/$2"
  mkdir -p "$out"
  ( timeout 7200 nice -n 5 $PY -I $SRC/peakopt.py --L-cells "$1" --out "$out" --start "$3" --seed "$4" --radius "$5" \
      --schedule "$6" --fixed-f "$7" --stage-iter 150 > "$out/stdout.txt" 2>&1 ) &
}

for r in 2 4; do
  for sched in anneal const; do
    s=$ANNEAL; [ $sched = const ] && s=$CONST
    job 80 "uniform-r$r-$sched" uniform 0 $r "$s" 0
    job 80 "noise1-r$r-$sched" noise 1 $r "$s" 0
    job 80 "noise2-r$r-$sched" noise 2 $r "$s" 0
    job 80 "random3-r$r-$sched" random 3 $r "$s" 0
    job 80 "seed-r$r-$sched" in/seed_rho.npy 0 $r "$s" 0
    job 120 "uniform-r$r-$sched" uniform 0 $r "$s" 0
    job 120 "noise1-r$r-$sched" noise 1 $r "$s" 0
    job 120 "noise2-r$r-$sched" noise 2 $r "$s" 0
    job 120 "random3-r$r-$sched" random 3 $r "$s" 0
  done
  job 80 "uniform-r$r-anneal-fixedf" uniform 0 $r "$ANNEAL" 1
  job 80 "noise1-r$r-anneal-fixedf" noise 1 $r "$ANNEAL" 1
  job 80 "seed-r$r-anneal-fixedf" in/seed_rho.npy 0 $r "$ANNEAL" 1
done
wait
echo done > "runs/${STAMP}-lowdesign-claude-peak-DONE"
