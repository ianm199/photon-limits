#!/usr/bin/env bash
# Unmodified completion/cipm.py in resumed chunks, same flags as run_chunks.sh: the value control for the instrumented runs.
#   research/schur-lab/run_control.sh TAG INSTANCE LIMIT_S     -> data/TAG-control
set -u
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
tag=$1 inst=$2 lim=$3
out=research/schur-lab/data/$tag-control
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
resume=""
for c in $(seq 1 80); do
  nice -n 10 completion/run.sh completion/cipm.py --inst "instances/field/$inst.json" --eps 1e-10 --x0 1000 --s0 1000 \
    --out "$out" --time-limit "$lim" $resume >> "$out.stdout" 2>> "$out.stderr"
  rc=$?
  echo "chunk $c rc=$rc $(date +%T)" >> "$out.progress"
  [ $rc -ne 0 ] && break
  jq -e '.done' "$out/result.json" > /dev/null 2>&1 && break
  resume=--resume
done
echo "finished $(date +%T)" >> "$out.progress"
