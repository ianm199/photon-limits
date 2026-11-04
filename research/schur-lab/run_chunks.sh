#!/usr/bin/env bash
# Runs research/schur-lab/cipm_trace.py to completion in resumed chunks of about LIMIT_S seconds,
# one chunk at a time, niced, 4 BLAS threads.
#   research/schur-lab/run_chunks.sh TAG INSTANCE LIMIT_S [cipm_trace.py flags...]
#   research/schur-lab/run_chunks.sh L1 field-L1-imchi2 100 --save-dense
# Progress: research/schur-lab/data/TAG.progress; the run directory is data/TAG.
set -u
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
tag=$1 inst=$2 lim=$3
shift 3
out=research/schur-lab/data/$tag
mkdir -p research/schur-lab/data
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
resume=""
[[ -f "$out/state.npz" ]] && resume=--resume   # continue an interrupted run
for c in $(seq 1 80); do
  nice -n 10 completion/run.sh research/schur-lab/cipm_trace.py --inst "instances/field/$inst.json" --eps 1e-10 --x0 1000 --s0 1000 \
    --out "$out" --time-limit "$lim" $resume "$@" >> "$out.stdout" 2>> "$out.stderr"
  rc=$?
  echo "chunk $c rc=$rc $(date +%T) it=$(jq -s 'map(select(.it!=null))|last|.it' "$out/trace.jsonl" 2>/dev/null)" >> "$out.progress"
  [ $rc -ne 0 ] && break
  jq -e '.done' "$out/result.json" > /dev/null 2>&1 && break
  resume=--resume
done
echo "finished $(date +%T)" >> "$out.progress"
