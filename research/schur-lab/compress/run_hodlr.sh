#!/usr/bin/env bash
# One IPM run with the HODLR solve in resumed chunks.
#   run_hodlr.sh TAG INSTANCE LIMIT_S GEOM TOL MODE REFINE [SCALE]
# Output: data/hodlr/TAG (run dir), TAG.progress, hodlr.jsonl inside it.
set -u
cd "$(dirname "${BASH_SOURCE[0]}")/../../.."
tag=$1 inst=$2 lim=$3 geom=$4 tol=$5 mode=$6 nref=$7 scale=${8:-jacobi}
out=research/schur-lab/compress/data/hodlr/$tag
mkdir -p "$out"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
export HODLR_TOL=$tol HODLR_MODE=$mode HODLR_REFINE=$nref HODLR_SCALE=$scale HODLR_GEOM=$geom HODLR_LOG=$out/hodlr.jsonl
resume=""; [[ -f "$out/state.npz" ]] && resume=--resume
for c in $(seq 1 60); do
  nice -n 10 completion/run.sh research/schur-lab/compress/cipm_hodlr.py --inst "instances/field/$inst.json" --eps 1e-10 --x0 1000 --s0 1000 \
    --out "$out" --time-limit "$lim" --no-capture --max-iter 150 $resume >> "$out.stdout" 2>> "$out.stderr"
  rc=$?
  echo "chunk $c rc=$rc $(date +%T) it=$(jq -s 'map(select(.it!=null))|last|.it' "$out/trace.jsonl" 2>/dev/null)" >> "$out.progress"
  [ $rc -ne 0 ] && break
  jq -e '.done' "$out/result.json" > /dev/null 2>&1 && break
  resume=--resume
done
echo "finished $(date +%T)" >> "$out.progress"
