#!/usr/bin/env bash
# One end-to-end run of research/schur-lab/mf_cipm.py (PCG Newton solves) in resumed chunks, then certify its dual.
#   research/schur-lab/mf_e2e.sh SIZE_TAG NAME LIMIT_S [mf_cipm.py flags...]       e.g.  mf_e2e.sh L1 jacobi-ipm0.1 80 --mf-prec jacobi
# Output: research/schur-lab/data/mf/e2e/<SIZE_TAG>-<NAME>/ (trace.jsonl, mf_report.json, y.npy, cert-sparse.json); progress in <dir>.progress
set -u
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
tag=$1 name=$2 lim=$3
shift 3
out=research/schur-lab/data/mf/e2e/$tag-$name
mkdir -p "$out"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
resume=""
[[ -f "$out/state.npz" ]] && resume=--resume
for c in $(seq 1 120); do
  nice -n 10 completion/run.sh research/schur-lab/mf_cipm.py --inst "instances/field/field-$tag-imchi2.json" --eps 1e-10 --x0 1000 --s0 1000 \
    --out "$out" --time-limit "$lim" $resume "$@" >> "$out.stdout" 2>> "$out.stderr"
  rc=$?
  echo "chunk $c rc=$rc $(date +%T) it=$(jq -s 'map(select(.it!=null))|last|.it' "$out/trace.jsonl" 2>/dev/null)" >> "$out.progress"
  [ $rc -ne 0 ] && break
  jq -e '.done' "$out/result.json" > /dev/null 2>&1 && break
  resume=--resume
done
spec=instances/field/field-$tag-imchi2.sparse-spec.json
[[ -f $spec ]] || spec=research/schur-lab/data/field-$tag-imchi2.sparse-spec.json
nice certifier/bin/certify sparse-ldos --spec "$spec" --y "$out/y.npy" --threads 4 > "$out/cert-sparse.json" 2> "$out/cert-sparse.log"
echo "finished $(date +%T) certified $(jq -c '[.certified_objective,.certified_physical_bound]' "$out/cert-sparse.json")" >> "$out.progress"
