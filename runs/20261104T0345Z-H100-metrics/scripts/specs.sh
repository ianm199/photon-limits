#!/usr/bin/env bash
# Builds the mirror-family field instances 3-10 lambda and writes a sparse-ldos spec for every field instance lacking one.
set -uo pipefail
cd .
TIMEFORMAT='%R s'
for L in 3 5 6 7 8 10; do
  c=$((L * 40 + 1)); n=field-sym-L$c-imchi2; extra=()
  [ $L = 3 ] && extra=(--dense-spec runs/20261103T0650Z-H100SXM-sym-match/symavg-L121-imchi2.dense.json)
  echo -n "build $n: "; { time nice env/sparse.sh builder/ldos_field.py --L $L --source-row axis --imchi 1e-2 --out instances/field --name $n "${extra[@]}" > /tmp/scratch/build-$n.log 2>&1 || echo "FAILED $(tail -2 /tmp/scratch/build-$n.log)"; } 2>&1
done
for j in instances/field/field-*.json; do
  case $j in *.sparse-spec.json) continue;; esac
  b=${j%.json}; n=$(basename $b)
  case $n in field-sym-L121-*|field-sym-L201-*|field-sym-L241-*|field-sym-L281-*|field-sym-L321-*|field-sym-L401-*) ;; *) [ -f $b.sparse-spec.json ] && continue;; esac
  echo -n "spec $n: "; { time nice env/sparse.sh builder/ldos_field_spec.py --inst $j --out $b.sparse-spec.json > /tmp/scratch/spec-$n.log 2>&1 || echo "FAILED $(tail -2 /tmp/scratch/spec-$n.log)"; } 2>&1
done
