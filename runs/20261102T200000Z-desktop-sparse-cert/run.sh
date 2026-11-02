#!/usr/bin/env bash
# run.sh NAME Y [extra certify args]: sparse-ldos certificate of specs/NAME.json, timed.
set -uo pipefail
cd "$(dirname "$0")/../.."
D=runs/20261102T200000Z-desktop-sparse-cert
name=$1; y=$2; shift 2
t0=$(date +%s.%N); certifier/target/release/certify sparse-ldos --spec $D/specs/$name.json --y "$y" --verbose 1 "$@" > $D/$name.json 2> $D/$name.log; echo "wall $(echo "$(date +%s.%N) $t0" | awk "{print \$1-\$2}") s"
tail -1 $D/$name.log
grep -E "negative pivots" $D/$name.log | tail -2
jq -c '{status, certified_objective, certified_physical_bound, correction: .correction.applied, shift, proof_error_bound, saddle: .proof.saddle_size, factor_nnz: .proof.factor_nnz}' $D/$name.json
