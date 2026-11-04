#!/usr/bin/env bash
# Certifies the dual of a dataset run with certifier/bin/certify sparse-ldos and prints the bound.
#   research/schur-lab/certify.sh TAG [SPEC]      # TAG in L0p5 L1 L1p5 L2; SPEC defaults to the instance's sparse spec
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
tag=$1
spec=${2:-instances/field/field-$tag-imchi2.sparse-spec.json}
[[ -f $spec ]] || spec=research/schur-lab/data/field-$tag-imchi2.sparse-spec.json
d=research/schur-lab/data/$tag
nice certifier/bin/certify sparse-ldos --spec "$spec" --y "$d/y.npy" --threads 4 > "$d/cert-sparse.json" 2> "$d/cert-sparse.log"
jq -c '{tag:"'"$tag"'",certified_objective,certified_physical_bound}' "$d/cert-sparse.json"
