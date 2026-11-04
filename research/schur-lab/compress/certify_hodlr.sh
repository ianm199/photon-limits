#!/usr/bin/env bash
# certify the y.npy of a compressed-solve run: certify_hodlr.sh TAG [y.npy|y_best.npy]
cd "$(dirname "${BASH_SOURCE[0]}")/../../.."
d=research/schur-lab/compress/data/hodlr/$1
y=${2:-y.npy}
nice certifier/bin/certify sparse-ldos --spec instances/field/field-L1-imchi2.sparse-spec.json --y "$d/$y" --threads 4 > "$d/cert-${y%.npy}.json" 2> "$d/cert-${y%.npy}.log"
jq -c '{tag:"'"$1"'",y:"'"$y"'",certified_objective,certified_physical_bound}' "$d/cert-${y%.npy}.json"
