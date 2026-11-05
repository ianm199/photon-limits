#!/usr/bin/env bash
# voxel_ipm.py against the certified sdpa_ipm and dense-IPM values on a saved problem:
# research/3d/vcheck.sh PROBLEM.npz FULL_SDPA_PREFIX CHI   (prefix = path without -full.dat-s)
set -euo pipefail
P=$1; F=$2; C=$3
for sets in comp full; do
  o="$RUN_DIR/voxel-$sets-$C"
  python research/3d/voxel_ipm.py "$P" --chi "$C" --sets "$sets" --out "$o"
  if [[ $sets == full ]]; then
    certifier/target/release/certify --sdpa "$F-full.dat-s" --meta "$F-full.json" --y "$o/y.txt" --out "$o/certificate.json" >/dev/null || true
    python -c "import json; c=json.load(open('$o/certificate.json')); print('certified full', c['certified_physical_bound'], 'R', c['c_nu'])"
  fi
done
