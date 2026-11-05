#!/usr/bin/env bash
# One larger cube: build the X2 problem and SDPA files, solve the full 3x3 set with voxel_ipm.py,
# certify through the SDPA file. research/3d/scale.sh LC RES DC
set -euo pipefail
L=$1; R=$2; D=$3
python research/3d/x2.py --Lc "$L" --res "$R" --dc "$D" --chi 5+0.1j 12+0.1j --sets comp full --exact-trials 1
I="$RUN_DIR/instances/x2-Lc$L-r$R-dc$D"
for c in 5+0.1j 12+0.1j; do
  ct=$(python -c "c=complex('$c'); print(f'{c.real:g}+{c.imag:g}i')")
  for sets in comp full; do
    o="$RUN_DIR/voxel-$sets-$ct"
    python research/3d/voxel_ipm.py "$I-problem.npz" --chi "$c" --sets "$sets" --out "$o"
    certifier/target/release/certify --sdpa "$I-chi$ct-$sets.dat-s" --meta "$I-chi$ct-$sets.json" --y "$o/y.txt" \
      --out "$o/certificate.json" >/dev/null || true
    python -c "import json; c=json.load(open('$o/certificate.json')); print('$sets $c certified', c['certified_physical_bound'], 'R', c['c_nu'])"
  done
done
