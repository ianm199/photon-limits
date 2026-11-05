#!/usr/bin/env bash
# The full 3x3 tightening for every Yee edge grouping at one size: builds each grouping's
# problem and certifies the per-component and full sets. research/3d/groups.sh LC RES DC
set -euo pipefail
L=$1; R=$2; D=$3
for g in +++ ++- +-+ +-- -++ -+- --+ ---; do
  python research/3d/x2.py --Lc "$L" --res "$R" --dc "$D" --group="$g" --chi 5+0.1j 12+0.1j --sets comp full --exact-trials 1
  t=$(echo "$g" | tr '+-' 'pm'); [[ $g == +++ ]] && t="" || t="-g$t"
  I="$RUN_DIR/instances/x2-Lc$L-r$R-dc$D$t"
  python research/3d/x3.py "$I-problem.npz" --chi 5+0.1j 12+0.1j --sdpa-full "$I-chi5+0.1i-full.dat-s" "$I-chi12+0.1i-full.dat-s"
done
