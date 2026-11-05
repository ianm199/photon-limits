#!/usr/bin/env bash
# The same ball with both voxel rules across grid spacings: global radiated-power bound by IPM.
#   research/3d/ballrule.sh R D ORIENT CHI MARGIN RES...
set -euo pipefail
R=$1; D=$2; O=$3; CHI=$4; M=$5; shift 5
for RES in "$@"; do
  python research/3d/ball.py --R "$R" --d "$D" --res "$RES" --orient "$O" --chi "$CHI" --margin "$M" --rule inside --exact-trials 0
  python research/3d/voxel_ipm.py "$RUN_DIR/instances/ball-R$R-d$D-r$RES-$O-inside-problem.npz" --chi "$CHI" --sets global --objective radiative --out "$RUN_DIR/r$RES-inside-global"
done
