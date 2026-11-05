#!/usr/bin/env bash
# Global (and shell) radiated-power bound on one ball across grid spacings.
#   research/3d/ballgrid.sh R D ORIENT CHI MARGIN RES...
set -euo pipefail
R=$1; D=$2; O=$3; CHI=$4; M=$5; shift 5
for RES in "$@"; do
  python research/3d/ball.py --R "$R" --d "$D" --res "$RES" --orient "$O" --chi "$CHI" --margin "$M" --exact-trials 0
  P="$RUN_DIR/instances/ball-R$R-d$D-r$RES-$O-problem.npz"
  for s in global comp; do
    python research/3d/voxel_ipm.py "$P" --chi "$CHI" --sets $s --objective radiative --out "$RUN_DIR/r$RES-$s"
  done
done
