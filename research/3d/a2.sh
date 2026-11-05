#!/usr/bin/env bash
# A2 on a 2008.08168 ball: for one voxel rule and each grid, the global and per-component
# radiated-power bounds, then the per-component total-LDOS ceiling with a certificate (radiated
# power never exceeds total, so it bounds the paper's objective too).
#   research/3d/a2.sh R D ORIENT CHI MARGIN RULE RES...
set -euo pipefail
R=$1; D=$2; O=$3; CHI=$4; M=$5; RULE=$6; shift 6
for RES in "$@"; do
  python research/3d/ball.py --R "$R" --d "$D" --res "$RES" --orient "$O" --chi "$CHI" --margin "$M" --rule "$RULE" --exact-trials 0
  sfx=""; [[ $RULE == inside ]] && sfx="-inside"
  P="$RUN_DIR/instances/ball-R$R-d$D-r$RES-$O$sfx-problem.npz"
  for s in global comp; do
    python research/3d/voxel_ipm.py "$P" --chi "$CHI" --sets $s --objective radiative --out "$RUN_DIR/r$RES-$RULE-$s-radiative"
  done
  python research/3d/voxel_ipm.py "$P" --chi "$CHI" --sets comp --objective total --certify --out "$RUN_DIR/r$RES-$RULE-comp-total"
done
