#!/usr/bin/env bash
# Phase A1/A2 on the 2008.08168 Fig. 2(b) ball: build, then global and shell bounds (radiated power,
# the paper's objective) and the per-component ceiling (radiated, and total with a certificate).
#   research/3d/a1.sh R D RES ORIENT CHI
set -euo pipefail
R=$1; D=$2; RES=$3; O=$4; CHI=$5
python research/3d/ball.py --R "$R" --d "$D" --res "$RES" --orient "$O" --chi "$CHI" --exact-trials 1
P="$RUN_DIR/instances/ball-R$R-d$D-r$RES-$O-problem.npz"
for s in global shells comp; do
  python research/3d/voxel_ipm.py "$P" --chi "$CHI" --sets $s --objective radiative --out "$RUN_DIR/$s-radiative"
done
python research/3d/voxel_ipm.py "$P" --chi "$CHI" --sets comp --objective total --certify --out "$RUN_DIR/comp-total"
