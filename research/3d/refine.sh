#!/usr/bin/env bash
# Grid refinement of the bound on one physical instance: a 0.25λ cube with the z-dipole 0.25λ
# above its top face, h = λ/(4 Lc), dc = Lc. Builds the X2 problem, then certifies the
# per-component set (dense IPM) and the full 3×3 set (sdpa_ipm) through x3.py.
#   research/3d/refine.sh LC [LC...]      (inside a loop.sh job; RUN_DIR is set)
set -euo pipefail
for L in "$@"; do
  python research/3d/x2.py --Lc "$L" --res $((4 * L)) --dc "$L" --chi 5+0.1j 12+0.1j --sets comp full
  I="$RUN_DIR/instances"
  python research/3d/x3.py "$I/x2-Lc$L-r$((4 * L))-dc$L-problem.npz" --chi 5+0.1j 12+0.1j \
    --sdpa-full "$I/x2-Lc$L-r$((4 * L))-dc$L-chi5+0.1i-full.dat-s" "$I/x2-Lc$L-r$((4 * L))-dc$L-chi12+0.1i-full.dat-s"
done
