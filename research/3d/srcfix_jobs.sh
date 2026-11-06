#!/usr/bin/env bash
# Re-scores and re-optimizes the zone duals with the corrected zone sources, and re-checks the
# saved design. Run on the pod through loop.sh: research/3d/srcfix_jobs.sh {rescore|opt4|opt8|design}.
set -euo pipefail
Z="python research/3d/sphere_zones.py --R 0.3"
L4=runs/20261106T064507Z-x3d-lam-transfer2/lam-diag-l24-n16-b4.npy
L8=runs/20261106T075948Z-x3d-zones-union/lam-diag-l24-n16-b8.npy
L7S=runs/20261106T070610Z-x3d-zones-chain2/lam-sym-l24-n16-b7.npy
LN32=runs/20261106T065330Z-x3d-zones-conv2/lam-diag-l24-n32-b4.npy
B8="0 7 14 21 30 45 90 135 180"
B7="0 7 14 21 30 45 90 180"
case "$1" in
  rescore)
    # --source-lmax 24 equals lmax and must reproduce the saved 15.855.
    for S in 24 48 64 96; do $Z --lmax 24 --nrad 16 --bands 4 --weights diag --source-lmax "$S" --eval-lam "$L4" --iters 0; done
    $Z --lmax 24 --nrad 16 --band-edges-deg $B8 --weights diag --eval-lam "$L8" --iters 0
    $Z --lmax 24 --nrad 16 --band-edges-deg $B7 --weights sym --eval-lam "$L7S" --iters 0
    $Z --lmax 24 --nrad 32 --rzones 16 --bands 4 --weights diag --eval-lam "$LN32" --iters 0 ;;
  opt4) $Z --lmax 24 --nrad 16 --bands 4 --weights diag --eval-lam "$L4" --iters 150 ;;
  opt8) $Z --lmax 24 --nrad 16 --band-edges-deg $B8 --weights diag --eval-lam "$L8" --iters 200 ;;
  design) python research/3d/sphere_design.py --check-trace runs/20261106T063234Z-x3d-design-R03/trace.jsonl ;;
  *) echo "usage: $0 {rescore|opt4|opt8|design}" >&2; exit 2 ;;
esac
