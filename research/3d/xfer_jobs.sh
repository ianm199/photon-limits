#!/usr/bin/env bash
# Hardened re-certification of the zone duals and the multiplier transfer ladder. Run on the pod
# through loop.sh: research/3d/xfer_jobs.sh {selftest|b4|b8|xfer LMAX NRAD}.
# xfer evaluates the certified 4-band multipliers on a larger polarization basis with the same
# physical zones (16 radial zones, 4 polar bands), scanning the anchor backoff.
set -euo pipefail
C="python research/3d/zone_certify.py --R 0.3"
L4=runs/20261106T173727Z-x3d-srcfix-opt4b/lam-diag-l24-n16-b4.npy
L8=runs/20261106T173728Z-x3d-srcfix-opt8b/lam-diag-l24-n16-b8.npy
L4C=runs/20261106T195046Z-x3d-cert-b4/lam-certified.npy
LN32=runs/20261106T065330Z-x3d-zones-conv2/lam-diag-l24-n32-b4.npy
B8="0 7 14 21 30 45 90 135 180"
case "$1" in
  selftest) $C --selftest ;;
  b4) $C --lmax 24 --nrad 16 --bands 4 --lam "$L4" ;;
  b8) $C --lmax 24 --nrad 16 --band-edges-deg $B8 --lam "$L8" ;;
  # xfer LMAX NRAD [LAM [BACKOFF...]]
  xfer) lmax=$2 nrad=$3 lam=${4:-$L4C}; shift $(( $# < 4 ? $# : 4 ))
        $C --lmax "$lmax" --nrad "$nrad" --rzones 16 --bands 4 --lam "$lam" \
          --backoff ${@:-0 1e-10 1e-9 1e-8 1e-7 1e-6 1e-5 1e-4} ;;
  # Re-optimize the 4-band dual on 32 cells (16 radial zones), warm from the 32-cell optimum.
  opt32) python research/3d/sphere_zones.py --R 0.3 --lmax 24 --nrad 32 --rzones 16 --bands 4 --weights diag \
           --eval-lam "$LN32" --iters "${2:-150}" ;;
  # optn NRAD LAM ITERS: re-optimize on NRAD cells (16 radial zones), warm from LAM.
  optn) python research/3d/sphere_zones.py --R 0.3 --lmax 24 --nrad "$2" --rzones 16 --bands 4 --weights diag \
          --eval-lam "$3" --iters "${4:-12}" ;;
  *) echo "usage: $0 {selftest|b4|b8|xfer LMAX NRAD [LAM [BACKOFF...]]|opt32 [ITERS]|optn NRAD LAM [ITERS]}" >&2; exit 2 ;;
esac
