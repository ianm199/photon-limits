#!/usr/bin/env bash
# Polar caps as their own tied bands: research/3d/cap_sweep.sh CAP_DEG EPS
set -euo pipefail
cap=$1; eps=$2; hi=$(python -c "print(180-$cap)")
common=(--lmax 24 --rzones 16 --weights diag --source-lmax 64 --band-edges-deg 0 $cap 45 90 135 $hi 180)
for pole in off on; do
  flags=(); [[ "$pole" == on ]] && flags=(--pole-iso)
  out="$RUN_DIR/c${cap}-e${eps}-p${pole}"
  RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device cpu "${common[@]}" --nrad 16 \
    --band-smooth "$eps" "${flags[@]}" --backoff
  mkdir -p "$out-cert"
  RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device cpu --stream --screen \
    "${common[@]}" --nrad 16 --band-smooth "$eps" --lam "$out/lam.npy"
done
