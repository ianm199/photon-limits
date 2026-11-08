#!/usr/bin/env bash
# Re-optimize and certify the 16-cell zone dual at one band smoothing, with and without polar ties.
# research/3d/polar_sweep.sh EPS   (inside a loop.sh run: RUN_DIR is the run directory)
set -euo pipefail
eps=$1
common=(--lmax 24 --rzones 16 --bands 4 --weights diag --source-lmax 64)
for pole in off on; do
  flags=()
  [[ "$pole" == on ]] && flags=(--pole-iso)
  out="$RUN_DIR/e${eps}-p${pole}"
  RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device cpu "${common[@]}" --nrad 16 \
    --band-smooth "$eps" "${flags[@]}" --backoff
  mkdir -p "$out-cert"
  RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device cpu --stream --screen \
    "${common[@]}" --nrad 16 --band-smooth "$eps" --lam "$out/lam.npy"
done
