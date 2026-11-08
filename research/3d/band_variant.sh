#!/usr/bin/env bash
# One band layout at 16 cells: optimize with tied end bands, then certify.
# research/3d/band_variant.sh NAME EPS EDGE_DEG...
set -euo pipefail
name=$1; eps=$2; shift 2
lmax=${LMAX:-24}; src=$(( lmax + 32 > 64 ? lmax + 32 : 64 ))
common=(--lmax $lmax --rzones 16 --weights diag --source-lmax $src --band-edges-deg "$@")
out="$RUN_DIR/$name"
RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device cpu "${common[@]}" --nrad 16 \
  --band-smooth "$eps" --pole-iso --symbol-margin 1e-6 --backoff
mkdir -p "$out-cert"
RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device cpu --stream --screen \
  "${common[@]}" --nrad 16 --band-smooth "$eps" --lam "$out/lam.npy"
