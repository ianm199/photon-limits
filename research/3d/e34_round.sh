#!/usr/bin/env bash
# 16-cell zone dual with the continuum principal-symbol barrier (E34), then certify.
# research/3d/e34_round.sh sharp|caps   (RUN_DIR is the run directory)
set -euo pipefail
kind=$1
common=(--lmax 24 --rzones 16 --weights diag --source-lmax 64)
model=(--bands 4 --band-smooth 0); tie=()
if [[ "$kind" == caps ]]; then
  model=(--bands 10 --band-edges-deg 0 10 30 50 70 90 110 130 150 170 180 --band-smooth .04)
  tie=(--pole-iso)
fi
out="$RUN_DIR/$kind"
RUN_DIR="$out" python -B -I research/3d/zone_opt.py --device cpu "${common[@]}" --nrad 16 "${model[@]}" \
  "${tie[@]}" --symbol-margin 1e-6 --backoff
mkdir -p "$out-cert"
RUN_DIR="$out-cert" python -B -I research/3d/zone_certify.py --device cpu --stream --screen "${common[@]}" \
  --nrad 16 "${model[@]}" --lam "$out/lam.npy"
