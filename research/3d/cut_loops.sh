#!/usr/bin/env bash
# Interface cutting-plane loops for the capped and 24-band E34 layouts (16 cells, l_max 24).
# research/3d/cut_loops.sh caps|eq24   (RUN_DIR is the run directory)
set -uo pipefail
export PYTHONDONTWRITEBYTECODE=1
case $1 in
  caps) python -B research/3d/interface_cut_loop.py --device cpu --lmax 24 --nrad 16 --rzones 16 --source-lmax 64 \
          --lam runs/20261108T052532Z-x3d-interface-repair/caps16/lam.npy \
          --interface-cuts runs/20261108-ob2-e34-interface/caps-family-cuts.json \
          --band-smooth .04 --pole-iso --band-edges-deg '0 10 30 50 70 90 110 130 150 170 180' \
          --max-rounds 8 --optimizer-max-iters 300 ;;
  eq24) python -B research/3d/interface_cut_loop.py --device cpu --lmax 24 --nrad 16 --rzones 16 --source-lmax 64 \
          --lam runs/20261108T020504Z-x3d-e34L-eq24-l24/eq24/lam.npy --band-smooth .03 --pole-iso \
          --band-edges-deg '0 7.5 15 22.5 30 37.5 45 52.5 60 67.5 75 82.5 90 97.5 105 112.5 120 127.5 135 142.5 150 157.5 165 172.5 180' \
          --max-rounds 3 --optimizer-max-iters 300 ;;
esac
