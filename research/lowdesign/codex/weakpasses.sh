#!/usr/bin/env bash
# Exact final-pass commands; actual session ran the two sizes concurrently.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3
PREFIX=runs/20261111T154337Z-desktop-lowdesign-codex
for size in 2 3; do
    cells=$((size * 40))
    nice -n 10 "$PY" research/lowdesign/codex/weak_tune.py --input "research/lowdesign/codex/refined$size.jsonl" --out "$PREFIX-weak$size"
    nice -n 10 "$PY" research/lowdesign/codex/experiment.py diagnose --L "$cells" --workers 1 --input "$PREFIX-weak$size/designs.jsonl" --out "$PREFIX-diagnose-weak$size"
done
