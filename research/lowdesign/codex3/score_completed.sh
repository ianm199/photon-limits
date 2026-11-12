#!/usr/bin/env bash
set -euo pipefail
py=/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3
for d in runs/*-desktop-lowdesign-codex3-*; do
    if [[ -f "$d/result.json" && -f "$d/designs.jsonl" && ! -f "$d/designs.scores.jsonl" ]]; then
        env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 nice -n 10 "$py" builder/ldos_score.py "$d/designs.jsonl" --no-dense --ceiling 205.11629420071129 > "$d/scorer.log"
    fi
done
