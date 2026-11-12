#!/usr/bin/env bash
# NOT RUN here. Exact follow-up commands for Claude on an authorized CPU pod.
# Requires this checkout and the pinned Nix Python environment already available.
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3
SCRIPT=research/lowdesign/codex/experiment.py
STAMP=$(date -u +%Y%m%dT%H%M%SZ)
# Fine frequency audit of five unique masks per family (up to 25 total).
# Roughly 60,000 frequency evaluations, ~1 hour at four workers before overhead.
nice -n 10 "$PY" "$SCRIPT" characterize --input research/lowdesign/codex/structured2.jsonl --top 5 --scan-n 2401 --workers 4 --out "runs/$STAMP-desktop-lowdesign-codex-dense-frequency-audit2"
# Wider sampling: 3,840 parameter points, approximately 2-4 hours at four workers.
nice -n 10 "$PY" "$SCRIPT" coarse --L 80 --seed 137 --multiplier 20 --workers 4 --out "runs/$STAMP-desktop-lowdesign-codex-large-coarse2"
nice -n 10 "$PY" "$SCRIPT" refine --input "runs/$STAMP-desktop-lowdesign-codex-large-coarse2/points.jsonl" --top 4 --count 100 --workers 4 --out "runs/$STAMP-desktop-lowdesign-codex-large-refine2"
# A full 3λ coarse sweep also tests square rods, excluded from the focused extension.
nice -n 10 "$PY" "$SCRIPT" coarse --L 120 --seed 173 --multiplier 10 --workers 4 --out "runs/$STAMP-desktop-lowdesign-codex-large-coarse3"
for name in dense-frequency-audit2 large-coarse2 large-refine2; do
    nice -n 10 "$PY" builder/ldos_score.py "runs/$STAMP-desktop-lowdesign-codex-$name/designs.jsonl" --ceiling 205.11629 --no-dense
done
nice -n 10 "$PY" builder/ldos_score.py "runs/$STAMP-desktop-lowdesign-codex-large-coarse3/designs.jsonl" --ceiling 687.16316 --no-dense
