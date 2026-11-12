#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3
SCRIPT=research/lowdesign/codex/experiment.py
PREFIX=runs/20261111T154337Z-desktop-lowdesign-codex
mkdir -p "$PREFIX-refine2"
nice -n 10 "$PY" "$SCRIPT" refine --input "$PREFIX-coarse2/points.jsonl" --count 20 --workers 4 --out "$PREFIX-refine2" > "$PREFIX-refine2/stdout.log" 2>&1
cat "$PREFIX-coarse2/points.jsonl" "$PREFIX-refine2/points.jsonl" > research/lowdesign/codex/structured2.jsonl
mkdir -p "$PREFIX-characterize2"
nice -n 10 "$PY" "$SCRIPT" characterize --input research/lowdesign/codex/structured2.jsonl --workers 4 --out "$PREFIX-characterize2" > "$PREFIX-characterize2/stdout.log" 2>&1
mkdir -p "$PREFIX-tune2"
nice -n 10 "$PY" "$SCRIPT" tune --input "$PREFIX-characterize2/points.jsonl" --count 60 --workers 4 --out "$PREFIX-tune2" > "$PREFIX-tune2/stdout.log" 2>&1
mkdir -p "$PREFIX-optimize2"
nice -n 10 "$PY" "$SCRIPT" optimize --input "$PREFIX-characterize2/points.jsonl" --count 32 --workers 4 --out "$PREFIX-optimize2" > "$PREFIX-optimize2/stdout.log" 2>&1
cat "$PREFIX-tune2/designs.jsonl" "$PREFIX-optimize2/designs.jsonl" > research/lowdesign/codex/refined2.jsonl
mkdir -p "$PREFIX-diagnose2"
nice -n 10 "$PY" "$SCRIPT" diagnose --input research/lowdesign/codex/refined2.jsonl --workers 4 --out "$PREFIX-diagnose2" > "$PREFIX-diagnose2/stdout.log" 2>&1
for phase in coarse2 refine2 characterize2 tune2 optimize2 diagnose2; do
    nice -n 10 "$PY" builder/ldos_score.py "$PREFIX-$phase/designs.jsonl" --ceiling 205.11629 --no-dense > "$PREFIX-$phase/score.log" 2>&1
done
