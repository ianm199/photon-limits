#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
PY=/nix/store/0m29xs9zd9cg2wm3rpdclab77g2inx5c-python3-3.14.8-env/bin/python3
SCRIPT=research/lowdesign/codex/experiment.py
PREFIX=runs/20261111T154337Z-desktop-lowdesign-codex
jq -c 'select(.family == "disc" or .family == "ring" or .family == "onion" or .family == "triangular_rods")' "$PREFIX-characterize2/points.jsonl" > research/lowdesign/codex/seeds3.jsonl
mkdir -p "$PREFIX-loss-probe2"
nice -n 10 "$PY" research/lowdesign/codex/loss_probe.py --input "$PREFIX-characterize2/points.jsonl" --out "$PREFIX-loss-probe2" > "$PREFIX-loss-probe2/stdout.log" 2>&1
mkdir -p "$PREFIX-extend3"
nice -n 10 "$PY" "$SCRIPT" extend --L 120 --input research/lowdesign/codex/seeds3.jsonl --count 16 --workers 4 --out "$PREFIX-extend3" > "$PREFIX-extend3/stdout.log" 2>&1
mkdir -p "$PREFIX-characterize3"
nice -n 10 "$PY" "$SCRIPT" characterize --L 120 --input "$PREFIX-extend3/points.jsonl" --workers 4 --out "$PREFIX-characterize3" > "$PREFIX-characterize3/stdout.log" 2>&1
mkdir -p "$PREFIX-tune3"
nice -n 10 "$PY" "$SCRIPT" tune --L 120 --input "$PREFIX-characterize3/points.jsonl" --count 60 --workers 4 --out "$PREFIX-tune3" > "$PREFIX-tune3/stdout.log" 2>&1
mkdir -p "$PREFIX-optimize3"
nice -n 10 "$PY" "$SCRIPT" optimize --L 120 --input "$PREFIX-characterize3/points.jsonl" --count 32 --workers 4 --out "$PREFIX-optimize3" > "$PREFIX-optimize3/stdout.log" 2>&1
cat "$PREFIX-tune3/designs.jsonl" "$PREFIX-optimize3/designs.jsonl" > research/lowdesign/codex/refined3.jsonl
mkdir -p "$PREFIX-diagnose3"
nice -n 10 "$PY" "$SCRIPT" diagnose --L 120 --input research/lowdesign/codex/refined3.jsonl --workers 4 --out "$PREFIX-diagnose3" > "$PREFIX-diagnose3/stdout.log" 2>&1
for phase in extend3 characterize3 tune3 optimize3 diagnose3; do
    nice -n 10 "$PY" builder/ldos_score.py "$PREFIX-$phase/designs.jsonl" --ceiling 687.16316 --no-dense > "$PREFIX-$phase/score.log" 2>&1
done
nice -n 10 "$PY" builder/ldos_score.py "$PREFIX-loss-probe2/designs.jsonl" --ceiling 205.11629 --no-dense > "$PREFIX-loss-probe2/score.log" 2>&1
