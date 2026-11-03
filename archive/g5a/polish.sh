#!/usr/bin/env bash
# Runs on the pod: warm-started solver-rs polish of one dual, in the background.
#   polish.sh <instance-name> <y-file> <tag> <target-bound> [time-limit-s]
# Expects /workspace/in/<instance>.dat-s and .json, and solver-rs + certifier built under /workspace/src
# (git archive of the committed tree). Writes /workspace/runs/<UTC>-<host type>-<instance>-solver-rs-polish-<tag>/.
# Same options as archive/solver-rs/scripts/pod_polish.sh: f64, row scaling, stop at the target or after 40 outer
# iterations without a better predicted certified bound, certifier every 10 outer iterations.
set -euo pipefail
INST=$1; Y=$2; TAG=$3; TARGET=$4; TL=${5:-10800}
TYPE=$(curl -s -m 2 http://169.254.169.254/latest/meta-data/instance-type || echo pod)
RUN=/workspace/runs/$(date -u +%Y%m%dT%H%M%SZ)-$TYPE-$INST-solver-rs-polish-$TAG
mkdir -p "$RUN"
cp "$Y" "$RUN/warm_y.${Y##*.}"
cd /workspace
OPENBLAS_NUM_THREADS=1 nohup timeout "$TL" src/solver-rs/target/release/solver-solve \
  --sdpa in/$INST.dat-s --meta in/$INST.json --out "$RUN" --row-scaling --max-outer 400 \
  --target-bound "$TARGET" --patience 40 --certifier src/certifier/target/release/certify --certify-every 10 \
  --warm-y "$Y" > "$RUN/stdout.txt" 2> "$RUN/stderr.txt" < /dev/null &
echo "$RUN"
