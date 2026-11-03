#!/usr/bin/env bash
# Local driver: run one `solve` on the current slot's pod while nvidia-smi samples GPU and memory utilization every
# 2 s, then put the samples (gpu-util-mem.csv) and host info (host.txt) into the run folder on the pod.
#   BOUNDS_POD_SLOT=g3 archive/culorads/g3/run_sampled.sh <instance.dat-s> <label> [extra cuLoRADS args]
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
POD="$HERE/../../../pod/bounds_pod.sh"
INSTANCE="$1"; LABEL="$2"; shift 2
"$POD" ssh "rm -f /workspace/g3-sample.csv /workspace/g3-sample.pid
  nohup nvidia-smi --query-gpu=timestamp,utilization.gpu,utilization.memory,memory.used,power.draw,clocks.sm,clocks.mem --format=csv -l 2 > /workspace/g3-sample.csv 2>&1 < /dev/null &
  echo \$! > /workspace/g3-sample.pid
  sleep 1"
OUT=$(mktemp)
TIME_LIMIT="${TIME_LIMIT:-3600}" "$POD" solve culorads "$INSTANCE" "$LABEL" "$@" 2>&1 | tee "$OUT"
RUN=$(sed -n 's/^RUN_DIR=//p' "$OUT" | tail -1)
"$POD" ssh "kill \$(cat /workspace/g3-sample.pid) || true; sleep 1
  mv /workspace/g3-sample.csv '$RUN/gpu-util-mem.csv'
  { lscpu | grep -E 'Model name|^CPU\(s\)|MHz'; nvidia-smi -q -d CLOCK | sed -n '/Max Clocks/,/Max Customer/p'; nvidia-smi --query-gpu=name,memory.total,clocks.max.sm,clocks.max.mem --format=csv; } > '$RUN/host.txt'"
echo "SAMPLED_RUN_DIR=$RUN"
