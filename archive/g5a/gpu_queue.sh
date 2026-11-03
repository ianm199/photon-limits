#!/usr/bin/env bash
# Runs on the pod: executes GPU jobs one at a time, in file-name order, from /workspace/q/*.job.
# Each job file holds the arguments of solve.sh, one per line:
#   culorads
#   /workspace/in/X.dat-s
#   <label>
#   [extra solver args...]
# with TIME_LIMIT=<s> as an optional first line. A job moves to .running, then .done; its
# run directory is printed into the .done file. Add jobs at any time; the runner exits when
# the queue stays empty for IDLE_EXIT seconds (default 60).
set -uo pipefail
Q=/workspace/q
mkdir -p "$Q"
idle=0
while :; do
  job=$(ls "$Q"/*.job 2>/dev/null | sort | head -1)
  if [[ -z "$job" ]]; then
    sleep 10; idle=$((idle + 10))
    [[ $idle -ge ${IDLE_EXIT:-60} ]] && { echo "queue empty, exiting"; exit 0; }
    continue
  fi
  idle=0
  base=${job%.job}
  mv "$job" "$base.running"
  mapfile -t args < "$base.running"
  tl=600
  if [[ "${args[0]}" == TIME_LIMIT=* ]]; then tl=${args[0]#TIME_LIMIT=}; args=("${args[@]:1}"); fi
  echo "$(date -u +%FT%TZ) start $(basename "$base"): ${args[*]}"
  TIME_LIMIT=$tl bash /workspace/bin/solve.sh "${args[@]}" > "$base.log" 2>&1
  rc=$?
  { cat "$base.running"; echo "rc=$rc"; grep '^RUN_DIR=' "$base.log"; } > "$base.done"
  rm -f "$base.running"
  echo "$(date -u +%FT%TZ) done $(basename "$base") rc=$rc $(grep '^RUN_DIR=' "$base.log")"
done
