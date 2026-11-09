#!/usr/bin/env bash
# lowloss_seq.sh STAMP JOBFILE : runs on the GPU pod. Runs gcd/lowloss_job.sh jobs one at a time, one
# process on the GPU. Each JOBFILE line is "NAME L IMCHI PREDICTED_S TIME_LIMIT_S fast.py-args...".
# A job whose NAME appears in /workspace/skip is skipped, so the queue can be trimmed while it runs.
set -uo pipefail
export STAMP=$1; JOBS=$2
while read -r NAME L IM PS TL ARGS; do
  [ -z "$NAME" ] && continue
  grep -qx "$NAME" /workspace/skip 2>/dev/null && continue
  # shellcheck disable=SC2086
  bash /workspace/in/lowloss_job.sh $NAME $L $IM $PS $TL $ARGS
done < $JOBS
