#!/usr/bin/env bash
# One cuLoRADS solve per pod for G5a (BOUNDS_POD_SLOT and AWS_REGION pick the pod).
#   archive/g5a/culorads_pod.sh <instance-name> <limit-s> <label> [extra cuLoRADS args]
# Brings the pod up with a TTL of limit + 40 min, installs cuLoRADS, pushes the instance and starts
# solve.sh in the background with --timeSecLimit <limit> and an outer timeout 1800 s longer, so cuLoRADS
# finishes its own dual check and writes out.mat before anything kills it.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/../.." && pwd)
POD="$HERE/pod/bounds_pod.sh"
INST=$1; LIMIT=$2; LABEL=$3; shift 3
TTL=$(( LIMIT / 60 + 40 ))
"$POD" up "${TYPE:-g6e.xlarge}" "$TTL"
SOLVERS=culorads "$POD" install > /dev/null
"$POD" push "$HERE/instances/$INST.dat-s" > /dev/null
"$POD" ssh "sha256sum /workspace/in/$INST.dat-s; nohup env TIME_LIMIT=$((LIMIT + 1800)) bash /workspace/bin/solve.sh culorads /workspace/in/$INST.dat-s $LABEL --timeSecLimit $LIMIT $* > /workspace/solve-$LABEL.log 2>&1 < /dev/null & echo started"
