#!/usr/bin/env bash
# gpu_seq.sh STAMP JOBFILE : runs on the GPU pod. Runs gcd/fast.py jobs one at a time (one process per
# GPU; concurrent CUDA contexts slow cuDSS several-fold). Each JOBFILE line is
# "NAME TIME_LIMIT_S L IMCHI fast.py-args..."; runs land in /workspace/runs/STAMP-h100-gcdfast-NAME.
set -uo pipefail
STAMP=$1 JOBS=$2; W=/workspace
while read -r NAME TL L IM ARGS; do
  [ -z "$NAME" ] && continue
  D=$W/runs/$STAMP-h100-gcdfast-$NAME; mkdir -p $D
  echo "{\"predicted_s\": $TL, \"L\": $L, \"imchi\": $IM, \"time_limit_s\": $TL, \"args\": \"$ARGS\"}" > $D/config.json
  cd $W/in
  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 PYTHONUNBUFFERED=1 timeout $((TL * 2 + 600)) \
    $W/dv/bin/python fast.py $L $IM $D --time-limit $TL --gpu $ARGS > $D/stdout.txt 2>&1 < /dev/null
  echo "exit $?" > $D/DONE
done < $JOBS
