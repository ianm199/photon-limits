#!/usr/bin/env bash
# chain_job.sh NAME L IMCHI THREADS "K1:S1 K2:S2 ..." [calib_run.py args...] : runs on the pod.
# Warm-start chain: stage i runs GCD with cap Ki for Si seconds, seeded (calib_run.py --init-d) with
# the best multiplier field of stage i-1. Each stage is its own run dir NAME-sI-kKi; the chain's
# wall clock is the sum of the stages. Every stage is certified (calib_cert.sh).
set -uo pipefail
NAME=$1 L=$2 IM=$3 TH=$4 STAGES=$5; shift 5
W=/workspace; PREV=; i=0
for st in $STAGES; do
  i=$((i + 1)); K=${st%%:*}; S=${st##*:}
  D=$W/runs/${STAMP:?}-${TYPE:?}-gcdcal-$NAME-s$i-k$K; mkdir -p $D
  echo "{\"predicted_s\": $S, \"L\": $L, \"imchi\": $IM, \"max_cstrt\": $K, \"threads\": $TH, \"time_limit_s\": $S, \"chain\": \"$NAME\", \"stage\": $i, \"init_d\": \"$PREV\", \"args\": \"$*\"}" > $D/config.json
  cd $W/in
  OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH PYTHONUNBUFFERED=1 timeout $((S * 2 + 300)) stdbuf -oL -eL \
    /usr/bin/time -f "%e %M" -o $D/solve_time.txt $W/dv/bin/python calib_run.py $L $IM $D --max-c $K --time-limit $S \
    ${PREV:+--init-d $PREV} "$@" > $D/stdout.txt 2> $D/stderr.txt < /dev/null
  LC=$(python3 -c "print(int(round($L * 40)))")
  for which in final best; do bash $W/in/calib_cert.sh $D $LC $IM $which; done
  touch $D/DONE
  PREV=$D/d_best.npy
done
