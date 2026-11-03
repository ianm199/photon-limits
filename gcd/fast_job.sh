#!/usr/bin/env bash
# fast_job.sh NAME L IMCHI THREADS PREDICTED_S TIME_LIMIT_S [fast.py args...] : runs on the pod.
# One gcd/fast.py run in /workspace/runs/$STAMP-$TYPE-gcdfast-NAME, then certifies its final and best
# multiplier fields with `certify sparse-ldos` (calib_cert.sh).
set -uo pipefail
NAME=$1 L=$2 IM=$3 TH=$4 PS=$5 TL=$6; shift 6
W=/workspace; D=$W/runs/${STAMP:?}-${TYPE:?}-gcdfast-$NAME; mkdir -p $D
echo "{\"predicted_s\": $PS, \"L\": $L, \"imchi\": $IM, \"threads\": $TH, \"time_limit_s\": $TL, \"args\": \"$*\"}" > $D/config.json
cd $W/in
OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH MKL_NUM_THREADS=$TH PYTHONUNBUFFERED=1 timeout $((TL * 2 + 300)) stdbuf -oL -eL \
  /usr/bin/time -f "%e %M" -o $D/solve_time.txt $W/dv/bin/python fast.py $L $IM $D --time-limit $TL "$@" \
  > $D/stdout.txt 2> $D/stderr.txt < /dev/null
echo "exit $?" >> $D/solve_time.txt
LC=$(python3 -c "print(int(round($L * 40)))")
for which in final best; do bash $W/in/calib_cert.sh $D $LC $IM $which; done
touch $D/DONE
