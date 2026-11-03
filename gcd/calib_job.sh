#!/usr/bin/env bash
# calib_job.sh NAME L IMCHI K THREADS PREDICTED_S TIME_LIMIT_S [calib_run.py args...] : runs on the pod.
# One GCD calibration point in /workspace/runs/$STAMP-$TYPE-gcdcal-NAME, then certifies its final and
# best multiplier fields with `certify sparse-ldos` (calib_cert.sh). Wall time and peak RSS of the
# solve come from /usr/bin/time in solve_time.txt.
set -uo pipefail
NAME=$1 L=$2 IM=$3 K=$4 TH=$5 PS=$6 TL=$7; shift 7
W=/workspace; D=$W/runs/${STAMP:?}-${TYPE:?}-gcdcal-$NAME; mkdir -p $D
echo "{\"predicted_s\": $PS, \"L\": $L, \"imchi\": $IM, \"max_cstrt\": $K, \"threads\": $TH, \"time_limit_s\": $TL, \"args\": \"$*\"}" > $D/config.json
cd $W/in
OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH PYTHONUNBUFFERED=1 timeout $((TL * 2 + 300)) stdbuf -oL -eL \
  /usr/bin/time -f "%e %M" -o $D/solve_time.txt $W/dv/bin/python calib_run.py $L $IM $D --max-c $K --time-limit $TL "$@" \
  > $D/stdout.txt 2> $D/stderr.txt < /dev/null
echo "exit $?" >> $D/solve_time.txt
LC=$(python3 -c "print(int(round($L * 40)))")
for which in final best; do bash $W/in/calib_cert.sh $D $LC $IM $which; done
touch $D/DONE
