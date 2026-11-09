#!/usr/bin/env bash
# lowloss_job.sh NAME L IMCHI PREDICTED_S TIME_LIMIT_S [fast.py args...] : runs on the GPU pod.
# One gcd/fast.py --gpu run in /workspace/runs/$STAMP-h100-gcdlow-NAME. A CPU loop beside it certifies
# the newest checkpoint d_it*.npy as each appears and, once the solve ends, the final and best fields.
# The solve returns as soon as it ends; the final certificates finish in the background (DONE marks them).
set -uo pipefail
NAME=$1 L=$2 IM=$3 PS=$4 TL=$5; shift 5
W=/workspace; D=$W/runs/${STAMP:?}-h100-gcdlow-$NAME; mkdir -p $D
echo "{\"predicted_s\": $PS, \"L\": $L, \"imchi\": $IM, \"time_limit_s\": $TL, \"args\": \"$*\"}" > $D/config.json
LC=$(python3 -c "print(int(round($L * 40)))")
nohup bash $W/in/lowloss_cert.sh $D $LC $IM > $D/cert_loop.log 2>&1 < /dev/null &
cd $W/in
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONUNBUFFERED=1 timeout $((TL * 2 + 600)) \
  /usr/bin/time -f "%e %M" -o $D/solve_time.txt $W/dv/bin/python fast.py $L $IM $D --time-limit $TL --gpu "$@" \
  > $D/stdout.txt 2> $D/stderr.txt < /dev/null
echo "exit $?" >> $D/solve_time.txt
touch $D/SOLVED
