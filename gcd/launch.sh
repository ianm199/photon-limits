#!/usr/bin/env bash
# launch.sh L TAG MAX_CSTRT MAX_ITER PREDICTED_S [THREADS] [IMCHI] : one GCD run in the background, run dir /workspace/runs/gcd-L<L>-imchi<..>-<TAG>
L=$1; TAG=$2; MC=$3; MI=$4; PS=$5; TH=${6:-12}; IMCHI=${7:-1e-2}
D=/workspace/runs/gcd-L$L-imchi$IMCHI-$TAG; mkdir -p $D
echo "{\"predicted_s\": $PS, \"L\": $L, \"imchi\": $IMCHI, \"max_cstrt\": $MC, \"max_iter\": $MI, \"threads\": $TH}" > $D/config.json
cd /workspace/in
EPS=${EPS:-0} INIT_D=${INIT_D:-} OMP_NUM_THREADS=$TH OPENBLAS_NUM_THREADS=$TH PYTHONUNBUFFERED=1 nohup stdbuf -oL -eL /workspace/dv/bin/python gcd_run.py $L $IMCHI $D $MI 1e-6 $MC > $D/stdout.txt 2> $D/stderr.txt < /dev/null &
echo "$D pid $!"
