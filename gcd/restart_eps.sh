#!/usr/bin/env bash
# restart_eps.sh L L_CELLS EPS THREADS PRED_S [SRC_TAG] : warm-start an eps-shifted GCD run from the newest
# checkpoint (or final d.npy) of run gcd-L<L>-imchi1e-2-<SRC_TAG> (default a10), and start its certification loop.
L=$1; LC=$2; E=$3; TH=$4; PS=$5; ST=${6:-a10}
SRC=/workspace/runs/gcd-L$L-imchi1e-2-$ST
LD=$(ls -t $SRC/d.npy $SRC/d_it*.npy 2>/dev/null | head -1)
echo "warm start $LD"
EPS=$E INIT_D=$LD CKPT_S=600 bash /workspace/in/launch.sh $L eps$E 10 60 $PS $TH
(MARGIN=1e-6 nohup bash /workspace/in/cert_loop.sh /workspace/runs/gcd-L$L-imchi1e-2-eps$E $LC 1e-2 > /dev/null 2>&1 < /dev/null &)
