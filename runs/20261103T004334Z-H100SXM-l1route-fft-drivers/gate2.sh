#!/usr/bin/env bash
# Pod side: gates for the S-from-y fix. gate2.sh STAMP
set -u
cd /workspace
STAMP=$1
PY=/workspace/venv/bin/python
CERT=src/certifier/target/release/certify
job() { # tag variant spec g limit cert args...
  tag=$1 var=$2 spec=$3 g=$4 lim=$5 cert=$6; shift 6
  P=runs/${STAMP}-H100SXM-l1route-fft-${tag}-${var}
  mkdir -p $P
  case $var in old) py=src/ipm/ldos_ipm_gpu_before.py; extra="";; dense) py=src/ipm/ldos_ipm_gpu.py; extra="--gop dense";;
    fft) py=src/ipm/ldos_ipm_gpu.py; extra="";; fftlow) py=src/ipm/ldos_ipm_gpu.py; extra="--lowmem";; esac
  echo "{\"solver\": \"$py\", \"spec\": \"$spec\", \"predicted_s\": $((lim / 2)), \"time_limit_s\": $lim, \"max_iter\": 150, \"args\": \"$* $extra\"}" > $P/config.json
  PYTHONUNBUFFERED=1 timeout $((lim + 300)) $PY -I $py --device gpu --spec in/$spec --g in/$g --out $P --time-limit $lim "$@" $extra > $P/stdout.txt 2> $P/stderr.txt; echo $? > $P/exit-code
  if [ "$cert" = 1 ]; then
    Y=$P/y.npy; [ -f $Y ] || Y=$P/y_last.npy
    (/usr/bin/time -v $CERT dense-ldos --spec in/$spec --g in/$g --threads 16 --y $Y > $P/cert.json 2> $P/cert.log &)
  fi
}
while pgrep -f "ldos_ipm_gpu" > /dev/null; do sleep 2; done
job L1-imchi2 fft ldos-L1-imchi2.json ldos-L1.G.c128 120 1 --eps 1e-10 --dstall 1e-10
job L1-imchi4 fft ldos-L1-imchi4-k.json ldos-L1.G.c128 120 1 --eps 2e-11 --dstall 1e-10
job L2-imchi2 fft ldos-L2-imchi2-k.json ldos-L2.G.c128 400 1 --eps 1e-8 --dstall 1e-10
job L2-imchi4 fft ldos-L2-imchi4-k.json ldos-L2.G.c128 500 1 --eps 1e-12 --x0 1e5 --s0 1e3 --dstall 1e-10 --max-iter 150
while pgrep -f "certify dense-ldos" > /dev/null; do sleep 5; done
echo done > runs/$STAMP-gate2-DONE
