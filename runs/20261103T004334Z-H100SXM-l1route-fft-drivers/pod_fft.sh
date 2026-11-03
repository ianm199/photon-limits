#!/usr/bin/env bash
# Pod side: FFT-product gates (old vs new on the same G, certified on the pod CPU) and 3λ timing bursts.
set -u
cd /workspace
STAMP=$1
PY=/workspace/venv/bin/python
CERT=src/certifier/target/release/certify
mkdir -p runs
$PY -I - > runs/$STAMP-potrs-check.txt 2>&1 <<'PY'
import sys; sys.path.insert(0, "src/ipm")
import numpy as np, cupy as cp
from ldos_ipm_gpu import Backend
be = Backend("gpu")
rng = np.random.default_rng(0)
for n in (5, 1000, 3001):
    A = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    S = cp.asarray(A @ A.conj().T + n * np.eye(n))
    W = be.chol_inv(be.chol(S))
    print(n, float(cp.abs(W @ S - cp.eye(n)).max()), float(cp.abs(W - W.conj().T).max()))
PY
(nohup $PY -I src/builder/ldos_g.py --L-cells 120 --out in/dense --name ldos-L3 --kappa-for 1e-2 1e-4 > runs/$STAMP-L3-build.log 2>&1 < /dev/null &)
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
for v in old fft; do job L1-imchi2 $v ldos-L1-imchi2.json ldos-L1.G.c128 120 1 --eps 1e-10 --dstall 1e-10; done
for v in old fft; do job L1-imchi4 $v ldos-L1-imchi4-k.json ldos-L1.G.c128 120 1 --eps 2e-11 --dstall 1e-10; done
for v in old fft fftlow; do job L2-imchi2 $v ldos-L2-imchi2-k.json ldos-L2.G.c128 400 1 --eps 1e-8 --dstall 1e-10; done
for v in old fft; do job L2-imchi4 $v ldos-L2-imchi4-k.json ldos-L2.G.c128 500 1 --eps 1e-12 --x0 1e5 --s0 1e3 --dstall 1e-10 --max-iter 150; done
until [ -f in/dense/ldos-L3.G.c128 ] && ! pgrep -f ldos_g.py > /dev/null; do sleep 5; done
sha256sum in/dense/ldos-L3.G.c128 > runs/$STAMP-L3-sha.txt
cp in/ldos-L3-imchi2-k.json in/dense/
for v in old dense fft fftlow; do job L3-imchi2-timing $v dense/ldos-L3-imchi2-k.json dense/ldos-L3.G.c128 300 0 --eps 1e-8 --max-iter 6; done
while pgrep -f "certify dense-ldos" > /dev/null; do sleep 5; done
echo done > runs/$STAMP-fft-DONE
