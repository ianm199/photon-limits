#!/bin/bash
# mkjob.sh gcd  FILE STAMP NAME L IMCHI PREDICTED_S TIME_LIMIT_S [fast.py args...]
# mkjob.sh cipm FILE STAMP TAG INSTANCE PREDICTED_S TIME_LIMIT_S [cipm.py args...]
set -eu
kind=$1 f=$2 stamp=$3; shift 3
case $kind in
gcd)
  name=$1 L=$2 im=$3 ps=$4 tl=$5; shift 5
  cat > $f <<EOS
set -uo pipefail
while [ ! -e /workspace/dv-ok ]; do sleep 5; done
D=/workspace/runs/$stamp-H100-gcdfast-$name; mkdir -p \$D
echo '{"predicted_s": $ps, "L": $L, "imchi": $im, "time_limit_s": $tl, "host": "p5.4xlarge", "args": "$*"}' > \$D/config.json
cd /workspace/in/gcd
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 PYTHONUNBUFFERED=1 timeout $((tl * 2 + 600)) \\
  /usr/bin/time -f "%e %M" -o \$D/solve_time.txt /workspace/dv/bin/python fast.py $L $im \$D --time-limit $tl --gpu $* \\
  > \$D/stdout.txt 2>&1 < /dev/null
echo "exit \$?" >> \$D/solve_time.txt
EOS
  ;;
cipm)
  tag=$1 inst=$2 ps=$3 tl=$4; shift 4
  cat > $f <<EOS
set -uo pipefail
while [ ! -e /workspace/venv-ok ]; do sleep 5; done
for i in {1..360}; do [ -e /workspace/in/inst/$inst.json ] && break; sleep 5; done
D=/workspace/runs/$stamp-H100-completion-$tag; mkdir -p \$D
echo '{"predicted_s": $ps, "limit_s": $tl, "instance": "$inst", "host": "p5.4xlarge", "args": "$*"}' > \$D/config.json
cd /workspace/in/completion
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONUNBUFFERED=1 timeout $((tl * 2 + 600)) \\
  /usr/bin/time -f "%e %M" -o \$D/solve_time.txt /workspace/venv/bin/python cipm.py --inst /workspace/in/inst/$inst.json \\
  --out \$D --time-limit $tl --device gpu $* > \$D/stdout.txt 2>&1 < /dev/null
echo "exit \$?" >> \$D/solve_time.txt
EOS
  ;;
esac
