#!/bin/bash
# Runs on the pod: metrics loggers, then the two venvs in parallel, then the job runner.
set -u
STAMP=$1; W=/workspace; M=$W/runs/$STAMP-H100-metrics
mkdir -p $M $W/q $W/src
nohup nvidia-smi --query-gpu=timestamp,utilization.gpu,utilization.memory,memory.used,power.draw,clocks.sm,temperature.gpu \
  --format=csv,noheader -lms 1000 > $M/gpu.csv 2>&1 < /dev/null &
nohup vmstat -t -n 5 > $M/host.txt 2>&1 < /dev/null &
(nproc; free -g; nvidia-smi; lscpu | head -20) > $M/host_info.txt 2>&1
nohup bash $W/in/runner.sh > $W/q/runner.out 2>&1 < /dev/null &
export DEBIAN_FRONTEND=noninteractive
sudo -E apt-get update -q >/dev/null && sudo -E apt-get install -y -q python3-venv python3-dev build-essential libsuitesparse-dev libopenblas-dev pkg-config jq > $W/apt.log 2>&1
mkdir -p $W/src/dolphindes && tar -C $W/src/dolphindes -xzf $W/in/dolphindes.tgz
( set -e; python3 -m venv $W/dv
  $W/dv/bin/pip -q install "numpy<2.3" scipy "scikit-sparse<0.5" matplotlib cupy-cuda13x "nvmath-python[cu13]"
  $W/dv/bin/pip -q install --no-deps -e $W/src/dolphindes
  $W/dv/bin/python -c "import sksparse.cholmod, cupy, nvmath, dolphindes; print('ok', cupy.__version__, nvmath.__version__)"
  touch $W/dv-ok ) > $W/dv.log 2>&1 &
( set -e; python3 -m venv $W/venv
  $W/venv/bin/pip install -q numpy scipy packaging cython meson-python meson ninja setuptools wheel
  CFLAGS="-I/usr/include/suitesparse" $W/venv/bin/pip install -q --no-build-isolation scikit-sparse==0.5.0
  $W/venv/bin/pip install -q cupy-cuda13x
  $W/venv/bin/python -c "import cupy, cupyx.scipy.linalg, sksparse.cholmod; a = cupy.eye(4); print(cupy.__version__, cupy.cuda.runtime.getDeviceProperties(0)['name'], float((a @ a).sum()))"
  touch $W/venv-ok ) > $W/venv.log 2>&1 &
wait
echo SETUP-DONE
