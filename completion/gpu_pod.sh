#!/usr/bin/env bash
# cipm.py --device gpu on one GPU pod (slot BOUNDS_POD_SLOT, default completion-gpu): Runpod by
# default, or an AWS Sandbox GPU with POD_SCRIPT=pod/bounds_pod.sh (g6.xlarge L4 is its default).
#
#   completion/gpu_pod.sh setup "field-L0p5-imchi2 field-L4-imchi2"   # code, instances, venv, in the background
#   completion/gpu_pod.sh worker                                       # warm worker on /workspace/q
#   completion/gpu_pod.sh job TAG PREDICTED_S LIMIT_S instance [cipm flags...]
#   completion/gpu_pod.sh check
#
# Certification happens on the desktop (certify sparse-ldos needs only the spec and y).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/.." && pwd)
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-completion-gpu}
POD="${POD_SCRIPT:-$BOUNDS/pod/runpod_pod.sh}"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
HW=${HW:-H100SXM}
PY=/workspace/venv/bin/python

case "${1:-}" in
  setup)
    files=("$HERE/cipm.py" "$HERE/chordal.py" "$HERE/devops.py" "$HERE/amap.py" "$HERE/worker.py" "$HERE/field.py" "$HERE/mirror.py" "$BOUNDS/ipm/ldos_ipm.py")
    for name in ${2:?}; do files+=("$BOUNDS/instances/field/$name".json "$BOUNDS/instances/field/$name".*.bin); done
    "$POD" ssh 'S=$([ "$(id -u)" = 0 ] || echo sudo); $S mkdir -p /workspace && $S chown "$(id -un)" /workspace && mkdir -p /workspace/in /workspace/runs /workspace/q'
    "$POD" push "${files[@]}"
    "$POD" ssh 'cat > /workspace/setup.sh <<"EOS"
set -e
export DEBIAN_FRONTEND=noninteractive
S=$([ "$(id -u)" = 0 ] || echo sudo)
$S apt-get -o DPkg::Lock::Timeout=600 update -q >/dev/null
$S env DEBIAN_FRONTEND=noninteractive apt-get -o DPkg::Lock::Timeout=600 install -y -q python3 python3-venv python3-dev build-essential libsuitesparse-dev pkg-config jq >/dev/null
python3 -m venv /workspace/venv
/workspace/venv/bin/pip install -q numpy scipy packaging cython meson-python meson ninja setuptools wheel
CFLAGS="-I/usr/include/suitesparse" /workspace/venv/bin/pip install -q --no-build-isolation scikit-sparse==0.5.0
/workspace/venv/bin/pip install -q cupy-cuda13x || /workspace/venv/bin/pip install -q "cupy-cuda12x[ctk]"
/workspace/venv/bin/python -c "import cupy, cupyx.scipy.linalg, sksparse.cholmod; a = cupy.eye(4); print(cupy.__version__, cupy.cuda.runtime.getDeviceProperties(0)[\"name\"], float((a @ a).sum()))"
echo SETUP-OK
EOS
cd /workspace && nohup bash setup.sh > setup.log 2>&1 < /dev/null & echo started'
    ;;
  worker)
    "$POD" ssh "cd /workspace && mkdir -p q runs/${STAMP}-${HW}-completion-worker && (PYTHONUNBUFFERED=1 OMP_NUM_THREADS=\${THREADS:-8} OPENBLAS_NUM_THREADS=\${THREADS:-8} nohup $PY in/worker.py --queue q > runs/${STAMP}-${HW}-completion-worker/stdout.txt 2>&1 < /dev/null &); echo worker runs/${STAMP}-${HW}-completion-worker"
    ;;
  job)
    tag=${2:?}; pred=${3:?}; lim=${4:?}; inst=${5:?}; shift 5
    P="runs/${STAMP}-${HW}-completion-${tag}"
    argv=$(printf '%s\n' --inst "in/$inst.json" --out "$P" --time-limit "$lim" --device gpu "$@" | jq -R . | jq -sc '{argv: .}')
    "$POD" ssh "cd /workspace && mkdir -p $P && echo '{\"predicted_s\": $pred, \"limit_s\": $lim, \"instance\": \"$inst\", \"host\": \"$HW\"}' > $P/config.json && echo '$argv' > q/${STAMP}-${tag}.json && echo queued $P"
    ;;
  check)
    "$POD" ssh "cd /workspace; tail -2 setup.log 2>/dev/null; ls q; for d in runs/*-completion-*; do [ -f \$d/config.json ] || continue; echo \"== \$d\"; grep -v heartbeat \$d/trace.jsonl 2>/dev/null | tail -1 | jq -c '[.it,.dobj,.pinf,.dinf,.gap,.defect,.ap,.ad,.iter_s,.wall,.stop]'; tail -1 \$d/trace.jsonl 2>/dev/null | grep heartbeat; done; tail -3 runs/*-completion-worker/stdout.txt; nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader; uptime"
    ;;
  *)
    sed -n '2,9p' "$0"; exit 1 ;;
esac
