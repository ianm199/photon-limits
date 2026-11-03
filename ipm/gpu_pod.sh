#!/usr/bin/env bash
# ldos_ipm_gpu.py on a Runpod GPU (BOUNDS_POD_SLOT picks the slot), certified on the pod's CPU.
#
#   ipm/gpu_pod.sh setup "L1 L2"          # push code, specs, G files; venv with CuPy; build the certifier
#   ipm/gpu_pod.sh build-g L_CELLS NAME   # build a dense G on the pod (builder/ldos_g.py) with kappa specs for 1e-2, 1e-4
#   JOBS="tag:spec:gfile:limit_s[:extra]" ipm/gpu_pod.sh run   # sequential on the GPU, each certified after
#   ipm/gpu_pod.sh check
#
# Paths in JOBS are relative to /workspace/in. extra: solver flags with commas for spaces.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/.." && pwd)
POD="$BOUNDS/pod/runpod_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
HW=${HW:-H100SXM}

case "${1:-}" in
  setup)
    tar -C "$BOUNDS" -czf /tmp/ipm-gpu-src.tgz --exclude=target --exclude=__pycache__ \
      ipm/ldos_ipm.py ipm/ldos_ipm_gpu.py builder/ldos_dense_spec.py ipm/remap_kappa.py builder/ldos.py builder/ldos_g.py \
      certifier/src certifier/Cargo.toml certifier/Cargo.lock
    files=(/tmp/ipm-gpu-src.tgz "$HERE"/specs/*.json)
    for L in ${2:-}; do files+=("$BOUNDS/instances/dense/ldos-$L.G.c128"); done
    "$POD" ssh "mkdir -p /workspace/in /workspace/runs /workspace/src"
    "$POD" push "${files[@]}"
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/ipm-gpu-src.tgz
      export DEBIAN_FRONTEND=noninteractive; apt-get update -q >/dev/null && apt-get install -y -q python3 python3-venv jq time >/dev/null
      (python3 -m venv /workspace/venv || { apt-get update -q && apt-get install -y -q python3-venv && python3 -m venv /workspace/venv; }) >/dev/null
      /workspace/venv/bin/pip install -q numpy scipy
      /workspace/venv/bin/pip install -q cupy-cuda13x || /workspace/venv/bin/pip install -q "cupy-cuda12x[ctk]"
      /workspace/venv/bin/python -c "import cupy, cupyx.scipy.sparse.linalg; a = cupy.eye(4); print(cupy.__version__, cupy.cuda.runtime.getDeviceProperties(0)[\"name\"], float((a @ a).sum()))"
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"; (cd certifier && cargo build --release -q)
      nproc; free -g | head -2; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader'
    ;;
  build-g)
    L=${2:?}; NAME=${3:?}
    "$POD" ssh "cd /workspace && mkdir -p in/dense && nohup /workspace/venv/bin/python -I src/builder/ldos_g.py --L-cells $L --out in/dense --name $NAME --kappa-for 1e-2 1e-4 > in/dense/$NAME.build.log 2>&1 < /dev/null & echo started"
    ;;
  run)
    script="set -u; cd /workspace"
    for j in ${JOBS:?}; do
      IFS=: read -r tag spec gfile lim extra <<<"$j"
      extra=${extra:-}; extra=${extra//,/ }
      P="runs/${STAMP}-${HW}-l1route-${tag}-ipm-gpu"
      script+="
mkdir -p $P
echo '{\"solver\": \"ipm/ldos_ipm_gpu.py\", \"spec\": \"$spec\", \"predicted_s\": $((lim / 2)), \"time_limit_s\": $lim, \"max_iter\": 150, \"args\": \"$extra\"}' > $P/config.json
PYTHONUNBUFFERED=1 timeout $((lim + 600)) /workspace/venv/bin/python -I src/ipm/ldos_ipm_gpu.py --device gpu --spec in/$spec --g in/$gfile --out $P --time-limit $lim $extra > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code
Y=$P/y.npy; [ -f \$Y ] || Y=$P/y_last.npy
/usr/bin/time -v src/certifier/target/release/certify dense-ldos --spec in/$spec --g in/$gfile --threads \$(nproc) --y \$Y > $P/cert.json 2> $P/cert.log"
    done
    script+="
echo done > runs/${STAMP}-gpu-DONE"
    printf '%s\n' "$script" > "/tmp/ipm-gpu-${STAMP}.sh"
    "$POD" push "/tmp/ipm-gpu-${STAMP}.sh"
    "$POD" ssh "cd /workspace && (nohup bash in/ipm-gpu-${STAMP}.sh > ipm-gpu-${STAMP}.log 2>&1 < /dev/null &) ; echo started ${STAMP}"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *-ipm-gpu; do echo \"== \$d\"; tail -1 \$d/trace.jsonl 2>/dev/null | jq -c '[.it,.dobj,.pinf,.dinf,.gap,.ap,.ad,.iter_s,.wall,.stop]'; [ -s \$d/cert.json ] && jq -c '{status,certified_physical_bound,lambda_min_lower_bound,c:.correction.applied}' \$d/cert.json; tail -1 \$d/stderr.txt; done; ls *-DONE 2>/dev/null; nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv,noheader"
    ;;
  *)
    sed -n '2,9p' "$0"; exit 1 ;;
esac
