#!/usr/bin/env bash
# Mirror-symmetry runs of ldos_ipm_gpu.py --mirror on one Runpod GPU (BOUNDS_POD_SLOT picks the slot).
#
#   ipm/sym_pod.sh setup              # push code; venv with CuPy and the certifier build, in the background
#   ipm/sym_pod.sh build "41 81 121"  # odd-cell instances, Im chi 1e-2, mirror-averaged, in the background
#   ipm/sym_pod.sh worker             # warm bench_worker on /workspace/q
#   ipm/sym_pod.sh job FILE.json...   # queue worker jobs
#   JOBS="tag:L:eps:limit_s[:extra]" ipm/sym_pod.sh solve   # sequential full solves, each certified after
#   ipm/sym_pod.sh check
#
# Instances on the pod: /workspace/in/inst/symavg-L<L>-imchi2.{dense.json,G.c128}. extra: solver flags,
# commas for spaces. Every solve writes config.json with predicted_s = limit_s / 2.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/.." && pwd)
POD="$BOUNDS/pod/runpod_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
HW=${HW:-H100SXM}
PY=/workspace/venv/bin/python

case "${1:-}" in
  setup)
    tar -C "$BOUNDS" -czf /tmp/sym-src.tgz --exclude=target --exclude=__pycache__ \
      ipm/ldos_ipm.py ipm/ldos_ipm_gpu.py ipm/bench_worker.py ipm/mirror_match.py builder/ldos_dense_spec.py \
      builder/ldos.py builder/ldos_g.py builder/ldos_mirror.py \
      certifier/src certifier/Cargo.toml certifier/Cargo.lock
    "$POD" ssh "mkdir -p /workspace/in /workspace/runs /workspace/src /workspace/q"
    "$POD" push /tmp/sym-src.tgz
    "$POD" ssh 'cd /workspace/src && tar xzf ../in/sym-src.tgz && cat > /workspace/setup.sh <<"EOS"
set -e
export DEBIAN_FRONTEND=noninteractive
apt-get update -q >/dev/null && apt-get install -y -q python3 python3-venv jq time >/dev/null
python3 -m venv /workspace/venv
/workspace/venv/bin/pip install -q numpy scipy
/workspace/venv/bin/pip install -q cupy-cuda13x || /workspace/venv/bin/pip install -q "cupy-cuda12x[ctk]"
/workspace/venv/bin/python -c "import cupy, cupyx.scipy.sparse.linalg; a = cupy.eye(4); print(cupy.__version__, cupy.cuda.runtime.getDeviceProperties(0)[\"name\"], float((a @ a).sum()))"
command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
. "$HOME/.cargo/env"; (cd /workspace/src/certifier && cargo build --release -q)
nproc; free -g | head -2; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
echo ok > /workspace/SETUP-DONE
EOS
(nohup bash /workspace/setup.sh > /workspace/setup.log 2>&1 < /dev/null &); echo setup started'
    ;;
  build)
    script="set -eu; cd /workspace; mkdir -p in/inst
until $PY -c 'import scipy' 2>/dev/null; do sleep 5; done"
    for L in ${2:?}; do
      script+="
t0=\$(date +%s)
$PY -I src/builder/ldos_g.py --L-cells $L --imchi 1e-2 --out in/inst --name sym-L$L --kappa-for 1e-2 > in/inst/sym-L$L.build.log 2>&1
k=\$(grep '\"spec\": \"sym-L$L-imchi2\"' in/inst/sym-L$L.build.log | jq -r .kappa)
$PY -I src/builder/ldos_dense_spec.py --src in/inst/sym-L$L.spec.json --imchi 1e-2 --kappa \$k --out in/inst/sym-L$L-imchi2.dense.json
$PY -I src/builder/ldos_mirror.py --spec in/inst/sym-L$L-imchi2.dense.json --g in/inst/sym-L$L.G.c128 --out in/inst --name symavg-L$L-imchi2 >> in/inst/sym-L$L.build.log
rm -f in/inst/sym-L$L.G.c128
echo \"{\\\"L\\\": $L, \\\"kappa\\\": \$k, \\\"seconds\\\": \$((\$(date +%s) - t0))}\" >> in/inst/BUILT"
    done
    script+="
echo done > in/inst/BUILD-DONE"
    printf '%s\n' "$script" > /tmp/sym-build.sh
    "$POD" push /tmp/sym-build.sh
    "$POD" ssh "cd /workspace && (nohup bash in/sym-build.sh > sym-build.log 2>&1 < /dev/null &); echo build started"
    ;;
  worker)
    "$POD" ssh "cd /workspace && mkdir -p q runs/${STAMP}-${HW}-sym-worker && (PYTHONUNBUFFERED=1 nohup $PY -I src/ipm/bench_worker.py --queue q --out runs/${STAMP}-${HW}-sym-worker > runs/${STAMP}-${HW}-sym-worker/stdout.txt 2>&1 < /dev/null &); echo worker runs/${STAMP}-${HW}-sym-worker"
    ;;
  job)
    shift
    "$POD" push "$@"
    for f in "$@"; do "$POD" ssh "mv /workspace/in/$(basename "$f") /workspace/q/"; done
    ;;
  solve)
    script="set -u; cd /workspace"
    for j in ${JOBS:?}; do
      IFS=: read -r tag L eps lim extra <<<"$j"
      extra=${extra:-}; extra=${extra//,/ }
      P="runs/${STAMP}-${HW}-sym-${tag}"
      spec=in/inst/symavg-L$L-imchi2.dense.json; g=in/inst/symavg-L$L-imchi2.G.c128
      script+="
mkdir -p $P
echo '{\"solver\": \"ipm/ldos_ipm_gpu.py\", \"spec\": \"$spec\", \"eps\": $eps, \"predicted_s\": $((lim / 2)), \"time_limit_s\": $lim, \"args\": \"$extra\"}' > $P/config.json
PYTHONUNBUFFERED=1 timeout $((lim + 300)) $PY -I src/ipm/ldos_ipm_gpu.py --device gpu --spec $spec --g $g --eps $eps --out $P --time-limit $lim $extra > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code
Y=$P/y.npy; [ -f \$Y ] || Y=$P/y_last.npy
/usr/bin/time -v src/certifier/target/release/certify dense-ldos --spec $spec --g $g --threads \$(nproc) --y \$Y > $P/cert.json 2> $P/cert.log"
    done
    script+="
echo done > runs/${STAMP}-sym-solve-DONE"
    printf '%s\n' "$script" > "/tmp/sym-solve-${STAMP}.sh"
    "$POD" push "/tmp/sym-solve-${STAMP}.sh"
    "$POD" ssh "cd /workspace && (nohup bash in/sym-solve-${STAMP}.sh > sym-solve-${STAMP}.log 2>&1 < /dev/null &) ; echo started ${STAMP}"
    ;;
  check)
    "$POD" ssh "cd /workspace; ls SETUP-DONE in/inst/BUILD-DONE 2>/dev/null; cat in/inst/BUILT 2>/dev/null; tail -2 setup.log sym-build.log 2>/dev/null; cd runs; for d in *-sym-*; do [ -d \$d ] || continue; echo \"== \$d\"; tail -1 \$d/trace.jsonl 2>/dev/null | jq -c '[.it,.dobj,.pinf,.dinf,.gap,.ap,.ad,.iter_s,.wall,.stop]'; [ -s \$d/cert.json ] && jq -c '{status,certified_physical_bound,lambda_min_lower_bound,c:.correction.applied}' \$d/cert.json; [ -s \$d/results.jsonl ] && tail -c 600 \$d/results.jsonl; tail -1 \$d/stderr.txt 2>/dev/null; done; ls *-DONE 2>/dev/null; nvidia-smi --query-gpu=utilization.gpu,memory.used --format=csv,noheader"
    ;;
  *)
    sed -n '2,11p' "$0"; exit 1 ;;
esac
