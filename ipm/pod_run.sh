#!/usr/bin/env bash
# Runs ldos_ipm.py on a CPU pod (BOUNDS_POD_SLOT picks the slot) and certifies each result there.
#
#   ipm/pod_run.sh setup "L1 L2"            # push the solver, specs, G files; venv; build the certifier
#   JOBS="tag:spec:gfile:threads:limit_s[:extra]" ipm/pod_run.sh start
#   ipm/pod_run.sh check
#
# extra: solver flags with commas for spaces, e.g. --eps,1e-10,--x0,1000,--s0,1000
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.16xlarge}

case "${1:-}" in
  setup)
    tar -C "$BOUNDS" -czf /tmp/ipm-src.tgz --exclude=target ipm/ldos_ipm.py certifier/src certifier/Cargo.toml certifier/Cargo.lock
    files=(/tmp/ipm-src.tgz)
    for L in ${2:?}; do files+=("$HERE/specs/ldos-$L-imchi2.json" "$BOUNDS/instances/dense/ldos-$L.G.c128"); done
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    "$POD" push "${files[@]}"
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/ipm-src.tgz
      (python3 -m venv /workspace/venv || { sudo apt-get update -q && sudo apt-get install -y -q python3-venv && python3 -m venv /workspace/venv; }) >/dev/null
      /workspace/venv/bin/pip install -q numpy scipy
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q)
      /workspace/venv/bin/python -c "import numpy, scipy; print(numpy.__version__, scipy.__version__)"; ls -la /workspace/in'
    ;;
  start)
    script="set -u; cd /workspace"
    for j in ${JOBS:?}; do
      IFS=: read -r tag spec gfile thr lim extra <<<"$j"
      extra=${extra:-}; extra=${extra//,/ }
      P="runs/${STAMP}-${TYPE}-l1route-${tag}-ipm"
      C="src/certifier/target/release/certify dense-ldos --spec in/$spec --g in/$gfile --threads $thr"
      script+="
mkdir -p $P
( export OPENBLAS_NUM_THREADS=$thr OMP_NUM_THREADS=$thr
  timeout $((lim + 600)) /workspace/venv/bin/python -I src/ipm/ldos_ipm.py --spec in/$spec --g in/$gfile --out $P --time-limit $lim $extra > $P/stdout.txt 2> $P/stderr.txt; echo \$? > $P/exit-code
  Y=$P/y.npy; [ -f \$Y ] || Y=$P/y_last.npy
  /usr/bin/time -v $C --y \$Y > $P/cert.json 2> $P/cert.log ) &"
    done
    script+="
wait
echo done > runs/${STAMP}-l1route-DONE"
    printf '%s\n' "$script" > "/tmp/ipm-${STAMP}.sh"
    "$POD" push "/tmp/ipm-${STAMP}.sh"
    "$POD" ssh "cd /workspace && nohup bash in/ipm-${STAMP}.sh > ipm-${STAMP}.log 2>&1 < /dev/null & sleep 3; ls /workspace/runs"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *-ipm; do echo \"== \$d\"; tail -1 \$d/trace.jsonl 2>/dev/null | jq -c '[.it,.dobj,.pobj,.pinf,.dinf,.gap,.ap,.ad,.wall]'; [ -s \$d/cert.json ] && jq -c '{status,certified_physical_bound,lambda_min_lower_bound,c:.correction.applied}' \$d/cert.json; tail -2 \$d/stderr.txt; done; ls *-DONE 2>/dev/null; uptime"
    ;;
  *)
    sed -n '2,8p' "$0"; exit 1 ;;
esac
