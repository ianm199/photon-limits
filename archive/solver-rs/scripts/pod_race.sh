#!/usr/bin/env bash
# solver-rs on SDPA instances on a GPU pod (BOUNDS_POD_SLOT picks the slot), one instance at a time.
#
#   INSTS="g5b-ldos-L1-imchi2 ..." scripts/pod_race.sh setup   # push sources and instances; build with --features gpu
#   INSTS="..." scripts/pod_race.sh start                      # f64 on the device, tol 1e-9, certify every 10
#   scripts/pod_race.sh check
# Each run samples GPU memory and utilization every second (gpu-samples.csv).
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-g6.xlarge}
LIMIT=${LIMIT:-1200}
TAG=${TAG:-}
PREC=${PREC:-f64}

case "${1:-}" in
  setup)
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    tar -C "$BOUNDS" -czf /tmp/solver-rs-src.tgz --exclude=target --exclude=target-dev --exclude=runs --exclude=fixtures/green --transform "s,^archive/solver-rs,solver-rs," archive/solver-rs certifier/src certifier/Cargo.toml certifier/Cargo.lock
    files=(/tmp/solver-rs-src.tgz)
    for i in ${INSTS:?}; do files+=("$BOUNDS/instances/$i.dat-s" "$BOUNDS/instances/$i.json"); done
    "$POD" push "${files[@]}"
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/solver-rs-src.tgz
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q) && (cd solver-rs && cargo build --release -q --features gpu)
      ls -la /workspace/in | tail -n +2 | wc -l'
    ;;
  start)
    "$POD" ssh "cd /workspace && cat > race-${STAMP}.sh <<INNER
set -u
export LD_LIBRARY_PATH=\\\$(ls -d /usr/local/cuda*/lib64 | head -1):\\\${LD_LIBRARY_PATH:-}
for i in ${INSTS:?}; do
  P=runs/${STAMP}-${TYPE}-\\\$i-solver-rs-gpu-${PREC}${TAG}
  mkdir -p \\\$P
  nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu,clocks.sm --format=csv -l 1 > \\\$P/gpu-samples.csv &
  CK=\\\$!
  timeout \\\$(( ${LIMIT} + 600 )) src/solver-rs/target/release/solver-solve --sdpa in/\\\$i.dat-s --meta in/\\\$i.json --gpu --precision ${PREC} \
    --timed --time-limit ${LIMIT} --tol 1e-9 --row-scaling --max-outer 400 --patience 40 \
    --certifier src/certifier/target/release/certify --certify-every 10 ${EXTRA:-} --out \\\$P > \\\$P/stdout.txt 2> \\\$P/stderr.txt
  kill \\\$CK
done
echo done > runs/${STAMP}-race-DONE
INNER
nohup bash race-${STAMP}.sh > race-${STAMP}.log 2>&1 < /dev/null & sleep 1; cat race-${STAMP}.sh | head -3"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *solver-rs-gpu-*; do echo \"== \$d\"; [ -f \$d/summary.json ] && jq -c '{status,outer_iters,best_certified}' \$d/summary.json; [ -f \$d/trace.jsonl ] && tail -1 \$d/trace.jsonl | jq -c '{iter,inner_iters,rank,pinf,dinf,gap,predicted_certified}'; tail -2 \$d/stderr.txt; done; ls *race-DONE 2>/dev/null"
    ;;
  *)
    sed -n '2,8p' "$0"; exit 1 ;;
esac
