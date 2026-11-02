#!/usr/bin/env bash
# G1 polish experiment on a Sandbox CPU pod brought up with pod/bounds_pod.sh.
#
#   scripts/pod_polish.sh setup    # push sources, instance and duals; build solver-rs and the certifier
#   scripts/pod_polish.sh start    # launch the four runs in the background on the pod
#   scripts/pod_polish.sh check    # last trace line of each run
#   scripts/pod_polish.sh pull     # pod/bounds_pod.sh pull (runs land in bounds/runs/)
#
# Each run warm-starts solver-rs from one dual and stops when the predicted
# certified bound reaches the G2 line (0.97875) or stops improving for 40
# outer iterations. The cold run is the control.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$HERE/.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
INST=g1-modeconv-60x96
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.xlarge}

case "${1:-}" in
  setup)
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    tar -C "$BOUNDS" -czf /tmp/solver-rs-src.tgz --exclude=target --exclude=target-dev --exclude=runs solver-rs certifier/src certifier/Cargo.toml certifier/Cargo.lock
    mkdir -p /tmp/polish-in
    cp "$BOUNDS/instances/$INST.dat-s" "$BOUNDS/instances/$INST.json" /tmp/polish-in/
    cp "$BOUNDS/runs/20261102T000121Z-cpu-$INST-scs-eps1e-4/y.txt" /tmp/polish-in/y-scs-eps1e-4.txt
    cp "$BOUNDS/runs/20261102T003035Z-L4-$INST-culorads/y.npy" /tmp/polish-in/y-culorads-runA.npy
    cp "$HERE/runs/g1/f64-scaled/y_best_certified.txt" /tmp/polish-in/y-solver-rs-best.txt
    "$POD" push /tmp/solver-rs-src.tgz /tmp/polish-in/
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/solver-rs-src.tgz
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q) && (cd solver-rs && cargo build --release -q)
      sha256sum /workspace/in/polish-in/*.dat-s; ls -la certifier/target/release/certify solver-rs/target/release/solver-solve'
    ;;
  start)
    "$POD" ssh "set -e; cd /workspace; for spec in scs:y-scs-eps1e-4.txt culorads:y-culorads-runA.npy self:y-solver-rs-best.txt cold:; do
        tag=\${spec%%:*}; y=\${spec#*:}; run=runs/${STAMP}-${TYPE}-${INST}-solver-rs-polish-\$tag
        warm=; [ -n \"\$y\" ] && warm=\"--warm-y in/polish-in/\$y\"
        mkdir -p \$run
        nohup timeout 3000 src/solver-rs/target/release/solver-solve --sdpa in/polish-in/${INST}.dat-s --meta in/polish-in/${INST}.json \
          --out \$run --row-scaling --max-outer 400 --target-bound 0.97875 --patience 40 \
          --certifier src/certifier/target/release/certify --certify-every 10 \$warm > \$run/stdout.txt 2> \$run/stderr.txt < /dev/null &
      done; sleep 2; pgrep -c solver-solve"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *solver-rs-polish-*; do echo \"\$d \$(tail -1 \$d/trace.jsonl 2>/dev/null | jq -c '{iter,inner_iters,pinf,dinf,gap,predicted_certified}' 2>/dev/null || tail -c 200 \$d/trace.jsonl)\"; [ -f \$d/summary.json ] && echo \"  done: \$(jq -c '{status,best_certified}' \$d/summary.json 2>/dev/null)\"; done; uptime"
    ;;
  pull)
    "$POD" pull
    ;;
  *)
    sed -n '2,12p' "$0"; exit 1 ;;
esac
