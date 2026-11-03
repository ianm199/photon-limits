#!/usr/bin/env bash
# solver-rs on an L4 for one G5a instance, one pod per instance (BOUNDS_POD_SLOT picks the slot).
#
#   archive/g5a/rs_gpu.sh setup <instance>             # push committed solver-rs + certifier (git HEAD) and the instance; build --features gpu
#   archive/g5a/rs_gpu.sh start <instance> <limit-s> [solver args...]   # f64 device solve in the background
#   archive/g5a/rs_gpu.sh check
#
# The solve is cold, f64 on the device, row scaling, tol 1e-9, patience 40, certifier every N outer iterations
# (CERT_EVERY, default 10); `--time-limit` is the solver's own limit, and an outer `timeout` adds 900 s for
# the final certificate.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/../.." && pwd)
POD="${POD_SCRIPT:-$HERE/pod/bounds_pod.sh}"
REPO=$(git -C "$HERE" rev-parse --show-toplevel)
REL=${HERE#"$REPO"/}
case "${1:-}" in
  setup)
    INST=$2
    SHA=$(git -C "$REPO" rev-parse --short HEAD)
    T=$(mktemp -d)
    git -C "$REPO" archive --format=tar HEAD "$REL/archive/solver-rs" "$REL/certifier/src" "$REL/certifier/Cargo.toml" "$REL/certifier/Cargo.lock" | tar -x -C "$T"
    tar -C "$T/$REL" -czf "$T/src-$SHA.tgz" --exclude=runs --transform "s,^archive/solver-rs,solver-rs," archive/solver-rs certifier
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    "$POD" push "$T/src-$SHA.tgz" "$HERE/instances/$INST.dat-s" "$HERE/instances/$INST.json"
    rm -rf "$T"
    "$POD" ssh "set -e; cd /workspace/src && tar xzf ../in/src-$SHA.tgz && echo $SHA > SOURCE_SHA
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . \$HOME/.cargo/env
      (cd certifier && cargo build --release -q) && (cd solver-rs && cargo build --release -q --features gpu)
      sha256sum /workspace/in/$INST.dat-s"
    ;;
  start)
    INST=$2; LIMIT=$3; shift 3
    EXTRA=; [[ $# -gt 0 ]] && EXTRA=$(printf "%q " "$@")
    "$POD" ssh "cd /workspace && TYPE=\$(TOK=\$(curl -s -m 2 -X PUT http://169.254.169.254/latest/api/token -H \"X-aws-ec2-metadata-token-ttl-seconds: 60\"); curl -s -m 2 -H \"X-aws-ec2-metadata-token: \$TOK\" http://169.254.169.254/latest/meta-data/instance-type)
      RUN=runs/\$(date -u +%Y%m%dT%H%M%SZ)-\$TYPE-$INST-solver-rs-gpu-f64; mkdir -p \$RUN; cp src/SOURCE_SHA \$RUN/
      export LD_LIBRARY_PATH=\$(ls -d /usr/local/cuda*/lib64 | head -1):\${LD_LIBRARY_PATH:-}
      nohup bash -c \"( while sleep 5; do nvidia-smi --query-gpu=timestamp,utilization.gpu,memory.used --format=csv,noheader; done ) > \$RUN/gpu-samples.csv & S=\\\$!
        /usr/bin/time -v timeout $((LIMIT + 900)) src/solver-rs/target/release/solver-solve --sdpa in/$INST.dat-s --meta in/$INST.json \
        --gpu --precision f64 --timed --row-scaling --max-outer 400 --patience 40 --tol 1e-9 --time-limit $LIMIT \
        --certifier src/certifier/target/release/certify --certify-every ${CERT_EVERY:-10} --out \$RUN $EXTRA > \$RUN/stdout.txt 2> \$RUN/stderr.txt
        echo exit=\\\$? > \$RUN/EXIT; kill \\\$S\" > /dev/null 2>&1 < /dev/null &
      echo \$RUN"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *solver-rs-gpu*; do echo \"== \$d \$(cat \$d/EXIT 2>/dev/null)\"; tail -1 \$d/trace.jsonl 2>/dev/null | jq -c '{iter,inner_iters,pinf,dinf,gap,predicted_certified,rank}' 2>/dev/null; tail -1 \$d/certify.jsonl 2>/dev/null | head -c 300; echo; done; nvidia-smi --query-gpu=memory.used,utilization.gpu --format=csv,noheader; free -g | sed -n 2p"
    ;;
  *) sed -n '2,10p' "$0"; exit 1 ;;
esac
