#!/usr/bin/env bash
# Mode-converter floor certificates and floor designs on one CPU pod (slot from BOUNDS_POD_SLOT).
#
#   research/modeconv/pod.sh setup            # push sources and start designs; venv; build the certifier
#   research/modeconv/pod.sh start JOBFILE    # run a job script (bash, cwd /workspace/src) under nohup
#   research/modeconv/pod.sh check            # one status line per case and design
#   research/modeconv/pod.sh pull             # copy /workspace/runs back into runs/
#
# Job scripts see BUILD_PY, PY, CERT and FC (research/modeconv/floor_case.sh) in their environment.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"

case "${1:-}" in
  setup)
    tar -C "$BOUNDS" -czf /tmp/modeconv-src.tgz --exclude=target --exclude=__pycache__ \
      builder/modeconv.py builder/modeconv_scale.py builder/modeconv_scale_design.py builder/modeconv_floor.py \
      builder/build.py builder/trace_bound.py builder/sdpa_write.py ipm/sdpa_ipm.py ipm/ldos_ipm.py ipm/block_ipm.py \
      research/modeconv verify2/verify2.py certifier/src certifier/tests certifier/Cargo.toml certifier/Cargo.lock \
      runs/20261102T022000Z-g6.2xlarge-g5a-designs-lbfgs/b-seed0.txt \
      runs/20261102T022000Z-g6.2xlarge-g5a-designs-lbfgs/b-seed1.txt \
      runs/20261102T022000Z-g6.2xlarge-g5a-designs-lbfgs/b-transfer.txt \
      runs/20261102T022000Z-g6.2xlarge-g5a-designs-lbfgs/c-seed0.txt \
      runs/20261102T022000Z-g6.2xlarge-g5a-designs-lbfgs/c-transfer.txt
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    "$POD" push /tmp/modeconv-src.tgz
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/modeconv-src.tgz
      command -v jq >/dev/null || { sudo apt-get update -q >/dev/null && sudo apt-get install -y -q jq >/dev/null; }
      (python3 -m venv /workspace/venv || { sudo apt-get install -y -q python3-venv >/dev/null && python3 -m venv /workspace/venv; }) >/dev/null
      /workspace/venv/bin/pip install -q numpy scipy pandas
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q)
      /workspace/venv/bin/python -c "import numpy, scipy; print(numpy.__version__, scipy.__version__)"; nproc; free -g | head -2'
    ;;
  start)
    JOB=${2:?job script}
    "$POD" push "$JOB"
    B=$(basename "$JOB")
    "$POD" ssh "cd /workspace/src && BUILD_PY=/workspace/venv/bin/python PY=/workspace/venv/bin/python \
      CERT=/workspace/src/certifier/target/release/certify FC=research/modeconv/floor_case.sh \
      setsid -f bash /workspace/in/$B > /workspace/runs/$B.log 2>&1 < /dev/null; sleep 2; ls /workspace/runs"
    ;;
  check)
    "$POD" ssh 'cd /workspace/runs; for s in */*/summary.json; do jq -c "{name, bound: .cert.bound, st: .cert.status, tb: .cert.trace_bound, it: .main.iters, s: .seconds}" $s; done 2>/dev/null
      for t in */*/main/trace.jsonl */*/aux/trace.jsonl; do [ -f "$t" ] && echo "$t $(tail -1 $t | jq -c "[.it,.pobj,.dobj,.pinf,.dinf,.wall]")"; done 2>/dev/null
      for j in */designs/*.json; do [ -f "$j" ] && jq -c "{case, tau, start, purity_gray, T_gray, purity_binary, T_binary, seconds}" $j; done 2>/dev/null
      tail -n 3 *.log; uptime; free -g | sed -n 2p'
    ;;
  pull)
    "$POD" pull
    ;;
  *)
    sed -n '2,8p' "$0"; exit 1 ;;
esac
