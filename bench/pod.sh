#!/usr/bin/env bash
# Runs bench tiers that exceed the desktop budget on a Sandbox CPU or GPU pod.
#
#   BOUNDS_POD_SLOT=bench pod/bounds_pod.sh up c8a.4xlarge 90
#   BOUNDS_POD_SLOT=bench bench/pod.sh setup [REF]       # push sources at REF (default worktree) + bench; install deps; build
#   BOUNDS_POD_SLOT=bench bench/pod.sh sync             # re-push bench/ after editing it
#   BOUNDS_POD_SLOT=bench bench/pod.sh run SUITE [bench/run args]   # detached, default --tier pod;
#                                                       # runs queue on a lock, so they never share the CPU
#   BOUNDS_POD_SLOT=bench bench/pod.sh check            # tail of each run log
#   BOUNDS_POD_SLOT=bench bench/pod.sh pull             # results into bench/results/
#   BOUNDS_POD_SLOT=bench pod/bounds_pod.sh down
#
# Instances used by fixture suites are pushed as needed; synthetic instances are
# generated on the pod. The pod has no git checkout: setup writes
# bench-source.json with the commit, ref and dirty flag of each component.
set -euo pipefail
BENCH=$(cd "$(dirname "$0")" && pwd)
BOUNDS=$(cd "$BENCH/.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
export BOUNDS_POD_SLOT=${BOUNDS_POD_SLOT:-bench}
TYPE=${TYPE:-$(sed -n 's/^INSTANCE_TYPE=//p' "$BOUNDS/pod/.secrets/pod-$BOUNDS_POD_SLOT.env" 2>/dev/null | tail -1)}

case "${1:-}" in
  setup)
    ref=${2:-worktree}
    tmp=$(mktemp -d)
    mkdir -p "$tmp/bounds"
    if [ "$ref" = worktree ]; then
      tar -C "$BOUNDS" -cf - --exclude=target --exclude=target-dev --exclude=runs certifier archive/solver-rs | tar -C "$tmp/bounds" -xf -
    else
      for c in certifier archive/solver-rs; do
        git -C "$BOUNDS" archive "$ref" -- "$c" | tar -C "$tmp/bounds" -xf -
      done
    fi
    tar -C "$BOUNDS" -cf - --exclude=.cache --exclude=results --exclude=__pycache__ bench | tar -C "$tmp/bounds" -xf -
    sha=$(git -C "$BOUNDS" rev-parse HEAD)
    dc=$(git -C "$BOUNDS" status --porcelain -- certifier | grep -q . && echo true || echo false)
    ds=$(git -C "$BOUNDS" status --porcelain -- archive/solver-rs | grep -q . && echo true || echo false)
    [ "$ref" = worktree ] || { sha=$(git -C "$BOUNDS" rev-parse "$ref"); dc=false; ds=false; }
    printf '{"certifier": {"git_sha": "%s", "ref": "%s", "dirty": %s}, "solver-rs": {"git_sha": "%s", "ref": "%s", "dirty": %s}}\n' \
      "$sha" "$ref" "$dc" "$sha" "$ref" "$ds" > "$tmp/bounds/bench-source.json"
    tar -C "$tmp" -czf "$tmp/bench-pod.tgz" bounds
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in"
    "$POD" push "$tmp/bench-pod.tgz"
    rm -rf "$tmp"
    "$POD" ssh 'set -e; cd /workspace && tar xzf in/bench-pod.tgz
      sudo DEBIAN_FRONTEND=noninteractive apt-get -qq update >/dev/null
      sudo DEBIAN_FRONTEND=noninteractive apt-get -qq install -y python3-numpy python3-scipy build-essential "linux-tools-$(uname -r)" >/dev/null || \
        sudo DEBIAN_FRONTEND=noninteractive apt-get -qq install -y python3-numpy python3-scipy build-essential >/dev/null
      sudo sysctl -q kernel.perf_event_paranoid=1 || true
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      for c in certifier archive/solver-rs; do (cd bounds/$c && cargo build --release -q); done
      command -v perf >/dev/null && echo "perf: $(perf --version)" || echo "perf: unavailable (phases fall back to total wall)"'
    ;;
  sync)
    # Push bench/ only (code, ladder, baselines), keeping the pod's caches and results.
    tmp=$(mktemp -d)
    tar -C "$BOUNDS" -czf "$tmp/bench-sync.tgz" --exclude=.cache --exclude=results --exclude=__pycache__ bench
    "$POD" push "$tmp/bench-sync.tgz"
    rm -rf "$tmp"
    "$POD" ssh 'cd /workspace/bounds && tar xzf /workspace/in/bench-sync.tgz && echo synced'
    ;;
  push-instances)
    shift
    "$POD" push "$@"
    "$POD" ssh 'mkdir -p /workspace/bounds/instances && mv /workspace/in/*.dat-s /workspace/in/*.json /workspace/bounds/instances/ 2>/dev/null || true'
    ;;
  run)
    shift
    suite=$1; shift
    args="$*"
    case " $args " in *" --tier "*) ;; *) args="--tier pod $args" ;; esac
    log="bench/results/$suite-$(date -u +%H%M%S).log"
    # setsid detaches the run from the ssh session; flock queues runs one at a time.
    "$POD" ssh "cd /workspace/bounds && . \$HOME/.cargo/env && mkdir -p bench/results && \
      BENCH_POD_TYPE=$TYPE setsid -f flock bench/results/.lock bench/run $suite $args > $log 2>&1 < /dev/null; echo queued $suite: $log"
    ;;
  check)
    "$POD" ssh 'cd /workspace/bounds/bench/results && for f in *.log; do echo "== $f"; tail -4 "$f"; done; uptime'
    ;;
  pull)
    mkdir -p "$BENCH/results"
    "$POD" ssh 'tar -C /workspace/bounds/bench -czf - results' | tar -C "$BENCH" -xzf -
    ls -d "$BENCH"/results/*pod* 2>/dev/null || true
    ;;
  *)
    sed -n '2,16p' "$0"; exit 1 ;;
esac
