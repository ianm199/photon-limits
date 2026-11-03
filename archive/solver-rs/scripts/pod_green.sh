#!/usr/bin/env bash
# Matrix-free Green's operator runs on a Sandbox CPU pod (BOUNDS_POD_SLOT picks the slot).
#
#   scripts/pod_green.sh setup   # push sources, Green fixtures, G1 instance and the cuLoRADS 1e-8 dual; build
#   scripts/pod_green.sh start   # G1 matrix-free polish + cold run (4 threads each), then the size benchmarks
#   scripts/pod_green.sh check   # progress
# Runs land in /workspace/runs and come back with pod/bounds_pod.sh pull.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
INST=g1-modeconv-60x96
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-c8a.4xlarge}

case "${1:-}" in
  setup)
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    tar -C "$BOUNDS" -czf /tmp/solver-rs-src.tgz --exclude=target --exclude=target-dev --exclude=runs --transform "s,^archive/solver-rs,solver-rs," archive/solver-rs certifier/src certifier/Cargo.toml certifier/Cargo.lock
    rm -rf /tmp/green-in && mkdir -p /tmp/green-in
    cp "$BOUNDS/instances/$INST.dat-s" "$BOUNDS/instances/$INST.json" /tmp/green-in/
    cp "$BOUNDS/runs/20261102T004341Z-L4-$INST-culorads/y.npy" /tmp/green-in/y-culorads-tol1e-8.npy
    "$POD" push /tmp/solver-rs-src.tgz /tmp/green-in/
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/solver-rs-src.tgz
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q) && (cd solver-rs && cargo build --release -q)
      sha256sum /workspace/in/*.dat-s; ls solver-rs/fixtures/green'
    ;;
  start)
    "$POD" ssh "cd /workspace && cat > runall.sh <<'INNER'
set -u
B=src/solver-rs/target/release
C=src/certifier/target/release/certify
P=runs/${STAMP}-${TYPE}-${INST}-solver-rs-green
common=\"--sdpa in/${INST}.dat-s --meta in/${INST}.json --green src/solver-rs/fixtures/green/n60 --threads 4 --row-scaling --max-outer 400 --patience 40 --certifier \$C --certify-every 10\"
mkdir -p \$P-polish-tol1e-8 \$P-cold
timeout 5400 \$B/solver-solve \$common --out \$P-polish-tol1e-8 --target-bound 0.97865 --warm-y in/y-culorads-tol1e-8.npy > \$P-polish-tol1e-8/stdout.txt 2> \$P-polish-tol1e-8/stderr.txt &
timeout 5400 \$B/solver-solve \$common --out \$P-cold --target-bound 0.97875 > \$P-cold/stdout.txt 2> \$P-cold/stderr.txt &
wait
BE=runs/${STAMP}-${TYPE}-green-bench
mkdir -p \$BE
for spec in n60:41:1 n60:41:4 n120:41:8 n120:80:8 n240:41:16 n240:161:16; do
  IFS=: read n r t <<< \"\$spec\"
  timeout 2400 \$B/solver-bench-green --green src/solver-rs/fixtures/green/\$n --rank \$r --reps 1 --threads \$t --lanczos 10 --dense-equiv >> \$BE/bench.jsonl 2>> \$BE/bench.err
done
echo done > \$BE/DONE
INNER
nohup bash runall.sh > runall.log 2>&1 < /dev/null & sleep 1; pgrep -c solver-solve"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *green*; do echo \"\$d: \$(ls \$d | tr '\n' ' ')\"; [ -f \$d/trace.jsonl ] && tail -1 \$d/trace.jsonl | head -c 300; echo; done; uptime"
    ;;
  *)
    sed -n '2,8p' "$0"; exit 1 ;;
esac
