#!/usr/bin/env bash
# GPU checks and the G1 f32 GPU solve plus f64 host polish on an L4 pod (BOUNDS_POD_SLOT picks the slot).
#
#   scripts/pod_gpu.sh setup   # push sources and inputs; build solver-rs with --features gpu, and the certifier
#   scripts/pod_gpu.sh start   # GPU vs CPU operator checks, cuFFT convolution timings, G1 GPU solve, host f64 polish
#   scripts/pod_gpu.sh check
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
BOUNDS=$(cd "$HERE/../.." && pwd)
POD="$BOUNDS/pod/bounds_pod.sh"
INST=g1-modeconv-60x96
STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}
TYPE=${TYPE:-g6.xlarge}

case "${1:-}" in
  setup)
    "$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
    tar -C "$BOUNDS" -czf /tmp/solver-rs-src.tgz --exclude=target --exclude=target-dev --exclude=runs --transform "s,^archive/solver-rs,solver-rs," archive/solver-rs certifier/src certifier/Cargo.toml certifier/Cargo.lock
    rm -rf /tmp/gpu-in && mkdir -p /tmp/gpu-in
    cp "$BOUNDS/instances/$INST.dat-s" "$BOUNDS/instances/$INST.json" /tmp/gpu-in/
    "$POD" push /tmp/solver-rs-src.tgz /tmp/gpu-in/
    "$POD" ssh 'set -e; cd /workspace/src && tar xzf ../in/solver-rs-src.tgz
      command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
      . "$HOME/.cargo/env"
      (cd certifier && cargo build --release -q) && (cd solver-rs && cargo build --release -q --features gpu)
      nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv; ls /usr/local/ | grep cuda'
    ;;
  start)
    "$POD" ssh "cd /workspace && cat > rungpu.sh <<'INNER'
set -u
export LD_LIBRARY_PATH=\$(ls -d /usr/local/cuda*/lib64 | head -1):\${LD_LIBRARY_PATH:-}
B=src/solver-rs/target/release
C=src/certifier/target/release/certify
BE=runs/${STAMP}-${TYPE}-gpu-bench
mkdir -p \$BE
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > \$BE/nvidia-smi.txt
for r in 41; do \$B/solver-bench-gpu sdpa in/${INST}.dat-s --rank \$r --reps 50 >> \$BE/bench.jsonl 2>> \$BE/bench.err; done
for f in maxcut-400 phase-400 lowloss-4; do \$B/solver-bench-gpu sdpa src/solver-rs/fixtures/\$f.dat-s --rank 20 --reps 50 >> \$BE/bench.jsonl 2>> \$BE/bench.err; done
for spec in 125:200:41 243:400:41 243:400:80 486:800:41 486:800:161; do
  IFS=: read nr nc b <<< \"\$spec\"
  \$B/solver-bench-gpu fft \$nr \$nc --batch \$b --reps 20 >> \$BE/bench.jsonl 2>> \$BE/bench.err
done
P=runs/${STAMP}-${TYPE}-${INST}-solver-rs-gpu-f32
mkdir -p \$P
timeout 3000 \$B/solver-solve --sdpa in/${INST}.dat-s --meta in/${INST}.json --gpu --timed --row-scaling --max-outer 400 --patience 40 \
  --target-bound 0.97875 --certifier \$C --certify-every 10 --out \$P > \$P/stdout.txt 2> \$P/stderr.txt
Q=runs/${STAMP}-${TYPE}-${INST}-solver-rs-gpu-f32-then-f64-polish
mkdir -p \$Q
timeout 3000 \$B/solver-solve --sdpa in/${INST}.dat-s --meta in/${INST}.json --row-scaling --max-outer 400 --patience 40 --tol 1e-9 \
  --target-bound 0.97865 --warm-y \$P/y_best_predicted.txt --certifier \$C --certify-every 10 --out \$Q > \$Q/stdout.txt 2> \$Q/stderr.txt
echo done > \$BE/DONE
INNER
nohup bash rungpu.sh > rungpu.log 2>&1 < /dev/null & sleep 2; tail -3 rungpu.log"
    ;;
  check)
    "$POD" ssh "cd /workspace/runs; for d in *gpu*; do echo \"== \$d\"; [ -f \$d/bench.jsonl ] && cat \$d/bench.jsonl | cut -c1-400; [ -f \$d/summary.json ] && jq -c '{status,outer_iters,best_certified}' \$d/summary.json; [ -f \$d/trace.jsonl ] && tail -1 \$d/trace.jsonl | head -c 200; echo; [ -f \$d/bench.err ] && tail -3 \$d/bench.err; done"
    ;;
  *)
    sed -n '2,7p' "$0"; exit 1 ;;
esac
