#!/usr/bin/env bash
# Runs on a Runpod GPU pod: build solver-rs, build g1-modeconv-120x192, time the inner step.
#
#   remote.sh setup               # unpack /workspace/in/src.tgz, build solver-rs --features gpu, build the instance
#   remote.sh solve <limit-s>     # cold f64 solve, the G5a flags without the certifier
#   remote.sh bench               # solver-bench-gpu at fixed rank 51 and 81 (sync after every kernel, and once per call)
#   remote.sh nsys <delay-s> <duration-s>   # Nsight Systems on a second cold solve, window [delay, delay+duration]
#   remote.sh ncu                 # Nsight Compute on the top kernels via solver-bench-gpu (Runpod hosts refuse it:
#                                 # ERR_NVGPUCTRPERM, RmProfilingAdminOnly=1; ncu is under /opt/nvidia/nsight-compute)
#
# Output goes to /workspace/runs/<utc>-<gpu>-g1-modeconv-120x192-<what>.
set -euo pipefail
W=/workspace
INST=g1-modeconv-120x192
WANT=84904720f0cd779ad4c65a6e25eb6f0b6a85d70353cacba1b33138ae57313499
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1 | sed 's/NVIDIA //; s/ /-/g')
BIN=$W/src/solver-rs/target/release
export PATH=$HOME/.cargo/bin:/usr/local/cuda/bin:$PATH
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:${LD_LIBRARY_PATH:-}
rundir() { local d; d=$W/runs/$(date -u +%Y%m%dT%H%M%SZ)-$GPU-$INST-$1; mkdir -p "$d"; cp $W/src/SOURCE_SHA "$d/"; echo "$d"; }
info() { { nvidia-smi --query-gpu=name,driver_version,clocks.max.sm,clocks.max.mem,memory.total --format=csv; nproc; grep -m1 "model name" /proc/cpuinfo; echo "dc=${RUNPOD_DC_ID:-?}"; } > "$1/host.txt" 2>&1; }

case "${1:-}" in
  setup)
    mkdir -p $W/src $W/runs $W/inst
    cd $W/src && tar xzf $W/in/src.tgz
    (
      command -v cargo > /dev/null || curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal > /dev/null
      t=$SECONDS; cd $W/src/solver-rs && cargo build --release -q --features gpu && echo "solver-rs built in $((SECONDS - t)) s"
    ) > $W/build.log 2>&1 &
    B=$!
    # pip's numpy/scipy build a file 250 bytes off the desktop's (sha ea99fdce...), so the desktop file is
    # pushed as /workspace/in/$INST.dat-s.zst; the pod build runs only when that file is absent.
    (
      t=$SECONDS
      if [[ -f $W/in/$INST.dat-s.zst ]]; then
        command -v zstd > /dev/null || apt-get install -y -qq zstd > /dev/null 2>&1
        zstd -d -q -f $W/in/$INST.dat-s.zst -o $W/inst/$INST.dat-s && cp $W/in/$INST.json $W/inst/
        echo "instance unpacked in $((SECONDS - t)) s"
      else
        pip install -q --break-system-packages numpy scipy > /dev/null 2>&1 || pip install -q numpy scipy
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        python3 $W/src/builder/modeconv_scale.py build --case 120x192 --out $W/inst
        echo "instance built in $((SECONDS - t)) s"
      fi
    ) > $W/inst.log 2>&1 &
    I=$!
    wait $B; echo "build: $(tail -1 $W/build.log)"
    wait $I || true; tail -2 $W/inst.log
    GOT=$(sha256sum $W/inst/$INST.dat-s 2>/dev/null | cut -d' ' -f1 || true)
    if [[ "$GOT" == "$WANT" ]]; then echo "instance sha256 OK"; else echo "instance sha256 MISMATCH: $GOT"; fi
    ;;
  solve)
    LIMIT=$2; R=$(rundir solver-rs-gpu-f64-bench); info "$R"
    ( while sleep 2; do nvidia-smi --query-gpu=timestamp,utilization.gpu,clocks.sm,power.draw,memory.used --format=csv,noheader; done ) > "$R/gpu-samples.csv" &
    S=$!
    set +e
    command -v /usr/bin/time > /dev/null || apt-get install -y -qq time > /dev/null 2>&1
    /usr/bin/time -v timeout $((LIMIT + 600)) $BIN/solver-solve --sdpa $W/inst/$INST.dat-s --meta $W/inst/$INST.json \
      --gpu --precision f64 --timed --row-scaling --max-outer 400 --patience 40 --tol 1e-9 --time-limit "$LIMIT" \
      --out "$R" > "$R/stdout.txt" 2> "$R/stderr.txt"
    echo "exit=$?" > "$R/EXIT"
    kill $S; echo "$R"
    ;;
  bench)
    R=$(rundir solver-bench-gpu); info "$R"
    for rank in 51 81; do
      $BIN/solver-bench-gpu sdpa $W/inst/$INST.dat-s --precision f64 --rank $rank --reps 30 >> "$R/bench.jsonl"
      SOLVER_GPU_SYNC=0 $BIN/solver-bench-gpu sdpa $W/inst/$INST.dat-s --precision f64 --rank $rank --reps 30 >> "$R/bench-nosync.jsonl"
    done
    echo "$R"
    ;;
  nsys)
    DELAY=$2; DUR=$3; R=$(rundir solver-rs-nsys); info "$R"
    set +e
    nsys profile -o "$R/prof" --trace=cuda,osrt --sample=none --cpuctxsw=none --delay "$DELAY" --duration "$DUR" --kill sigterm \
      $BIN/solver-solve --sdpa $W/inst/$INST.dat-s --meta $W/inst/$INST.json \
      --gpu --precision f64 --timed --row-scaling --max-outer 400 --patience 40 --tol 1e-9 --time-limit 1200 \
      --out "$R/solve" > "$R/stdout.txt" 2> "$R/stderr.txt"
    nsys stats -q -r cuda_gpu_kern_sum,cuda_api_sum,cuda_gpu_mem_time_sum,osrt_sum -f csv -o "$R/stats" "$R/prof.nsys-rep" > /dev/null 2>&1
    ls "$R"; echo "$R"
    ;;
  ncu)
    R=$(rundir solver-rs-ncu); info "$R"
    M=gpu__time_duration.sum,sm__pipe_fp64_cycles_active.avg.pct_of_peak_sustained_active,sm__inst_executed_pipe_fp64.avg.pct_of_peak_sustained_active,dram__throughput.avg.pct_of_peak_sustained_elapsed,lts__t_sectors.avg.pct_of_peak_sustained_elapsed,sm__throughput.avg.pct_of_peak_sustained_elapsed,sm__warps_active.avg.pct_of_peak_sustained_active,launch__grid_size,launch__block_size
    set +e
    timeout 900 ncu --metrics "$M" --csv --launch-skip 20 --launch-count 12 \
      $BIN/solver-bench-gpu sdpa $W/inst/$INST.dat-s --precision f64 --rank 81 --reps 3 > "$R/ncu.csv" 2> "$R/ncu.err"
    echo "exit=$?" > "$R/EXIT"; echo "$R"
    ;;
  *) sed -n 2,9p "$0"; exit 1 ;;
esac
