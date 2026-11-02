#!/usr/bin/env bash
# Runs on a Runpod GPU pod: build gpubench.cu from /workspace/in and run every section.
# Output: /workspace/runs/<utc>-<gpu>-gpu-research/{results.jsonl,host.txt,build.log,run.log}
set -euo pipefail
W=/workspace
export PATH=/usr/local/cuda/bin:$PATH
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:${LD_LIBRARY_PATH:-}
GPU=$(nvidia-smi --query-gpu=name --format=csv,noheader | head -1 | sed 's/NVIDIA //; s/ /-/g')
R=$W/runs/$(date -u +%Y%m%dT%H%M%SZ)-$GPU-gpu-research
mkdir -p "$R"
cp $W/in/gpubench.cu "$R/"
{ nvidia-smi; nvcc --version; nproc; grep -m1 "model name" /proc/cpuinfo; echo "dc=${RUNPOD_DC_ID:-?}"; } > "$R/host.txt" 2>&1
cd "$R"
nvcc -O3 -std=c++17 -arch=native gpubench.cu -lcublas -lcufft -lcusparse -o gpubench > build.log 2>&1 || { cat build.log; exit 1; }
for b in ${SECTIONS:-xfer lbfgs spmv gemm fft zgemm}; do
  t=$SECONDS
  timeout 300 ./gpubench "$b" >> results.jsonl 2>> run.log || echo "$b failed (exit $?)" >> run.log
  echo "$b $((SECONDS - t)) s" >> run.log
done
cat run.log
echo "$R"
