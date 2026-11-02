#!/usr/bin/env bash
# rmath pod batch E: aux T* on the coarse 1 and 2 lambda geometries (n = 801).
set -u
cd /workspace/bounds/rmath
export OPENBLAS_NUM_THREADS=2
python3 aux_coarse.py --res 20 --L-cells 20 --imchi 1e-4 --workdir /workspace/out/auxc/c20-L1-imchi4 --out /workspace/out/auxc-c20-L1-imchi4.json --threads 3 > /workspace/out/auxc-c20-L1-imchi4.log 2>&1 &
python3 aux_coarse.py --res 10 --L-cells 20 --imchi 1e-4 --workdir /workspace/out/auxc/c10-L2-imchi4 --out /workspace/out/auxc-c10-L2-imchi4.json --threads 3 > /workspace/out/auxc-c10-L2-imchi4.log 2>&1 &
wait
