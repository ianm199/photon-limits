#!/usr/bin/env bash
# rmath pod batch C: binary designs (max eta, max ||P||^2) at 1 and 2 lambda from the dense G files.
set -u
cd /workspace/bounds/rmath
export OPENBLAS_NUM_THREADS=4
python3 phys_max.py --L-cells 40 --dense /workspace/in/ldos-L1 --imchi 1e-4 1e-2 --starts 2 --out /workspace/out/phys_L40.json > /workspace/out/phys_L40.log 2>&1 &
OPENBLAS_NUM_THREADS=6 python3 phys_max.py --L-cells 80 --dense /workspace/in/ldos-L2 --imchi 1e-4 --starts 0 --out /workspace/out/phys_L80.json > /workspace/out/phys_L80.log 2>&1 &
wait
