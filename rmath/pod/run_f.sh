#!/usr/bin/env bash
# rmath pod batch F: full-size G1 (b_scale 256) with the per-pixel Im equality: aux T* and purity bound.
set -u
cd /workspace/bounds/rmath
OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=3 python3 g1_small.py --n 60 --b-scale 256 --no-designs --sets base+im --bound-only \
  --workdir /workspace/out/g1im > /workspace/out/g1im.log 2>&1
