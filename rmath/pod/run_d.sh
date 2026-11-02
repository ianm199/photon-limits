#!/usr/bin/env bash
# rmath pod batch D: n = 801 LDOS instances at L = 1 and 2 lambda on coarse grids, CSDP, for tr X* scaling.
set -u
cd /workspace/bounds/rmath
one() {  # name res L_cells k threads
  python3 build_coarse.py --res $2 --L-cells $3 --imchi-k $4 --out /workspace/out/inst --name $1 > /workspace/out/$1.build.log 2>&1 \
    && mkdir -p /workspace/out/runs/$1 && cd /workspace/out/runs/$1 && cp /workspace/bounds/rmath/pod/param.csdp . \
    && OMP_NUM_THREADS=$5 OPENBLAS_NUM_THREADS=$5 /usr/bin/time -v csdp /workspace/out/inst/$1.dat-s csdp.sol > csdp.log 2>&1
}
export OPENBLAS_NUM_THREADS=2
one c20-ldos-L1-imchi2 20 20 2 3 &
one c10-ldos-L2-imchi4 10 20 4 3 &
one c10-ldos-L2-imchi2 10 20 2 3 &
wait
