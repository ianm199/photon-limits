#!/usr/bin/env bash
# rmath pod batch B (OpenBLAS): CSDP on the 1 lambda instances, and the L = 0.5 lambda aux SDPs.
set -u
cd /workspace/bounds
csdp_run() {  # dir instance threads
  mkdir -p /workspace/out/runs/$1 && cd /workspace/out/runs/$1 && cp /workspace/bounds/rmath/pod/param.csdp . \
    && OMP_NUM_THREADS=$3 OPENBLAS_NUM_THREADS=$3 /usr/bin/time -v csdp /workspace/out/inst/$2.dat-s csdp.sol > csdp.log 2>&1
}
csdp_run c20-L1 c20-ldos-L1-imchi4 4 &
csdp_run g5b-L1 g5b-ldos-L1-imchi4 8 &
( cd rmath && OPENBLAS_NUM_THREADS=2 python3 ldos_study.py --L-cells 20 --imchi 1e-4 1e-2 --threads 2 \
  --workdir /workspace/out/aux --out /workspace/out/ldos_L20.json ) > /workspace/out/ldos_L20.log 2>&1 &
wait
echo done > /workspace/out/B.done
