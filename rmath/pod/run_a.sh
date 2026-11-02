#!/usr/bin/env bash
# rmath pod batch A: hard-case instances for the strictly feasible certificate test, and the L = 0.5 lambda aux SDPs.
set -u
cd /workspace/bounds
mkdir -p /workspace/out/inst /workspace/out/runs
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
# 1 lambda at lambda/20 (n = 801) and 2 lambda at lambda/20 (n = 3201)
( cd rmath && python3 build_coarse.py --res 20 --L-cells 20 --imchi-k 4 --out /workspace/out/inst --name c20-ldos-L1-imchi4 \
  && cd /workspace/out/runs && mkdir -p c20-L1 && cd c20-L1 && cp /workspace/bounds/rmath/pod/param.csdp . \
  && OMP_NUM_THREADS=4 /usr/bin/time -v csdp /workspace/out/inst/c20-ldos-L1-imchi4.dat-s csdp.sol > csdp.log 2>&1 ) > /workspace/out/c20-L1.log 2>&1 &
# full-resolution 1 lambda dense form (n = 3201)
( cd builder && OPENBLAS_NUM_THREADS=6 python3 build_g4.py --out /workspace/out/inst --only g5b-ldos-L1-imchi4 \
  && cd /workspace/out/runs && mkdir -p g5b-L1 && cd g5b-L1 && cp /workspace/bounds/rmath/pod/param.csdp . \
  && OMP_NUM_THREADS=8 /usr/bin/time -v csdp /workspace/out/inst/g5b-ldos-L1-imchi4.dat-s csdp.sol > csdp.log 2>&1 ) > /workspace/out/g5b-L1.log 2>&1 &
# L = 0.5 lambda aux SDPs (T*), both constraint sets, Im chi 1e-4 and 1e-2
( cd rmath && python3 ldos_study.py --L-cells 20 --imchi 1e-4 1e-2 --threads 2 --workdir /workspace/out/aux \
  --out /workspace/out/ldos_L20.json ) > /workspace/out/ldos_L20.log 2>&1 &
wait
echo done > /workspace/out/A.done
