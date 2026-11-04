#!/usr/bin/env bash
cd "$(dirname "$0")/../../.."
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
T=research/schur-lab/compress/solve_test.py
for it in early mid 37 48 59 61; do nice -n 10 completion/run.sh $T 1 $it --scale jacobi --tols 1e-4,1e-6,1e-8,1e-10,1e-12 2>&1 | grep -v -i "warn\|astype"; done
for it in 0.5:47 0.5:53 0.5:56; do nice -n 10 completion/run.sh $T ${it%%:*} ${it##*:} --scale jacobi 2>&1 | grep -v -i "warn\|astype"; done
echo ALLDONE
