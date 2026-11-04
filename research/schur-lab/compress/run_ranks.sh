#!/usr/bin/env bash
# rank sweeps, sequential, niced, 4 threads
cd "$(dirname "$0")/../../.."
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
R=research/schur-lab/compress/ranks.py
for it in early mid final; do nice -n 10 completion/run.sh $R 1.5 $it --strong --maxper 3; done
for s in 0.5 1; do for it in early mid; do nice -n 10 completion/run.sh $R $s $it --pieces --strong --maxper 4; done; done
nice -n 10 completion/run.sh $R 1.5 mid --pieces --maxper 3
nice -n 10 completion/run.sh $R 2 early --maxper 2
echo ALLDONE
