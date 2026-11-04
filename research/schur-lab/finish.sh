#!/usr/bin/env bash
# After a dataset run finishes: certify it and measure its costs (one thread, CPU seconds), then spectra without eigenvalues.
#   research/schur-lab/finish.sh TAG SIZE      e.g. L2 2
set -u
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
tag=$1 size=$2
until grep -q finished "research/schur-lab/data/$tag.progress" 2>/dev/null; do sleep 20; done
research/schur-lab/certify.sh "$tag" >> "research/schur-lab/data/$tag.finish.log" 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for w in mid final; do nice completion/run.sh research/schur-lab/bench_cost.py "$size" $w --reps 2 >> "research/schur-lab/data/$tag.finish.log" 2>&1; done
OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 nice completion/run.sh research/schur-lab/spectra.py "$size" --no-eig --cap 600 >> "research/schur-lab/data/$tag.finish.log" 2>&1
echo "finish done $(date +%T)" >> "research/schur-lab/data/$tag.finish.log"
