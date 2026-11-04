#!/usr/bin/env bash
# Late iterations at tolerance 1e-12 (written as step_*_jacobix12.json, merged by summary.py).
cd "$(dirname "${BASH_SOURCE[0]}")/../../.."
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
for pair in "0.5 53" "0.5 56" "1 48" "1 59" "1 61" "1.5 57" "1.5 66" "1.5 68"; do
  set -- $pair
  nice -n 10 completion/run.sh research/schur-lab/combo/step_test.py $1 $2 --tols 1e-12 --suffix x12 2>&1 | grep -v -i warn | grep -v "self.data" >> research/schur-lab/combo/data/steps_x12.log
done
echo done >> research/schur-lab/combo/data/steps_x12.log
