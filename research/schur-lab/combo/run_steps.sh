#!/usr/bin/env bash
# Per-step test over all saved systems of the given sizes: run_steps.sh SIZE... (0.5 1 1.5 2). Output: combo/data/step_*.json, combo/data/steps.log
cd "$(dirname "${BASH_SOURCE[0]}")/../../.."
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
for sz in "$@"; do
  tag=$(case $sz in 0.5) echo L0p5;; 1) echo L1;; 1.5) echo L1p5;; 2) echo L2;; esac)
  for d in research/schur-lab/data/$tag/it*; do
    it=$((10#${d##*it}))
    for sc in ${SCALES:-jacobi}; do
      nice -n 10 completion/run.sh research/schur-lab/combo/step_test.py $sz $it --scale $sc --tols ${TOLS:-1e-2,1e-3,1e-4,1e-6,1e-8,1e-10} 2>&1 | grep -v Warning | grep -v "self.data" >> research/schur-lab/combo/data/steps.log
    done
  done
done
echo done $* >> research/schur-lab/combo/data/steps.log
