#!/usr/bin/env bash
# batch-f.sh : runs on the pod. Last 3λ/4λ batch: chains against direct runs under the same light load,
# tiles at 3λ, and eps-shifted low-loss 3λ runs warm-started from the uncertifiable eps = 0 dual.
export ASSEMBLY_MAP_GB=24 STAMP=$(date -u +%Y%m%dT%H%M%SZ) TYPE=${TYPE:?}
cd /workspace/in
W=$(ls -d /workspace/runs/*014813Z*L3-im1e-4-k100)/d_best.npy
bash calib_job.sh L3-im1e-4-k100-eps1e-6-warm 3 1e-4 100 2 1500 1500 --tol -1 --eps 1e-6 --init-d $W &
bash calib_job.sh L3-im1e-4-k100-eps1e-5-warm 3 1e-4 100 2 1500 1500 --tol -1 --eps 1e-5 --init-d $W &
bash chain_job.sh L3-im1e-2-chain 3 1e-2 2 "30:600 100:600 300:600" --tol -1 &
bash calib_job.sh L3-im1e-2-k300-quiet 3 1e-2 300 2 1800 1800 --tol -1 &
TILES=4 bash calib_job.sh L3-im1e-2-k100-tiles4 3 1e-2 100 2 1800 1800 --tol -1 --variant tiles &
bash chain_job.sh L4-im1e-2-chain-eps1e-5 4 1e-2 2 "30:600 100:600 300:600" --tol -1 --eps 1e-5 &
bash calib_job.sh L4-im1e-2-k300-quiet-eps1e-5 4 1e-2 300 2 1800 1800 --tol -1 --eps 1e-5 &
wait
