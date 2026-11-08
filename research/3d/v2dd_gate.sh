#!/usr/bin/env bash
# verify2 with double-double residuals on the 10λ bundle (run on the x3d pod from /workspace/b).
set -uo pipefail
cd /workspace/b
/workspace/venv/bin/pip install -q numba pandas pillow mpmath >/dev/null 2>&1
export BUNDLE_BLOBS=/workspace/b/bundles/dist/blobs OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=16
/workspace/venv/bin/python verify2/test_bundles.py --bundle ldos-L10-imchi2-gcd-eps1e-7 --threads 16 \
  --timeout 3600 --out ${RUN_DIR:-/workspace}/dd-L10.jsonl > ${RUN_DIR:-/workspace}/dd-L10.log 2>&1
echo "exit $?" >> ${RUN_DIR:-/workspace}/dd-L10.log
