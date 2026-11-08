#!/usr/bin/env bash
# Re-verify every proof bundle with the certifier built from the current tree (run on the x3d pod).
set -uo pipefail
cd /workspace/b
/workspace/venv/bin/pip install -q numba pandas pillow mpmath >/dev/null 2>&1
export CERTIFY=/workspace/b/certifier/target/release/certify
export VERIFY2="/workspace/venv/bin/python /workspace/b/verify2/verify2.py"
export BUNDLE_BLOBS=/workspace/b/bundles/dist/blobs CERTIFY_THREADS=8
out=${RUN_DIR:-/workspace}/bundle-gate.txt
$CERTIFY --version >> $out 2>&1 || sha256sum $CERTIFY >> $out
for b in bundles/*/; do
  [ -f $b/verify.sh ] || continue
  s=$(date +%s)
  bash $b/verify.sh > ${RUN_DIR:-/workspace}/$(basename $b).log 2>&1
  echo "$(basename $b) exit $? $(( $(date +%s)-s ))s" >> $out
done
