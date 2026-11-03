#!/usr/bin/env bash
# calib_batch.sh JOBS_FILE PARALLEL : runs on the pod. Each non-comment line of JOBS_FILE holds the
# arguments of one calib_job.sh call; PARALLEL jobs run at once. STAMP and TYPE name the run dirs.
set -uo pipefail
export STAMP=${STAMP:-$(date -u +%Y%m%dT%H%M%SZ)} TYPE=${TYPE:?}
grep -v '^\s*#' "$1" | grep . | xargs -P "$2" -L 1 bash /workspace/in/calib_job.sh
