#!/usr/bin/env bash
# Same environment as sparse-ipm/run.sh (numpy, scipy, scikit-sparse); line-buffered.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONUNBUFFERED=1
exec stdbuf -oL -eL "$here/../../sparse-ipm/run.sh" "$@"
