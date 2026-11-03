#!/usr/bin/env bash
# Same environment as env/sparse.sh (numpy, scipy, scikit-sparse); line-buffered.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONUNBUFFERED=1
exec stdbuf -oL -eL "$here/../../env/sparse.sh" "$@"
