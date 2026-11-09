#!/usr/bin/env bash
# gpu_setup.sh DOLPHINDES_SRC : run on the desktop; prepares the Runpod pod of BOUNDS_POD_SLOT for
# gcd/fast.py --gpu. Pushes gcd/, certifier/ and dolphindes (git 759ef85, MIT); on the pod: SuiteSparse
# (dolphindes imports scikit-sparse), a venv /workspace/dv with numpy, scipy, scikit-sparse<0.5, CuPy for
# CUDA 13, nvmath-python with cuDSS, and dolphindes, then a release build of the certifier.
# DOLPHINDES_SRC is a git checkout at 759ef85 or check.sh's extracted tarball, whose .tgz hash is checked.
set -euo pipefail
SRC=${1:?dolphindes source dir}
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/.." && pwd); POD="$ROOT/pod/runpod_pod.sh"
if [ "$(git -C "$SRC" rev-parse --show-toplevel 2>/dev/null)" = "$(cd "$SRC" && pwd -P)" ]; then
  [ "$(git -C "$SRC" rev-parse HEAD)" = 759ef85ab2a29c628a4481619f7b52aff583a50f ] || { echo "dolphindes not at 759ef85" >&2; exit 1; }
else
  echo "f81e77e817d0509a34b8680bf8a0a5a0dcb9c575ecbcc30b5306e02ea08a05c7  ${SRC%/}.tgz" | sha256sum -c --quiet - ||
    { echo "dolphindes at $SRC is neither a 759ef85 checkout nor check.sh's tarball" >&2; exit 1; }
fi
tmp=$(mktemp -d)
tar -C "$SRC" --exclude=.git --exclude=examples -czf "$tmp/dolphindes.tgz" .
tar -C "$ROOT" --exclude=target --exclude=target-dev -czf "$tmp/certifier.tgz" certifier
"$POD" ssh "mkdir -p /workspace/in /workspace/runs /workspace/src"
"$POD" push "$tmp/dolphindes.tgz" "$tmp/certifier.tgz" "$HERE"/*.py "$HERE"/*.sh
rm -rf "$tmp"
"$POD" ssh 'set -e; cd /workspace/src; mkdir -p dolphindes && tar -C dolphindes -xzf ../in/dolphindes.tgz
  DEBIAN_FRONTEND=noninteractive apt-get -qq update >/dev/null
  DEBIAN_FRONTEND=noninteractive apt-get -qq install -y libsuitesparse-dev libopenblas-dev python3-venv python3-dev build-essential pkg-config >/dev/null
  python3 -m venv /workspace/dv
  /workspace/dv/bin/pip -q install "numpy<2.3" scipy "scikit-sparse<0.5" matplotlib cupy-cuda13x "nvmath-python[cu13]"
  /workspace/dv/bin/pip -q install --no-deps -e /workspace/src/dolphindes
  /workspace/dv/bin/python -c "import sksparse.cholmod, cupy, nvmath, dolphindes; print(\"ok\", cupy.__version__, nvmath.__version__)"
  tar xzf ../in/certifier.tgz
  command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
  . "$HOME/.cargo/env"; (cd certifier && cargo build --release -q); ls -l certifier/target/release/certify
  nproc; free -g | head -2; nvidia-smi --query-gpu=name,memory.total --format=csv'
