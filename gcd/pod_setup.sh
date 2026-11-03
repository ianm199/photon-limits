#!/usr/bin/env bash
# pod_setup.sh DOLPHINDES_SRC : run on the desktop; prepares the live pod of BOUNDS_POD_SLOT for GCD runs.
# Pushes gcd/, dolphindes (git 759ef85, MIT) and certifier/, then on the pod: apt SuiteSparse + OpenBLAS,
# venv /workspace/dv with numpy, scipy, scikit-sparse<0.5 and dolphindes, and a release build of the certifier.
set -euo pipefail
SRC=${1:?dolphindes source dir}
HERE=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$HERE/.." && pwd); POD="$ROOT/pod/bounds_pod.sh"
[ "$(git -C "$SRC" rev-parse HEAD)" = 759ef85ab2a29c628a4481619f7b52aff583a50f ] || { echo "dolphindes not at 759ef85" >&2; exit 1; }
tmp=$(mktemp -d)
tar -C "$SRC" --exclude=.git --exclude=examples -czf "$tmp/dolphindes.tgz" .
tar -C "$ROOT" --exclude=target --exclude=target-dev -czf "$tmp/certifier.tgz" certifier
"$POD" ssh "sudo mkdir -p /workspace && sudo chown ubuntu /workspace && mkdir -p /workspace/in /workspace/runs /workspace/src"
"$POD" push "$tmp/dolphindes.tgz" "$tmp/certifier.tgz" "$HERE"/*.py "$HERE"/*.sh
rm -rf "$tmp"
"$POD" ssh 'set -e; cd /workspace/src
  tar xzf ../in/certifier.tgz; mkdir -p dolphindes && tar -C dolphindes -xzf ../in/dolphindes.tgz
  sudo DEBIAN_FRONTEND=noninteractive apt-get -qq update >/dev/null
  sudo DEBIAN_FRONTEND=noninteractive apt-get -qq install -y libsuitesparse-dev libopenblas-dev python3-venv python3-dev build-essential pkg-config >/dev/null
  python3 -m venv /workspace/dv
  /workspace/dv/bin/pip -q install "numpy<2.3" scipy "scikit-sparse<0.5" nlopt matplotlib
  /workspace/dv/bin/pip -q install --no-deps -e /workspace/src/dolphindes
  command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
  . "$HOME/.cargo/env"; (cd certifier && cargo build --release -q)
  /workspace/dv/bin/python -c "import sksparse.cholmod, numpy, scipy, dolphindes; print(\"ok\", numpy.__version__, scipy.__version__)"
  ls -l certifier/target/release/certify; nproc; free -g | head -2'
