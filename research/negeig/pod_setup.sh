#!/usr/bin/env bash
# On the pod: Python venv with numpy, scipy, scikit-sparse<0.5 and dolphindes (759ef85), and a
# release build of the certifier. Inputs arrive in /workspace/in via bounds_pod.sh push.
set -euo pipefail
cd /workspace
sudo DEBIAN_FRONTEND=noninteractive apt-get -qq update >/dev/null
sudo DEBIAN_FRONTEND=noninteractive apt-get -qq install -y libsuitesparse-dev libopenblas-dev python3-venv python3-dev build-essential pkg-config jq >/dev/null
python3 -m venv /workspace/venv
/workspace/venv/bin/pip -q install "numpy<2.3" scipy "scikit-sparse<0.5"
mkdir -p src/dolphindes && tar -C src/dolphindes -xzf in/dolphindes.tgz
/workspace/venv/bin/pip -q install --no-deps -e src/dolphindes
/workspace/venv/bin/python -c "import numpy, scipy, sksparse.cholmod, dolphindes; print('py ok', numpy.__version__, scipy.__version__)"
tar -C src -xzf in/certifier.tgz
command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal >/dev/null; }
. "$HOME/.cargo/env"; (cd src/certifier && cargo build --release -q); ls -l src/certifier/target/release/certify
nproc; free -g | head -2
echo SETUP-DONE
