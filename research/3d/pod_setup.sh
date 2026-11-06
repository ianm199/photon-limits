#!/usr/bin/env bash
# Python env for the 3D experiments on an AWS CPU pod. Records which sparse backends install.
set -uo pipefail
cd /workspace 2>/dev/null || { sudo mkdir -p /workspace && sudo chown "$USER" /workspace && cd /workspace; }
(python3 -m venv /workspace/venv || { sudo apt-get update -q && sudo apt-get install -y -q python3-venv && python3 -m venv /workspace/venv; }) >/dev/null
P=/workspace/venv/bin/pip
$P install -q numpy scipy clarabel mpmath   # Clarabel for the zone SQP; mpmath for the zone_certify self-test
for pkg in pypardiso python-mumps; do
  if $P install -q "$pkg" >/tmp/pip-$pkg.log 2>&1; then echo "backend $pkg ok"; else echo "backend $pkg FAILED: $(tail -1 /tmp/pip-$pkg.log)"; fi
done
/workspace/venv/bin/python -c 'import numpy, scipy, clarabel; print("numpy", numpy.__version__, "scipy", scipy.__version__, "clarabel ok")'
# `pod_setup.sh sdp`: CSDP and the Rust certifier for the SDP experiments (X2 on).
if [[ "${1:-}" == sdp ]]; then
  sudo apt-get install -y -q coinor-csdp >/dev/null 2>&1 || { sudo apt-get update -q >/dev/null && sudo apt-get install -y -q coinor-csdp >/dev/null; }
  command -v csdp && echo "csdp ok"
  command -v cargo >/dev/null || { curl -sSf https://sh.rustup.rs | sh -s -- -y -q --profile minimal >/dev/null; }
  source "$HOME/.cargo/env"
  (cd /workspace/b/certifier && CARGO_BUILD_JOBS=4 cargo build --release -q 2>&1 | tail -3) && ls -la /workspace/b/certifier/target/release/certify && echo "certifier ok"
fi
