#!/usr/bin/env bash
# Runs on the pod. Installs cuLoRADS v1.1.0 and cuHALLaR under /workspace and runs each solver's self-test.
# cuHALLaR publishes no GitHub release; its binary archive is a git-lfs object in the repo, fetched at a
# pinned commit and checked against the sha256 in the LFS pointer.
set -uo pipefail
# The Deep Learning AMI puts CUDA 13.2 on LD_LIBRARY_PATH and PATH. Both solvers bundle their own CUDA user-space
# libraries (13.3 for cuLoRADS) and fail with symbol lookup errors when the system copies load first.
unset LD_LIBRARY_PATH CUDA_HOME CUDA_PATH CUDA_ROOT
PATH=$(tr : "\n" <<<"$PATH" | grep -v cuda | paste -sd:); export PATH
W=/workspace
CULORADS_TAG=v1.1.0
CULORADS_DIR="$W/cuLoRADS-1.1.0-linux-x86_64"
CUHALLAR_REF="${CUHALLAR_REF:-790680ff374dcea8d41ab9b23e9501cfa93906bd}"
mkdir -p "$W/dl" "$W/logs" "$W/runs" "$W/in"
FAIL=0
step() { local name="$1"; shift; echo; echo "=== $name"; local t0=$SECONDS; "$@"; local rc=$?; echo "=== $name: rc=$rc in $((SECONDS - t0)) s"; [[ $rc -eq 0 ]] || FAIL=1; return 0; }

env_report() {
  nvidia-smi
  nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv
  grep -m1 -w aes /proc/cpuinfo >/dev/null && echo "AES-NI: yes" || echo "AES-NI: NO"
  ldd --version | head -1
  command -v zstd >/dev/null || { sudo apt-get update -qq && sudo apt-get install -y -qq zstd; }
  zstd --version
}

culorads_fetch() {
  [[ -f "$W/dl/.culorads.ok" && -f "$CULORADS_DIR/VERSION" ]] && { echo "already fetched and verified"; return 0; }
  local base="https://github.com/COPT-Public/cuLoRADS/releases/download/$CULORADS_TAG"
  cd "$W/dl" || return 1
  curl -fL --retry 3 -sS -O "$base/cuLoRADS-1.1.0-linux-x86_64.tar.zst" -O "$base/cuLoRADS-1.1.0-linux-x86_64.tar.zst.sha256" || return 1
  sha256sum -c cuLoRADS-1.1.0-linux-x86_64.tar.zst.sha256 || return 1
  rm -rf "$CULORADS_DIR"
  tar --zstd -xf cuLoRADS-1.1.0-linux-x86_64.tar.zst -C "$W" || return 1
  touch "$W/dl/.culorads.ok"
}
culorads_verify() { cd "$CULORADS_DIR" && ./scripts/verify_install.sh; }
culorads_example() {
  cd "$CULORADS_DIR" && CUDA_VISIBLE_DEVICES=0 ./scripts/run_example.sh "$W/logs/culorads-example"
}

cuhallar_fetch() {
  [[ -f "$W/dl/.cuhallar.ok" && -d "$W/cuHALLaR/bin" ]] && { echo "already fetched and verified"; return 0; }
  cd "$W/dl" || return 1
  local ptr oid
  ptr=$(curl -fsSL "https://raw.githubusercontent.com/OPTHALLaR/cuHALLaR/$CUHALLAR_REF/cuHALLaR.tar.xz") || return 1
  oid=$(sed -n 's/^oid sha256://p' <<<"$ptr")
  echo "LFS pointer at $CUHALLAR_REF: oid=$oid"
  [[ -n "$oid" ]] || return 1
  curl -fL --retry 3 -sS -o cuHALLaR.tar.xz "https://media.githubusercontent.com/media/OPTHALLaR/cuHALLaR/$CUHALLAR_REF/cuHALLaR.tar.xz" || return 1
  echo "$oid  cuHALLaR.tar.xz" | sha256sum -c - || return 1
  rm -rf "$W/cuHALLaR"
  tar -xf cuHALLaR.tar.xz -C "$W" || return 1
  touch "$W/dl/.cuhallar.ok"
}
cuhallar_bin() { find "$W/cuHALLaR/bin" -maxdepth 1 -type f -iname cuhallar | head -1; }
cuhallar_tests() {
  local bin; bin=$(cuhallar_bin); [[ -n "$bin" ]] || { echo "no cuHALLaR binary under $W/cuHALLaR/bin"; ls -la "$W/cuHALLaR/bin"; return 1; }
  echo "binary: $bin"
  chmod +x "$bin"
  cd "$W/cuHALLaR" && "./bin/$(basename "$bin")" --run_tests
}

step "environment" env_report 2>&1 | tee "$W/logs/install-env.txt"
step "cuLoRADS download + checksum + extract" culorads_fetch 2>&1 | tee "$W/logs/install-culorads-fetch.txt"
step "cuLoRADS verify_install.sh" culorads_verify 2>&1 | tee "$W/logs/install-culorads-verify.txt"
step "cuLoRADS run_example.sh" culorads_example 2>&1 | tee "$W/logs/install-culorads-example.txt"
[[ "${SOLVERS:-both}" == culorads ]] || step "cuHALLaR download + checksum + extract" cuhallar_fetch 2>&1 | tee "$W/logs/install-cuhallar-fetch.txt"
[[ "${SOLVERS:-both}" == culorads ]] || step "cuHALLaR --run_tests" cuhallar_tests 2>&1 | tee "$W/logs/install-cuhallar-tests.txt"
echo; grep -h '^=== .*: rc=' "$W"/logs/install-*.txt
