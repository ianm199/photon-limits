#!/usr/bin/env bash
# Runs a command inside the bench toolchain: Python with numpy and scipy, the
# Rust toolchain the certifier pins (rustc 1.99.0), gcc, and perf.
# Usage: bench/env.sh python3 bench/lib/run.py ...
set -euo pipefail
NIXPKGS_REV=d357a2b54f0b6dc4aeb4e993190a52cf151b6f24
exec nix shell --impure --expr "
  let pkgs = (builtins.getFlake \"github:NixOS/nixpkgs/${NIXPKGS_REV}\").legacyPackages.\${builtins.currentSystem};
  in pkgs.buildEnv {
    name = \"bounds-bench-env\";
    paths = [ (pkgs.python3.withPackages (p: with p; [ numpy scipy ])) pkgs.cargo pkgs.rustc pkgs.gcc pkgs.perf pkgs.git ];
  }
" --command "$@"
