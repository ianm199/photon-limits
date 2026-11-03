#!/usr/bin/env bash
# Pinned Python toolchain for verify2 and audit/: numpy, scipy, pandas, mpmath, pillow, numba.
# Usage: verify2/env.sh python3 verify2/verify2.py ...
set -euo pipefail
NIXPKGS_REV=fe13242281a67641c0102cdb1087f0ebe586c7df
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-4} OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
exec nix shell --impure --expr "
  let pkgs = (builtins.getFlake \"github:NixOS/nixpkgs/${NIXPKGS_REV}\").legacyPackages.\${builtins.currentSystem};
  in pkgs.buildEnv {
    name = \"bounds-verify2-env\";
    paths = [ (pkgs.python3.withPackages (p: with p; [ numpy scipy pandas mpmath pillow numba ])) ];
  }
" --command "$@"
