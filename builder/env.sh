#!/usr/bin/env bash
# Runs a command inside the pinned toolchain used by the builder and the CPU
# reference solves: Python with numpy, scipy, scs, clarabel, cvxpy, plus CSDP.
# Usage: builder/env.sh python3 builder/build.py ...
set -euo pipefail
NIXPKGS_REV=fe13242281a67641c0102cdb1087f0ebe586c7df
# Single-threaded BLAS keeps floating-point reduction order fixed, which the
# byte-identical rebuild check depends on.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
exec nix shell --impure --expr "
  let pkgs = (builtins.getFlake \"github:NixOS/nixpkgs/${NIXPKGS_REV}\").legacyPackages.\${builtins.currentSystem};
  in pkgs.buildEnv {
    name = \"bounds-builder-env\";
    paths = [ (pkgs.python3.withPackages (p: with p; [ numpy scipy scs clarabel cvxpy ])) pkgs.csdp ];
  }
" --command "$@"
