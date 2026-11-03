#!/usr/bin/env bash
# Desktop Python for gcd/: nixpkgs pinned as in builder/env.sh, SuiteSparse, scikit-sparse from
# sparse-ipm/.pylib (built by sparse-ipm/run.sh) and dolphindes from DOLPHINDES_SRC (git 759ef85).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${DOLPHINDES_SRC:?set DOLPHINDES_SRC to a dolphindes checkout at 759ef85}"
env_expr='let pkgs = (builtins.getFlake "github:NixOS/nixpkgs/fe13242281a67641c0102cdb1087f0ebe586c7df").legacyPackages.${builtins.currentSystem}; in with pkgs; buildEnv { name = "sparse-ipm"; paths = [ (python3.withPackages (p: [ p.numpy p.scipy p.matplotlib p.packaging p.cython p.pip p.setuptools p.wheel p.meson-python p.meson p.ninja ])) suitesparse suitesparse.dev pkg-config gcc ]; }'
exec nix shell --impure --expr "$env_expr" -c sh -c 'root=$(dirname "$(dirname "$(command -v python3)")"); LD_LIBRARY_PATH="$root/lib" PYTHONPATH="$0/../sparse-ipm/.pylib:$1:$0" exec python3 "${@:2}"' "$here" "$DOLPHINDES_SRC" "$@"
