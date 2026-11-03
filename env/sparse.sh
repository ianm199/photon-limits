#!/usr/bin/env bash
# Python with numpy, scipy and scikit-sparse (CHOLMOD): the field builder, the completion IPM and fast GCD.
# Desktop: nix shell (nixpkgs pinned as in builder/env.sh) with SuiteSparse; scikit-sparse is built once into env/.pylib.
# Pod (no nix): uses /workspace/venv, which the pod setup scripts create.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -x /workspace/venv/bin/python ]] && ! command -v nix >/dev/null; then
  exec /workspace/venv/bin/python -I "$@"
fi
env_expr='let pkgs = (builtins.getFlake "github:NixOS/nixpkgs/fe13242281a67641c0102cdb1087f0ebe586c7df").legacyPackages.${builtins.currentSystem}; in with pkgs; buildEnv { name = "sparse-ipm"; paths = [ (python3.withPackages (p: [ p.numpy p.scipy p.packaging p.cython p.pip p.setuptools p.wheel p.meson-python p.meson p.ninja ])) suitesparse suitesparse.dev pkg-config gcc ]; }'
if [[ ! -d "$here/.pylib/sksparse" ]]; then
  nix shell --impure --expr "$env_expr" -c sh -c '
    root=$(dirname "$(dirname "$(command -v python3)")")
    CFLAGS="-I$root/include -I$root/include/suitesparse" LDFLAGS="-L$root/lib" \
      pip install --quiet --no-build-isolation --no-deps --target "$1/.pylib" scikit-sparse==0.5.0' _ "$here" >&2
fi
exec nix shell --impure --expr "$env_expr" -c sh -c 'root=$(dirname "$(dirname "$(command -v python3)")"); LD_LIBRARY_PATH="$root/lib" PYTHONPATH="$0/.pylib" exec python3 "$@"' "$here" "$@"
