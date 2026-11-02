#!/usr/bin/env bash
# Local python with numpy and scipy via nix (the host has no system python3). Isolated mode (-I).
exec nix shell --impure --expr 'with import <nixpkgs> {}; python3.withPackages (p: [p.numpy p.scipy p.h5py])' -c python3 -I "$@"
