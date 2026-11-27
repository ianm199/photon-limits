#!/usr/bin/env bash
# Python with numpy and matplotlib for the paper's figures (nix, as pod/py.sh).
exec nix shell --impure --expr 'with import <nixpkgs> {}; python3.withPackages (p: [p.numpy p.matplotlib])' -c python3 -I "$@"
