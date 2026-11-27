#!/bin/sh
# Typeset paper.md to paper.pdf (typst) and paper.tex (for a later LaTeX submission).
# Usage (from bounds/): paper/build.sh
set -e
cd "$(dirname "$0")"
nix shell nixpkgs#pandoc nixpkgs#typst -c sh -c '
  pandoc paper.md -o paper.pdf --pdf-engine=typst \
    -V papersize=a4 -V margin.x=2.4cm -V margin.y=2.4cm -V fontsize=10.5pt -V mainfont="Libertinus Serif" \
  && pandoc -s paper.md -o paper.tex'
wc -w paper.md
