"""Rewrite a multi-block max-eigenvalue SDPA file as one block-diagonal block (cuHALLaR reads one block only).
Usage: merge_blocks.py <in.dat-s> <out.dat-s>
"""
import sys

src, dst = sys.argv[1:3]
lines = open(src).read().splitlines()
comment, m, nb, sizes, c = lines[0], lines[1], int(lines[2]), [int(s) for s in lines[3].split()], lines[4]
assert nb == len(sizes)
off = [sum(sizes[:i]) for i in range(nb)]
out = [comment + " (merged into one block-diagonal block)", m, "1", str(sum(sizes)), c]
for ln in lines[5:]:
    mat, blk, i, j, v = ln.split()
    out.append(f"{mat} 1 {int(i) + off[int(blk) - 1]} {int(j) + off[int(blk) - 1]} {v}")
open(dst, "w").write("\n".join(out) + "\n")
