"""SDPA sparse (.dat-s) reader, written separately from sdpa_write.py.

It follows the SDPA format specification rather than the writer: leading
comment lines start with '"' or '*', the separators ',', '(', ')', '{', '}'
count as whitespace, the first four data items are m, nBlocks, the block
structure and the c vector, and each later line is "matno blkno i j value".
Entries are upper or lower triangle; either is mirrored to a full symmetric
block. A repeated (matno, blkno, i, j) entry is an error.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

_SEP = re.compile(r"[,(){}]")


@dataclass
class SdpaData:
    m: int
    block_sizes: list[int]
    c: np.ndarray
    # blocks[k][b]: for SDP blocks a full symmetric scipy CSR matrix, for LP
    # blocks a dense 1-D array. k = 0 is F_0, b is the 0-based block index.
    blocks: list[list[object]]


def read_sdpa(path: str) -> SdpaData:
    with open(path, "r", encoding="ascii") as f:
        raw = f.read().splitlines()
    pos = 0
    while pos < len(raw) and (raw[pos].startswith('"') or raw[pos].startswith("*")):
        pos += 1

    def next_tokens(n_wanted: int | None):
        nonlocal pos
        out = []
        while pos < len(raw):
            line = _SEP.sub(" ", raw[pos]).split()
            pos += 1
            if not line:
                continue
            out.extend(line)
            if n_wanted is None or len(out) >= n_wanted:
                return out
        return out

    m = int(next_tokens(1)[0])
    nblocks = int(next_tokens(1)[0])
    bs_tok = next_tokens(nblocks)
    block_sizes = [int(float(t)) for t in bs_tok[:nblocks]]
    c_tok = next_tokens(m)
    c = np.array([float(t) for t in c_tok[:m]], dtype=np.float64)

    rows = {}
    seen = set()
    for line in raw[pos:]:
        t = _SEP.sub(" ", line).split()
        if not t:
            continue
        k, b, i, j = (int(x) for x in t[:4])
        v = float(t[4])
        if not (0 <= k <= m and 1 <= b <= nblocks):
            raise ValueError(f"bad entry: {line!r}")
        size = block_sizes[b - 1]
        n = abs(size)
        if not (1 <= i <= n and 1 <= j <= n):
            raise ValueError(f"index out of range: {line!r}")
        if size < 0 and i != j:
            raise ValueError(f"off-diagonal entry in LP block: {line!r}")
        key = (k, b, min(i, j), max(i, j))
        if key in seen:
            raise ValueError(f"duplicate entry: {line!r}")
        seen.add(key)
        rows.setdefault((k, b), []).append((i - 1, j - 1, v))

    blocks: list[list[object]] = []
    for k in range(m + 1):
        per = []
        for b in range(1, nblocks + 1):
            size = block_sizes[b - 1]
            ent = rows.get((k, b), [])
            if size < 0:
                d = np.zeros(-size)
                for i, _, v in ent:
                    d[i] = v
                per.append(d)
            else:
                if ent:
                    ii = np.array([e[0] for e in ent])
                    jj = np.array([e[1] for e in ent])
                    vv = np.array([e[2] for e in ent])
                    off = ii != jj
                    r = np.concatenate([ii, jj[off]])
                    cc = np.concatenate([jj, ii[off]])
                    val = np.concatenate([vv, vv[off]])
                    per.append(sp.csr_matrix((val, (r, cc)), shape=(size, size)))
                else:
                    per.append(sp.csr_matrix((size, size)))
        blocks.append(per)
    return SdpaData(m=m, block_sizes=block_sizes, c=c, blocks=blocks)


def eval_F(data: SdpaData, y: np.ndarray) -> list[object]:
    """Returns the blocks of F(y) = sum_i y_i F_i - F_0 (dense arrays)."""
    out = []
    for b, size in enumerate(data.block_sizes):
        if size < 0:
            acc = -data.blocks[0][b].copy()
            for i in range(1, data.m + 1):
                acc += y[i - 1] * data.blocks[i][b]
        else:
            acc = -data.blocks[0][b].toarray()
            for i in range(1, data.m + 1):
                coo = data.blocks[i][b].tocoo()
                if coo.nnz:
                    np.add.at(acc, (coo.row, coo.col), y[i - 1] * coo.data)
        out.append(acc)
    return out
