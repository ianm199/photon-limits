"""Deterministic SDPA sparse (.dat-s) writer.

The file encodes the SDPA "y-problem":

    minimize   c^T y
    subject to F(y) = sum_i y_i F_i - F_0  is PSD (block diagonal).

A block with a negative size in the block structure line is an LP block: a
diagonal block whose entries must be nonnegative.

Determinism rules: entries are sorted by (matrix, block, i, j), only the upper
triangle (i <= j) is written, exact zeros are dropped, and every number is
printed with "%.17g", which round-trips float64 exactly.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp


@dataclass
class SdpaProblem:
    """Block-diagonal y-problem data.

    block_sizes: SDPA block structure; negative sizes mark LP blocks.
    c: objective vector, length m.
    mats: mats[k][b] is the block-b part of F_k for k = 0..m (F_0 first).
        Each entry is a scipy sparse matrix (SDP block, full symmetric) or a
        1-D numpy array (LP block diagonal). Missing entries are zero.
    """

    block_sizes: list[int]
    c: np.ndarray
    mats: list[dict[int, object]] = field(default_factory=list)

    @property
    def m(self) -> int:
        return len(self.c)


def _fmt(v: float) -> str:
    s = "%.17g" % v
    # Normalize negative zero so identical values always print identically.
    return "0" if s == "-0" else s


def _block_entries(blk, size: int):
    """Yields (i, j, v) 1-based upper-triangle entries, sorted, nonzero."""
    if size < 0:
        d = np.asarray(blk, dtype=np.float64).ravel()
        if d.shape[0] != -size:
            raise ValueError(f"LP block has {d.shape[0]} entries, expected {-size}")
        for i in np.flatnonzero(d):
            yield int(i) + 1, int(i) + 1, float(d[i])
        return
    a = sp.coo_matrix(blk)
    if a.shape != (size, size):
        raise ValueError(f"SDP block shape {a.shape}, expected {size}")
    dense_check = sp.csr_matrix(a)
    asym = abs(dense_check - dense_check.T)
    if asym.nnz and asym.max() > 0:
        raise ValueError("SDP block is not exactly symmetric")
    a = sp.triu(sp.csr_matrix(a)).tocoo()
    a.sum_duplicates()
    order = np.lexsort((a.col, a.row))
    for k in order:
        v = float(a.data[k])
        if v != 0.0:
            yield int(a.row[k]) + 1, int(a.col[k]) + 1, v


def write_sdpa(prob: SdpaProblem, path: str, comments: list[str]) -> str:
    """Writes the problem and returns the sha256 hex digest of the bytes."""
    if len(prob.mats) != prob.m + 1:
        raise ValueError("mats must hold F_0..F_m")
    lines = []
    for cmt in comments:
        if "\n" in cmt:
            raise ValueError("comment lines must be single lines")
        lines.append('" ' + cmt)
    lines.append(str(prob.m))
    lines.append(str(len(prob.block_sizes)))
    lines.append(" ".join(str(b) for b in prob.block_sizes))
    lines.append(" ".join(_fmt(float(v)) for v in prob.c))
    for k, blocks in enumerate(prob.mats):
        for b in sorted(blocks):
            size = prob.block_sizes[b - 1]
            for i, j, v in _block_entries(blocks[b], size):
                lines.append(f"{k} {b} {i} {j} {_fmt(v)}")
    data = ("\n".join(lines) + "\n").encode("ascii")
    with open(path, "wb") as f:
        f.write(data)
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
