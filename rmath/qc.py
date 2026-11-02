"""Real-embedding QCQP helpers for the R studies.

Coordinates: x = (Re P_1..Re P_N, Im P_1..Im P_N, s), n = 2N + 1. A complex
linear form a.w over w = (P, s) with real s becomes alpha.x with
alpha = (a_P, i a_P, a_s). Quadratic constraints are built as real symmetric
sparse matrices from pairs of such forms:
  herm(alpha, beta, part): x^T Sym(part(conj(alpha) beta^T)) x = part(conj(a.w) (b.w))
  plain(alpha, beta, part): x^T Sym(part(alpha beta^T)) x       = part((a.w) (b.w))
"""

from __future__ import annotations

import os
import subprocess
import sys

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
BUILDER = os.path.join(os.path.dirname(HERE), "builder")
sys.path.insert(0, BUILDER)
from sdpa_write import SdpaProblem, write_sdpa  # noqa: E402

CSDP_PARAM = ("axtol=1e-9\natytol=1e-9\nobjtol=1e-9\npinftol=1e8\ndinftol=1e8\nmaxiter=400\n"
              "minstepfrac=0.90\nmaxstepfrac=0.97\nminstepp=1e-8\nminstepd=1e-8\nusexzgap=1\n"
              "tweakgap=0\naffine=0\nprintlevel=1\nperturbobj=1\nfastmode=0\n")


def lift(a_P, a_s=0.0):
    """Complex form over w = (P, s) -> complex coefficient vector over x."""
    a_P = np.asarray(a_P, dtype=np.complex128)
    return np.concatenate([a_P, 1j * a_P, [a_s]])


def _sym_from_rows(rows_idx, rows_val, n):
    """Sym(M) for M with a few nonzero rows: rows_val[k] is row rows_idx[k] (dense, real)."""
    r = np.repeat(np.asarray(rows_idx), n)
    c = np.tile(np.arange(n), len(rows_idx))
    v = np.concatenate(rows_val)
    M = sp.coo_matrix((v, (r, c)), shape=(n, n)).tocsr()
    return ((M + M.T) * 0.5).tocsr()


def quad_sparse_left(alpha_idx, alpha_val, beta, kind, part):
    """Quadratic for alpha sparse (few entries) and beta dense.
    kind 'herm': conj(alpha) beta^T; 'plain': alpha beta^T. part 're' or 'im'."""
    n = beta.shape[0]
    a = np.conj(alpha_val) if kind == "herm" else np.asarray(alpha_val)
    rows = []
    for av in a:
        row = av * beta
        rows.append(row.real if part == "re" else row.imag)
    return _sym_from_rows(alpha_idx, rows, n)


def quad_dense(alpha, beta, kind, part):
    a = np.conj(alpha) if kind == "herm" else alpha
    M = np.outer(a, beta)
    M = M.real if part == "re" else M.imag
    return 0.5 * (M + M.T)


def csdp_solve(workdir, block_sizes, c, mats, name="p", threads=1, timeout=None):
    """Writes an SDPA y-problem, runs CSDP, returns (y, X blocks dict, log text).
    The primal CSDP solves is max tr(F0 X) s.t. tr(F_i X) = c_i, X >= 0."""
    os.makedirs(workdir, exist_ok=True)
    path = os.path.join(workdir, name + ".dat-s")
    write_sdpa(SdpaProblem(list(block_sizes), np.asarray(c, float), mats), path, [name])
    with open(os.path.join(workdir, "param.csdp"), "w") as f:
        f.write(CSDP_PARAM)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    proc = subprocess.run(["csdp", name + ".dat-s", name + ".sol"], cwd=workdir, capture_output=True,
                          text=True, env=env, timeout=timeout)
    log = proc.stdout + proc.stderr
    with open(os.path.join(workdir, name + ".log"), "w") as f:
        f.write(log)
    return read_csdp_sol(os.path.join(workdir, name + ".sol"), block_sizes) + (log,)


def read_csdp_sol(path, block_sizes):
    with open(path) as f:
        y = np.array([float(v) for v in f.readline().split()])
        X = {}
        for b, s in enumerate(block_sizes, start=1):
            X[b] = np.zeros((abs(s), abs(s))) if s > 0 else np.zeros(abs(s))
        for line in f:
            t = line.split()
            if len(t) != 5 or t[0] != "2":
                continue
            b, i, j, v = int(t[1]), int(t[2]) - 1, int(t[3]) - 1, float(t[4])
            if block_sizes[b - 1] > 0:
                X[b][i, j] = v
                X[b][j, i] = v
            else:
                X[b][i] = v
    return y, X


def csdp_value(log, key="Primal objective value"):
    for line in log.splitlines():
        if line.startswith(key):
            return float(line.split(":")[1])
    return None
