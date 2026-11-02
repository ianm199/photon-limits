"""Synthetic certifier instances for the size ladder.

Each instance is a max-eigenvalue SDP on one dense block,

    minimize y  subject to  y I - A  PSD,

where A is a complex Hermitian n x n matrix written in the repo's real
embedding [[Re A, -Im A], [Im A, Re A]] (block size 2n). The identity
direction is F_1 = I, so R = c_nu / lambda_min(F_nu) = 1. The dual is set
just below the optimum, y = lambda_max(A) - DELTA_REL * max|A|, so F(y) has
lambda_min about -DELTA_REL * max|A|. The certifier then runs the full path a
real dual takes: bound F_nu, bound F(y), apply the correction, re-check F(y').

Families:
  herm  A = (B + B^H) / (2 sqrt(n)), B complex Gaussian. Semicircle spectrum.
  ldos  A = (D G + G^H D^H) / 2 on a sqrt(n) x sqrt(n) pixel grid, with
        G_ij = (i/4) H0(k |x_i - x_j|) the 2D Helmholtz Green's function at
        lambda/20 pixels and D a diagonal of fixed unit phases. The structure
        follows -Sym(d_i G_ij) in the LDOS F(y); the values are not an LDOS
        instance.

Files are written once per (family, n, seed) and reused. Generation runs with
single-threaded BLAS, so the bytes depend only on the parameters and numpy.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path

import numpy as np

DELTA_REL = 1e-9
GENERATOR_VERSION = 1


def _herm(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    b = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    return (b + b.conj().T) / (2.0 * math.sqrt(n))


def _ldos(n: int, seed: int) -> np.ndarray:
    from scipy.special import hankel1

    side = math.isqrt(n)
    if side * side != n:
        side = math.ceil(math.sqrt(n))
    h = 1.0 / 20.0  # pixel pitch in wavelengths
    k = 2.0 * math.pi
    idx = np.arange(n)
    x = (idx % side) * h
    y = (idx // side) * h
    r = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
    # Self term: the kernel at a quarter pixel stands in for the cell average.
    r[idx, idx] = 0.25 * h
    g = 0.25j * hankel1(0, k * r)
    rng = np.random.default_rng(seed)
    d = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi, n))
    dg = d[:, None] * g
    return 0.5 * (dg + dg.conj().T)


FAMILIES = {"herm": _herm, "ldos": _ldos}


def _embed_lower(a: np.ndarray):
    """Lower-triangle (row >= col) entries of [[Re, -Im], [Im, Re]], 1-based."""
    n = a.shape[0]
    re, im = a.real, a.imag
    big = np.empty((2 * n, 2 * n))
    big[:n, :n] = re
    big[n:, n:] = re
    big[n:, :n] = im
    big[:n, n:] = -im
    rows, cols = np.tril_indices(2 * n)
    vals = big[rows, cols]
    keep = vals != 0.0
    return rows[keep] + 1, cols[keep] + 1, vals[keep]


def _write_sdpa(path: Path, n: int, a: np.ndarray) -> None:
    rows, cols, vals = _embed_lower(a)
    tmp = path.with_suffix(".tmp")
    with open(tmp, "w") as f:
        f.write(f'"bench synthetic max-eigenvalue SDP, complex n={n}, real block {2 * n}\n')
        f.write("1\n1\n")
        f.write(f"{2 * n}\n")
        f.write("1.0\n")
        # F_0 = A (embedded). SDPA entry lines are "matno blk i j value"; the
        # certifier mirrors lower entries, so write row >= col as (col, row).
        chunk = 1 << 20
        for s in range(0, len(vals), chunk):
            lines = [
                f"0 1 {c} {r} {v!r}\n"
                for r, c, v in zip(
                    rows[s : s + chunk].tolist(),
                    cols[s : s + chunk].tolist(),
                    vals[s : s + chunk].tolist(),
                )
            ]
            f.write("".join(lines))
        for i in range(1, 2 * n + 1):
            f.write(f"1 1 {i} {i} 1.0\n")
    os.replace(tmp, path)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def instance(cache: Path, family: str, n: int, seed: int = 20261101) -> dict:
    """Returns paths and size metadata, writing the files on first use."""
    if family not in FAMILIES:
        raise SystemExit(f"unknown synthetic family {family!r}; known: {sorted(FAMILIES)}")
    name = f"synth-{family}-n{n}-s{seed}-v{GENERATOR_VERSION}"
    d = cache / "instances" / name
    sdpa, meta, yfile, info = d / f"{name}.dat-s", d / f"{name}.json", d / "y.txt", d / "info.json"
    if not info.exists():
        d.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
        a = FAMILIES[family](n, seed)
        ev = np.linalg.eigvalsh(a) if n <= 6000 else None
        if ev is None:
            from scipy.sparse.linalg import eigsh

            lam_max = float(eigsh(a, k=1, which="LA", tol=1e-14)[0][0])
            lam_min = float("nan")
        else:
            lam_max, lam_min = float(ev[-1]), float(ev[0])
        scale = float(np.max(np.abs(np.concatenate([a.real.ravel(), a.imag.ravel()]))))
        y = lam_max - DELTA_REL * scale
        _write_sdpa(sdpa, n, a)
        sha = sha256_file(sdpa)
        meta.write_text(
            json.dumps(
                {
                    "identity_direction_index": 1,
                    "sense": {"scale": 1, "offset": 0},
                    "sdpa_sha256": sha,
                    "sha256": sha,
                },
                indent=2,
            )
            + "\n"
        )
        yfile.write_text(f"{y!r}\n")
        info.write_text(
            json.dumps(
                {
                    "id": name,
                    "family": family,
                    "seed": seed,
                    "generator_version": GENERATOR_VERSION,
                    "n": n,
                    "n_real": 2 * n,
                    "m": 1,
                    "sha256": sha,
                    "lambda_max": lam_max,
                    "lambda_min": lam_min,
                    "max_abs": scale,
                    "y": y,
                    "reference": lam_max,
                    "R": 1.0,
                },
                indent=2,
            )
            + "\n"
        )
    out = json.loads(info.read_text())
    out.update({"sdpa": str(sdpa), "meta": str(meta), "y_path": str(yfile)})
    return out
