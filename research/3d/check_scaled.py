"""Checks for the large-l path of the zone instance.

  check_scaled.py

1. sphere_bound.blocks_scaled matches the direct blocks() where both are finite (l = 20 ... 56).
2. The l <= 24, 128-cell instance is bit-identical to the one behind the 16.489803 certificate.
3. zone_certify --stream gives the same instance hash and bounds as the stored-block path.
4. A 32-cell instance at l_max 128 builds with finite, normal entries.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sphere_bound as sb  # noqa: E402
import zone_certify as zc  # noqa: E402

T0 = time.time()
LAM = "runs/20261106T221835Z-x3d-xfer-n64-to-n128-edge/lam-certified.npy"
SHA_128 = "5c10a2a56fe14197c628f63325699a7e34d232086d8d9d19201f5afb059e1c8f"


def emit(rec):
    print(json.dumps(zc._strict({"wall_s": round(time.time() - T0, 1), **rec})), flush=True)


def direct(l, sector, nrad):
    keep = sb.L_SCALED
    sb.L_SCALED = 10**9
    try:
        return sb.blocks(l, sector, 0.3, nrad)
    finally:
        sb.L_SCALED = keep


def main():
    for nrad in (16, 32):
        for l in (20, 30, 40, 48, 56):
            for sector in ("M", "N"):
                with np.errstate(all="ignore"):
                    G0, u0 = direct(l, sector, nrad)
                G1, u1 = sb.blocks_scaled(l, sector, 0.3, nrad)
                ok = np.all(np.isfinite(G0)) and np.all(np.isfinite(u0))
                emit({"case": "scaled-vs-direct", "nrad": nrad, "l": l, "sector": sector, "direct_finite": bool(ok),
                      "G_rel": float(np.abs(G1 - G0).max() / np.abs(G0).max()) if ok else None,
                      "u_rel": float(np.abs(u1 - u0).max() / np.abs(u0).max()) if ok else None})
    be = np.linspace(0, math.pi, 5)
    inst = zc.build_instance(0.3, 0.1, 10 + 0.01j, 24, 128, be, "diag", "16", 64)
    emit({"case": "bit-identity-l24-n128", "sha": zc.instance_sha(inst), "match": zc.instance_sha(inst) == SHA_128})
    del inst
    lam = np.load(LAM)
    stored = zc.build_instance(0.3, 0.1, 10 + 0.01j, 8, 32, be, "diag", "16", 64)
    lazy = zc.build_instance(0.3, 0.1, 10 + 0.01j, 8, 32, be, "diag", "16", 64, stream=True)
    d = zc.anchor_dir(stored)
    lams = [lam, lam + 1e-6 * d]
    a = [zc.certify_point(stored, x)[:3] for x in lams]
    b, sha = zc.certify_stream(lazy, lams)
    emit({"case": "stream-vs-stored", "stored": a, "stream": [x[:3] for x in b],
          "sha_match": sha == zc.instance_sha(stored), "match": a == [x[:3] for x in b]})
    lazy = zc.build_instance(0.3, 0.1, 10 + 0.01j, 128, 32, be, "diag", "16", 160, stream=True)
    for m in (0, 1, 64, 127, 128):
        t = time.perf_counter()
        blk = lazy["block"](m)
        why = zc.validate_block(blk, lazy["na"] * lazy["nr"])
        emit({"case": "l128-block", "m": m, "n": len(blk["U"]), "precondition": why[:5],
              "U_absmax": float(np.abs(blk["U"]).max()), "seconds": round(time.perf_counter() - t, 1)})


if __name__ == "__main__":
    main()
