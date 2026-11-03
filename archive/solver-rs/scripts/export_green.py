"""Exports a matrix-free description of the g1 mode-converter family.

Run with the builder's toolchain:
  ../builder/env.sh python3 -I scripts/export_green.py --n 60 --out fixtures/green/n60 [--dense]

Reads builder/modeconv.py (unchanged) and writes, under --out:
  meta.json          grid, physics, the design/target pixel order, file shapes
  kernel.bin         kernel2d(k, h*sqrt(dr^2+dc^2), h) for dr in [-(R-1), R-1],
                     dc in [-(C-1), C-1], row-major, complex as (re, im) f64 pairs
  contrast.bin       contrast per grid point, column-major (Julia order), f64
  input.bin          incident field per grid point, column-major, complex
  c.bin              weighted, normalized output-mode vector over the target, complex
  wt.bin             target weights sqrt(1 + contrast) on the output column, f64
With --dense (G1 sizes only; builds the dense Schur complements):
  G_design.bin, G_target.bin (weighted), b_design.bin, b_target.bin (weighted),
  all row-major complex, b vectors already multiplied by b_scale.

The design region scales with n: --n 60 is the paper's 20x20 = 400 pixels,
--n 120 gives 1,600 and --n 240 gives 6,400 at the same physical geometry.
"""

import argparse
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "builder"))
import modeconv as mc  # noqa: E402


def wr(path, arr):
    a = np.ascontiguousarray(arr)
    if np.iscomplexobj(a):
        a = np.stack([a.real, a.imag], axis=-1)
    a.astype("<f8").tofile(path)


def build_geometry(n, width=1.6, height=1.0, contrast=10.0, k=2 * math.pi, wg_width=0.25,
                   d_size=1.0 / 3.0, in_mode=1, out_mode=2):
    """paper_mode_converter up to (not including) generate_G, so it scales."""
    g = mc.Grid.make(height, width, 1 / n, k)
    allidx = g.all_indices()
    wg = mc.slab_mask(g, height / 2, wg_width, allidx)
    g.contrast[allidx[wg, 0], allidx[wg, 1]] = contrast
    # add_mode, with the 2D apply done in chunks so large grids fit in memory.
    col = mc.vline_col(g, 0.0)
    rows = np.arange(g.dims[0])
    line = np.stack([rows, np.full_like(rows, col)], axis=1)
    _, vecs = mc.compute_modes(g, line)
    src = vecs[:, in_mode - 1]
    allpos = g.pos(allidx)
    linepos = g.pos(line)
    b = np.empty(len(allidx), dtype=np.complex128)
    step = 4096
    for s in range(0, len(allidx), step):
        b[s:s + step] = mc.generate_op(allpos[s:s + step], linepos, g.k, g.h, mc.kernel2d) @ src
    g.input += b.reshape(g.dims, order="F")
    x_pos = height / 2 - d_size / 2
    y_pos = width / 2 - d_size / 2
    dmask = mc.rect_mask(g, (x_pos, y_pos), (d_size, d_size), allidx)
    g.contrast[allidx[dmask, 0], allidx[dmask, 1]] = contrast
    tcol = mc.vline_col(g, width)
    tmask = allidx[:, 1] == tcol
    tidx = np.stack([rows, np.full_like(rows, tcol)], axis=1)
    _, ovecs = mc.compute_modes(g, tidx)
    w = np.sqrt(1 + g.contrast[:, -1])
    c = ovecs[:, out_mode - 1] * w
    c = c / np.linalg.norm(c)
    return g, allidx, dmask, tmask, c, w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=60)
    ap.add_argument("--out", required=True)
    ap.add_argument("--b-scale", type=float, default=256.0)
    ap.add_argument("--b-factor", type=float, default=1.0)
    ap.add_argument("--trace-bound", type=float, default=2300.0)
    ap.add_argument("--dense", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    g, allidx, dmask, tmask, c, w = build_geometry(a.n)
    R, C = g.dims
    dr = np.arange(-(R - 1), R)
    dc = np.arange(-(C - 1), C)
    D = g.h * np.sqrt(dr[:, None].astype(float) ** 2 + dc[None, :].astype(float) ** 2)
    kern = mc.kernel2d(g.k, D, g.h)
    wr(os.path.join(a.out, "kernel.bin"), kern)
    wr(os.path.join(a.out, "contrast.bin"), g.contrast.ravel(order="F"))
    wr(os.path.join(a.out, "input.bin"), g.input.ravel(order="F"))
    wr(os.path.join(a.out, "c.bin"), c)
    wr(os.path.join(a.out, "wt.bin"), w)
    meta = dict(
        n=a.n, h=g.h, k=g.k, dims=list(g.dims), b_scale=a.b_scale, b_factor=a.b_factor,
        trace_bound=a.trace_bound,
        design_mask=np.flatnonzero(dmask).tolist(),
        target_mask=np.flatnonzero(tmask).tolist(),
        n_design=int(dmask.sum()), n_target=int(tmask.sum()),
        kernel_shape=[2 * R - 1, 2 * C - 1],
        order="grid points are column-major (Julia); design and target pixels follow that order",
        source="builder/modeconv.py build steps of paper_mode_converter, without generate_G",
    )
    if a.dense:
        p = mc.paper_mode_converter(n=a.n)
        if not (np.allclose(p.c, c, rtol=0, atol=1e-14) and np.array_equal(p.grid.contrast, g.contrast)):
            raise SystemExit("exporter geometry differs from paper_mode_converter")
        wr(os.path.join(a.out, "G_design.bin"), p.phys.G_design)
        wr(os.path.join(a.out, "G_target.bin"), p.phys.G_target)
        wr(os.path.join(a.out, "b_design.bin"), p.phys.b_design * a.b_scale)
        wr(os.path.join(a.out, "b_target.bin"), p.phys.b_target * a.b_scale)
        meta["dense"] = dict(G_design=list(p.phys.G_design.shape), G_target=list(p.phys.G_target.shape))
    with open(os.path.join(a.out, "meta.json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(json.dumps({k: meta[k] for k in ("n", "dims", "n_design", "n_target", "kernel_shape")}))


if __name__ == "__main__":
    main()
