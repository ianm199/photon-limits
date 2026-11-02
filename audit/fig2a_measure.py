#!/usr/bin/env python3
"""Reads the local-dual (black dashed) curve of arXiv 2504.10469 Fig. 2a at given L.

Axis calibration from the tick marks on the left and bottom spines; the curve
value at L is the intersection of straight-line fits to the dashed segment on
each side of the vertex (the curve is a polyline through the computed L).
Usage: fig2a_measure.py panel_a.png
"""
import json, sys
import numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = a.shape
black = a.max(axis=2) < 70
# spines: the longest black column/row
colsum = black.sum(axis=0); rowsum = black.sum(axis=1)
xs_sp = int(np.argmax(colsum[: W // 4])); ys_sp = int(H // 2 + np.argmax(rowsum[H // 2:]))
# y ticks: short black runs just right of the left spine
ty = [y for y in range(H) if black[y, xs_sp + 4: xs_sp + 14].all()]
groups = np.split(np.array(ty), np.where(np.diff(ty) > 2)[0] + 1)
ytick = [float(g.mean()) for g in groups if len(g)]
tx = [x for x in range(W) if black[ys_sp - 14: ys_sp - 4, x].all()]
groups = np.split(np.array(tx), np.where(np.diff(tx) > 2)[0] + 1)
xtick = [float(g.mean()) for g in groups if len(g)]
out = dict(spine_x=xs_sp, spine_y=ys_sp, yticks=ytick, xticks=xtick)
print(json.dumps(out))

# dashed local-dual curve: black pixels inside the axes, fit each side of x(L)
y0, dec = ytick[[abs(t - 1485.5) < 2 for t in ytick].index(True)], 420.0
x1 = 416.0; pxl = xtick[2] - xtick[1]
def val(L, span=60):
    xL = x1 + (L - 1) * pxl
    res = {}
    for side, (lo, hi) in (("left", (xL - span, xL - 6)), ("right", (xL + 6, xL + span))):
        pts = [(x, y) for x in range(int(lo), int(hi)) for y in range(20, ys_sp - 20)
               if black[y, x] and x > xs_sp + 15]
        if len(pts) < 20:
            continue
        P = np.array(pts, float)
        # keep the band nearest the dashed curve: drop outliers from text by a robust fit
        k, b = np.polyfit(P[:, 0], P[:, 1], 1)
        r = np.abs(P[:, 1] - (k * P[:, 0] + b)); P = P[r < 6]
        k, b = np.polyfit(P[:, 0], P[:, 1], 1)
        res[side] = round(10 ** ((y0 - (k * xL + b)) / dec), 3)
    return res
for L in (0.5, 1.0, 1.5, 2.0):
    print(L, val(L, 60 if L > 0.5 else 40))
