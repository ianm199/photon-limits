#!/usr/bin/env python3
"""Traces the black dashed local-dual curve of 2504.10469 Fig. 2a (panel a raster, 1900 x 1800 crop).
Calibration from the tick marks (audit/fig2a_measure.py): 10^0 at y = 1485.5, 420 px per decade;
L = 1 at x = 416, 303 px per wavelength. Prints the local slope and value in 0.1 lambda windows."""
import sys, numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
black = a.max(axis=2) < 70
rows = []
for x in range(250, 730):
    ys = np.where(black[20:1620, x])[0] + 20
    if len(ys) == 0: continue
    # dashed curve is the topmost black run left of x=900 (above all colored curves)
    g = np.split(ys, np.where(np.diff(ys) > 2)[0] + 1)
    top = g[0]
    if len(top) > 25: continue
    rows.append((x, top.mean()))
R = np.array(rows)
L = 1 + (R[:, 0] - 416) / 303; eta = 10 ** ((1485.5 - R[:, 1]) / 420)
# local slope of log10 eta per lambda, in windows of 0.1 lambda
for c in np.arange(0.55, 2.0, 0.05):
    m = (L > c - 0.06) & (L < c + 0.06)
    if m.sum() > 6:
        k = np.polyfit(L[m], np.log10(eta[m]), 1)[0]
        print(f"L {c:.2f} slope {k:.3f} eta {10**np.polyval(np.polyfit(L[m], np.log10(eta[m]), 1), c):.3f} n {m.sum()}")
