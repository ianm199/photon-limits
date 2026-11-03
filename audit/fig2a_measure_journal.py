import sys, numpy as np
from PIL import Image
a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
H, W, _ = a.shape
black = a.max(axis=2) < 70
colsum = black.sum(axis=0); rowsum = black.sum(axis=1)
sx = int(np.argmax(colsum[: W // 4])); sy = int(H // 2 + np.argmax(rowsum[H // 2:]))
def groups(idx):
    idx = np.array(idx)
    return [g for g in np.split(idx, np.where(np.diff(idx) > 2)[0] + 1) if len(g)]
# y ticks with their length to the right of the spine
yt = []
for g in groups([y for y in range(H) if black[y, sx + 2: sx + 6].all()]):
    y = int(round(g.mean())); n = 0
    while sx + 2 + n < W and black[y, sx + 2 + n]: n += 1
    yt.append((g.mean(), n))
yt = [(y, n) for y, n in yt if n < 60]
L = max(n for _, n in yt)
major = [y for y, n in yt if n > 0.7 * L]
print("ytick lengths", [(round(y,1), n) for y, n in yt])
xt = [g.mean() for g in groups([x for x in range(W) if black[sy - 6: sy - 2, x].all() and not black[sy - 60: sy - 2, x].all()])]
print("spine", sx, sy, "major y", [round(v, 1) for v in major], "x ticks", [round(v, 1) for v in xt])
major = sorted(major, reverse=True)       # bottom first: 10^0, 10^1, ...
y0 = major[0]; dec = np.mean(np.diff(major[::-1])) * -1 if False else (major[0] - major[1])
print("10^0 at y", round(y0, 1), "px per decade", round(dec, 1), "decade spacing", [round(major[i] - major[i + 1], 1) for i in range(len(major) - 1)])
xL = sorted([x for x in xt if x > sx + 10])
pxL = np.mean(np.diff(xL))
x1 = xL[0]
print("x(L=1)", round(x1, 1), "px per lambda", round(pxL, 1))
eta = lambda y: 10 ** ((y0 - y) / dec)
for L0, xc in [(1.0, x1), (0.5, x1 - 0.5 * pxL)]:
    res = {}
    for side, lo, hi in [("left", xc - 0.45 * pxL, xc - 0.04 * pxL), ("right", xc + 0.04 * pxL, xc + 0.21 * pxL)]:
        X, Y = [], []
        for x in range(int(lo), int(hi)):
            if x <= sx + 3 or x >= W: continue
            ys = np.where(black[int(y0 - 1.3 * dec): int(y0 + 0.2 * dec), x])[0]
            if len(ys): X.append(x); Y.append(int(y0 - 1.3 * dec) + ys.mean())
        if len(X) > 5:
            m, c = np.polyfit(X, Y, 1); res[side] = round(eta(m * xc + c), 3)
    print("L", L0, res)
