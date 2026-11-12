"""Render binary masks (pixel order k = i*L + j, i along x away from the source) as PNG panels."""
import json, sys, zlib, struct
import numpy as np

def png(path, img):  # img: uint8 HxW greyscale
    h, w = img.shape
    raw = b"".join(b"\x00" + img[r].tobytes() for r in range(h))
    def chunk(t, d):
        c = struct.pack(">I", len(d)) + t + d
        return c + struct.pack(">I", zlib.crc32(t + d) & 0xffffffff)
    open(path, "wb").write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 0, 0, 0, 0))
                           + chunk(b"IDAT", zlib.compress(raw, 9)) + chunk(b"IEND", b""))

out = sys.argv[1]
for spec in sys.argv[2:]:
    name, path = spec.split("=")
    r = json.loads(open(path).read().splitlines()[-1])
    L = r["L_cells"]
    m = (np.frombuffer(r["mask"].encode(), dtype="S1") == b"1").reshape(L, L)   # m[i, j]: i = x index, j = y index
    scale = int(__import__("os").environ.get("SCALE", max(1, 960 // L)))
    img = np.where(m.T[::-1], 30, 235).astype(np.uint8)          # rows = y (top = +y), columns = x; source on the left
    img = np.kron(img, np.ones((scale, scale), np.uint8))
    png(f"{out}/{name}.png", img)
    cols = m.mean(axis=1)
    print(name, L, "fill", round(float(m.mean()), 4), "fill by x-quarter", [round(float(c), 3) for c in cols.reshape(4, -1).mean(axis=1)],
          "by |y| quarter from axis", [round(float(c), 3) for c in np.abs(m.mean(axis=0)).reshape(4, -1).mean(axis=1)])
