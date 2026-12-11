#!/usr/bin/env python3
"""Monte Carlo: how many distinct image-plane motions do vulcanoid orbits produce over a stacking window of T days?
Counts occupied 1-px cells in (displacement at T, mid-window deviation from linear) per 64x64 tile."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from vulcan import RAW, frames, ephem, orbits

T = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
files = frames.list_frames(RAW, "20081210", "20081216")
hdrs = [frames.header(f) for f in files]
jd_all = np.array([frames.frame_times(h)[1] for h in hdrs])
k0 = 0; k2 = np.argmin(abs(jd_all - (jd_all[0] + T))); k1 = np.argmin(abs(jd_all - (jd_all[0] + jd_all[k2]) / 2))
ks = [k0, k1, k2]; jd = jd_all[ks]; H = [hdrs[k] for k in ks]
_, sxyz, _ = ephem.vectors("-234", None, None, tlist=jd)
rng = np.random.default_rng(1)
P = []
for _ in range(20):
    el = orbits.sample(200000, rng)
    rel, _ = orbits.apparent(el, jd[0], jd, sxyz)
    px, py = orbits.to_pixels(rel, H)
    ok = np.all((px > 0) & (px < 1023) & (py > 0) & (py < 1023), axis=1)
    P.append(np.c_[px[ok], py[ok]])
P = np.concatenate(P)
x0, x1, x2, y0, y1, y2 = P[:, 0], P[:, 1], P[:, 2], P[:, 3], P[:, 4], P[:, 5]
print(f"T={T:.2f} d (frames {k0},{k1},{k2})  objects in field over whole window: {len(P)}")
print("x0 range", np.percentile(x0, [0, 1, 50, 99, 100]).round(0), " y0 range", np.percentile(y0, [0, 1, 99, 100]).round(0))
dx, dy = x2 - x0, y2 - y0
cx, cy = x1 - (x0 + x2) / 2, y1 - (y0 + y2) / 2
print("displacement over T: dx pct", np.percentile(dx, [1, 50, 99]).round(1), " dy", np.percentile(dy, [1, 50, 99]).round(1))
print("mid deviation: cx pct", np.percentile(cx, [1, 50, 99]).round(2), " cy", np.percentile(cy, [1, 50, 99]).round(2))
tile = 64
tx, ty = (x0 // tile).astype(int), (y0 // tile).astype(int)
occ = {}
for key in set(zip(tx, ty)):
    m = (tx == key[0]) & (ty == key[1])
    cells = set(zip(np.round(dx[m]).astype(int), np.round(dy[m]).astype(int),
                    np.round(cx[m] / 0.7).astype(int), np.round(cy[m] / 0.7).astype(int)))
    occ[key] = (m.sum(), len(cells))
tot = sum(v[1] for v in occ.values())
print(f"tiles with objects: {len(occ)}; total occupied motion cells (lower bound): {tot}")
for key in sorted(occ, key=lambda k: -occ[k][1])[:5]:
    print("  tile", key, "samples", occ[key][0], "cells", occ[key][1])
