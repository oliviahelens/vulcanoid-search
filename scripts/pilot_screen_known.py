#!/usr/bin/env python3
"""Pilot: screen bright known asteroids (H<12.5) for passage through HI-1A frames, using 2-body orbits
and STEREO-A positions from Horizons. Writes data/pilot/known_screen.csv."""
import sys, json, csv
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from vulcan import RAW, DATA
from vulcan import ephem, frames

start, end = sys.argv[1], sys.argv[2]   # YYYYMMDD
files = frames.list_frames(RAW, start, end)
hdrs = [frames.header(f) for f in files]
jd = np.array([frames.frame_times(h)[1] for h in hdrs])
print(len(files), "frames")
# STEREO-A heliocentric equatorial positions
sjd, sxyz, _ = ephem.vectors("-234", None, None, tlist=jd)
d = json.load(open(DATA / "catalogs/sbdb_bright_asteroids.json"))
cols = {k: i for i, k in enumerate(d["fields"])}
rows = d["data"]
def col(k, typ=float):
    return np.array([typ(r[cols[k]]) if r[cols[k]] not in (None, "") else np.nan for r in rows])
a, e, inc, om, w, ma, ep, H, G = (col(k) for k in ("a", "e", "i", "om", "w", "ma", "epoch", "H", "G"))
G = np.where(np.isfinite(G), G, 0.15)
ok = (e < 1) & (a > 0)
name = np.array([r[cols["full_name"]].strip() for r in rows])
idx = np.where(ok)[0]
hits = {}
step = 3   # every 3rd frame (~2 h) is enough for screening
for k in range(0, len(files), step):
    xyz = ephem.ecl_to_eq(ephem.kepler_xyz(a[idx], e[idx], inc[idx], om[idx], w[idx], ma[idx], ep[idx], [jd[k]]))[:, 0, :]
    rel = xyz - sxyz[k]
    delta = np.linalg.norm(rel, axis=1); r = np.linalg.norm(xyz, axis=1)
    rs = np.linalg.norm(sxyz[k])
    cosph = np.clip((r**2 + delta**2 - rs**2) / (2 * r * delta), -1, 1)
    V = ephem.hg_mag(H[idx], G[idx], r, delta, np.rad2deg(np.arccos(cosph)))
    ra, dec = ephem.radec_from_vec(rel)
    wcs = frames.wcs_radec(hdrs[k])
    px, py = wcs.world_to_pixel_values(ra, dec)
    inside = (px > -60) & (px < 1084) & (py > -60) & (py < 1084) & (V < 14.5) & np.isfinite(px)
    for j in np.where(inside)[0]:
        n = name[idx[j]]
        hits.setdefault(n, []).append((files[k].name, round(float(px[j]), 1), round(float(py[j]), 1), round(float(V[j]), 2)))
out = DATA / "pilot"; out.mkdir(parents=True, exist_ok=True)
with open(out / "known_screen.csv", "w", newline="") as fh:
    wr = csv.writer(fh); wr.writerow(["name", "n_frames", "minV", "first_frame", "x0", "y0"])
    for n, v in sorted(hits.items(), key=lambda kv: min(x[3] for x in kv[1])):
        wr.writerow([n, len(v), min(x[3] for x in v), v[0][0], v[0][1], v[0][2]])
        print(f"{n:40s} n={len(v):3d} Vmin={min(x[3] for x in v):5.2f}  first {v[0]}")
