#!/usr/bin/env python3
"""Pilot step 1: recover known asteroids in star-subtracted HI-1A frames using JPL Horizons positions seen from
STEREO-A (@-234). For each object: per-frame forced photometry and a stack of cutouts along its Horizons track.
Usage: pilot_known_measure.py START END NMAX"""
import sys, csv, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from scipy.ndimage import map_coordinates, median_filter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from vulcan import RAW, DATA, frames, ephem, align

start, end, nmax = sys.argv[1], sys.argv[2], int(sys.argv[3])
out = DATA / "pilot"; (out / "png").mkdir(parents=True, exist_ok=True)
files = frames.list_frames(RAW, start, end)
imgs, hdrs = zip(*(frames.load(f) for f in files))
imgs = np.array(imgs); hdrs = list(hdrs)
jd = np.array([frames.frame_times(h)[1] for h in hdrs])
print(len(files), "frames", flush=True)

# star-subtracted frames (cached)
cache = out / f"diff_{start}_{end}.npy"
if cache.exists():
    diff = np.load(cache)
else:
    diff = np.empty_like(imgs)
    for k in range(len(imgs)):
        d, _ = align.star_subtract(imgs, hdrs, k)
        # remove remaining smooth structure (streamers): subtract a 15x15 median
        d = np.where(np.isfinite(d), d, 0)
        diff[k] = d - median_filter(d, size=15)
        if k % 20 == 0:
            print("diff", k, flush=True)
    np.save(cache, diff)

names = [r["name"] for r in csv.DictReader(open(out / "known_screen.csv"))][:nmax]
R_AP, R_IN, R_OUT, HW = 2.5, 5, 9, 20
yy, xx = np.mgrid[-HW:HW + 1, -HW:HW + 1]
ap = np.hypot(xx, yy) <= R_AP
ann = (np.hypot(xx, yy) >= R_IN) & (np.hypot(xx, yy) <= R_OUT)


def cut(img, x, y):
    return map_coordinates(img, [yy + y, xx + x], order=1, mode="constant", cval=np.nan)


rows = []
fig, axs = plt.subplots(2, (len(names) + 1) // 2, figsize=(3 * ((len(names) + 1) // 2), 6.4))
for ax, nm in zip(axs.flat, names):
    num = nm.split()[0]
    eph, _ = ephem.observer_radec(f"{num};", jd)
    ra, dec, r, dlt, phase, V = eph.T
    px = np.full(len(jd), np.nan); py = px.copy()
    for k in range(len(jd)):
        px[k], py[k] = frames.wcs_radec(hdrs[k]).world_to_pixel_values(ra[k], dec[k])
    inside = np.where((px > HW + 2) & (px < 1023 - HW - 2) & (py > HW + 2) & (py < 1023 - HW - 2))[0]
    if len(inside) < 5:
        continue
    cuts = np.array([cut(diff[k], px[k], py[k]) for k in inside])
    st = np.nanmean(cuts, axis=0)
    # per-frame fluxes
    fl = np.array([np.nansum(c[ap] - np.nanmedian(c[ann])) for c in cuts])
    # noise of the stack: same aperture at 24 random offsets along the track
    rng = np.random.default_rng(0)
    ctrl = []
    for _ in range(24):
        ox, oy = rng.uniform(-60, 60, 2)
        ok = [i for i, k in enumerate(inside) if HW + 2 < px[k] + ox < 1001 - HW and HW + 2 < py[k] + oy < 1001 - HW]
        if len(ok) < 5:
            continue
        c = np.nanmean([cut(diff[inside[i]], px[inside[i]] + ox, py[inside[i]] + oy) for i in ok], axis=0)
        ctrl.append(np.nansum(c[ap] - np.nanmedian(c[ann])))
    sflux = np.nansum(st[ap] - np.nanmedian(st[ann]))
    snr = sflux / np.std(ctrl)
    # centroid of the stack within 4 px
    w = np.clip(st - np.nanmedian(st[ann]), 0, None) * (np.hypot(xx, yy) <= 4)
    cx, cy = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
    zp = np.nanmedian(V[inside]) + 2.5 * np.log10(sflux) if sflux > 0 else np.nan
    rows.append(dict(name=nm, n=len(inside), V=round(float(np.nanmedian(V[inside])), 2),
                     phase=round(float(np.nanmedian(phase[inside])), 1), flux=float(sflux), snr=round(float(snr), 1),
                     dx=round(float(cx), 2), dy=round(float(cy), 2), zp=round(float(zp), 3),
                     med_frame_flux=float(np.nanmedian(fl)), x0=float(px[inside[0]]), y0=float(py[inside[0]])))
    print(rows[-1], flush=True)
    ax.imshow(st, origin="lower", cmap="gray", vmin=-0.05, vmax=0.25)
    ax.set_title(f"{nm.split('(')[0].strip()}\nV={rows[-1]['V']} SNR={rows[-1]['snr']}", fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])
plt.tight_layout(); plt.savefig(out / "png" / f"known_stacks_{start}_{end}.png", dpi=110)
with open(out / f"known_measure_{start}_{end}.csv", "w", newline="") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
