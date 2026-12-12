"""Relative photometric check (scripts/zp_check.py; logs in results/calib/) of HI-1A vs HI-1B: the pilot's asteroid method (star-subtract with neighbour frames,
15x15 median, stack cutouts along the Horizons track, r=2.5 px aperture) run identically on both cameras.
Usage: zp_check.py CAM(hi1a|hi1b) KNOWN(A|SB1) START END"""
import sys, warnings
from pathlib import Path
sys.path.insert(0, "/home/user/vulcanoid-search")
import numpy as np
from scipy.ndimage import map_coordinates, median_filter
from vulcan import DATA, frames, align
warnings.filterwarnings("ignore")

cam, kn, start, end = sys.argv[1:5]
files = sorted(f for f in (DATA / "raw" / cam).glob("*/*_br11.fts") if start <= f.parent.name <= end)
imgs, hdrs = zip(*(frames.load(f) for f in files)); imgs = np.array(imgs); hdrs = list(hdrs)
jd = np.array([frames.frame_times(h)[1] for h in hdrs])
print(cam, len(files), "frames", flush=True)
diff = np.empty_like(imgs)
for k in range(len(imgs)):
    d, _ = align.star_subtract(imgs, hdrs, k)
    d = np.where(np.isfinite(d), d, 0)
    diff[k] = d - median_filter(d, size=15)
k = np.load(f"/home/user/vulcanoid-search/results/known/known_{kn}.npz", allow_pickle=True)
R_AP, R_IN, R_OUT, HW = 2.5, 5, 9, 20
yy, xx = np.mgrid[-HW:HW + 1, -HW:HW + 1]
ap = np.hypot(xx, yy) <= R_AP
ann = (np.hypot(xx, yy) >= R_IN) & (np.hypot(xx, yy) <= R_OUT)
cut = lambda img, x, y: map_coordinates(img, [yy + y, xx + x], order=1, mode="constant", cval=np.nan)
W = [frames.wcs_radec(h) for h in hdrs]
# planets: positions to exclude crowded tracks
pl = [i for i, kk in enumerate(k["kind"]) if kk == "planet"]
rows = []
extra = []
for i, (nm, kind) in enumerate(zip(k["names"], k["kind"])):
    if kind != "asteroid":
        continue
    ra = np.interp(jd, k["jd"], np.unwrap(np.radians(k["ra"][i])) ) ; ra = np.degrees(ra) % 360
    de = np.interp(jd, k["jd"], k["dec"][i]); V = np.interp(jd, k["jd"], k["V"][i])
    if not np.isfinite(V).any() or np.nanmin(V) > 13.5:
        continue
    px = np.full(len(jd), np.nan); py = px.copy()
    for j in range(len(jd)):
        px[j], py[j] = W[j].world_to_pixel_values(ra[j], de[j])
    ins = np.where((px > HW + 2) & (px < 1023 - HW - 2) & (py > HW + 2) & (py < 1023 - HW - 2) & np.isfinite(V))[0]
    if len(ins) < 20:
        continue
    st = np.nanmean([cut(diff[j], px[j], py[j]) for j in ins], axis=0)
    sflux = np.nansum(st[ap] - np.nanmedian(st[ann]))
    w = np.clip(st - np.nanmedian(st[ann]), 0, None) * (np.hypot(xx, yy) <= 4)
    cx, cy = (w * xx).sum() / w.sum(), (w * yy).sum() / w.sum()
    zp = np.nanmedian(V[ins]) + 2.5 * np.log10(sflux) if sflux > 0 else np.nan
    r = np.hypot(xx - cx, yy - cy)
    a4, n4 = r <= 4.5, (r >= 7) & (r <= 11)
    f4 = np.nansum(st[a4] - np.nanmedian(st[n4]))
    zp4 = np.nanmedian(V[ins]) + 2.5 * np.log10(f4) if f4 > 0 else np.nan
    b = st - np.nanmedian(st[n4]); m = (r <= 4) & (b > 0)
    sig = np.sqrt(np.nansum(b[m] * r[m] ** 2) / np.nansum(b[m]) / 2)
    peak = np.nanmax(st[r <= 1.5]) - np.nanmedian(st[ann])
    print(f"   r4.5 ZP={zp4:6.3f}  moment sigma={sig:.2f} px  peak/flux={peak / sflux:.3f}", flush=True)
    extra.append((zp4, sig, peak / sflux))
    rows.append((str(nm), len(ins), float(np.nanmedian(V[ins])), float(sflux), float(cx), float(cy), float(zp),
                 float(np.median(px[ins])), float(np.median(py[ins]))))
    print(f"{nm:>8} n={len(ins):3d} V={rows[-1][2]:5.2f} flux={sflux:7.3f} off=({cx:+.1f},{cy:+.1f}) ZP={zp:6.3f} "
          f"x~{rows[-1][7]:.0f} y~{rows[-1][8]:.0f}", flush=True)
z = np.array([r[6] for r in rows if abs(r[4]) < 1.5 and abs(r[5]) < 1.5 and r[3] > 0])
print(f"{cam}: centred objects {len(z)}, ZP median {np.median(z):.3f}, mean {z.mean():.3f}, std {z.std():.3f}, "
      f"sem {z.std() / np.sqrt(len(z)):.3f}")
e = np.array(extra)
ok = np.isfinite(e[:, 0])
print(f"{cam}: r4.5 ZP median {np.median(e[ok, 0]):.3f} mean {e[ok, 0].mean():.3f} sem {e[ok, 0].std() / np.sqrt(ok.sum()):.3f}; "
      f"sigma median {np.median(e[:, 1]):.2f} px; peak/flux median {np.median(e[:, 2]):.3f}")
