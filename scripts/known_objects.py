#!/usr/bin/env python3
"""Known solar-system objects in the HI-1A search region for one chunk, as seen from STEREO-A (@-234).

  known_objects.py CHUNK

1. Asteroids: SBDB orbits (H < 12.5, data/catalogs/sbdb_bright_asteroids.json) propagated 2-body every 3 h; objects
   that come within MARGIN px of the stacking region with 2-body V < VMAX are kept. (2-body positions from the 2026
   catalogue epoch are off by 20-80 px in 2008-09, hence the wide margin.)
2. Comets: SBDB comets with q < 1.3 AU and perihelion in the chunk's season window (vulcan.SEASONS comet_tp;
   2009: 2008-05 to 2009-09) (all of them; few).
3. For every kept object an hourly Horizons observer table from STEREO-A (UT) over the chunk.
Writes results/known/known_<CHUNK>.npz: names, jd (hourly grid), ra, dec, V (nobj, ntime).
Planets are handled separately (run_chunk.planets)."""
import sys, json, time
from pathlib import Path
import numpy as np
import requests

CH = sys.argv[1]
sys.argv = [sys.argv[0], CH]
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import run_chunk as rc
from vulcan import ephem, frames, DATA, REPO, SEASONS, season_of_chunk
from astropy.time import Time

MARGIN, VMAX = 150, 16.0
OUT = REPO / "results" / "known"; OUT.mkdir(parents=True, exist_ok=True)


def pointing():
    p = DATA / f"index_{CH}.pkl"
    if p.exists():
        idx = rc.index(); return idx["hdrs"], np.asarray(idx["jd"])
    import export_wcs
    _, hdrs, jds = export_wcs.load(REPO / "results" / f"chunk_{CH}" / f"wcs_{CH}.json.gz")
    return hdrs, np.asarray(jds)


def screen_asteroids(hdrs, jds, obs_fn):
    f = DATA / "catalogs/sbdb_bright_asteroids.json"
    if f.exists():
        d = json.load(open(f))
    else:                         # committed copy of the same SBDB query (for worker sessions without data/)
        import gzip
        d = json.load(gzip.open(REPO / "catalogs/sbdb_bright_asteroids.json.gz", "rt"))
    cols = {k: i for i, k in enumerate(d["fields"])}
    col = lambda k: np.array([float(r[cols[k]]) if r[cols[k]] not in (None, "") else np.nan for r in d["data"]])
    a, e, inc, om, w, ma, ep, H, G = (col(k) for k in ("a", "e", "i", "om", "w", "ma", "epoch", "H", "G"))
    G = np.where(np.isfinite(G), G, 0.15)
    names = np.array([r[cols["pdes"]].strip() for r in d["data"]])
    ok = np.flatnonzero((e < 1) & (a > 0))
    y0, y1, x0, x1 = rc.preprocess.REGION
    keep = set()
    for t in np.arange(jds[0], jds[-1], 0.125):
        xyz = ephem.ecl_to_eq(ephem.kepler_xyz(a[ok], e[ok], inc[ok], om[ok], w[ok], ma[ok], ep[ok], [t]))[:, 0, :]
        s = obs_fn(np.array([t]))[0]
        rel = xyz - s
        delta = np.linalg.norm(rel, axis=1); r = np.linalg.norm(xyz, axis=1); rs = np.linalg.norm(s)
        ph = np.rad2deg(np.arccos(np.clip((r**2 + delta**2 - rs**2) / (2 * r * delta), -1, 1)))
        V = ephem.hg_mag(H[ok], G[ok], r, delta, ph)
        ra, dec = ephem.radec_from_vec(rel)
        k = int(np.argmin(abs(jds - t)))
        px, py = frames.wcs_radec(hdrs[k]).world_to_pixel_values(ra, dec)
        hit = (px > x0 - MARGIN) & (px < x1 + MARGIN) & (py > y0 - MARGIN) & (py < y1 + MARGIN) & (V < VMAX)
        keep |= set(names[ok][hit])
    return sorted(keep)


def comets():
    p = {"fields": "pdes,full_name", "sb-kind": "c",
         "sb-cdata": json.dumps({"AND": ["q|LT|1.3", "tp|RG|%d|%d" % SEASONS[season_of_chunk(CH)]["comet_tp"]]})}
    d = requests.get("https://ssd-api.jpl.nasa.gov/sbdb_query.api", params=p, timeout=120).json()
    return [r[0].strip() for r in d["data"]]


def main():
    hdrs, jds = pointing()
    obs_fn = rc.observer()
    ast = screen_asteroids(hdrs, jds, obs_fn)
    com = comets()
    print(CH, len(ast), "asteroids pass the 2-body screen;", len(com), "comets", flush=True)
    t0 = Time(jds[0] - 0.5, format="jd").iso[:16]; t1 = Time(jds[-1] + 0.5, format="jd").iso[:16]
    pla = [("Mercury", "199"), ("Venus", "299"), ("Earth", "399"), ("Mars", "499"), ("Jupiter", "599"),
           ("Saturn", "699")]
    cache = DATA / "known" / CH; cache.mkdir(parents=True, exist_ok=True)
    names, kinds, tabs = [], [], []
    for nm, kind in [(x, "asteroid") for x in ast] + [(x, "comet") for x in com] + [(p[1], "planet") for p in pla]:
        f = cache / (nm.replace(" ", "_").replace("/", "_") + ".npz")
        if f.exists():
            z = np.load(f); jd, a = z["jd"], z["a"]
        else:
            if kind == "comet":
                cmd = f"DES={nm};CAP;NOFRAG;"
            elif kind == "planet":
                cmd = nm
            else:
                cmd = f"{nm};" if nm.isdigit() else f"DES={nm};"
            try:
                jd, a = ephem.observer_table(cmd, t0, t1, "1h")
            except Exception as ex:
                print("  failed", nm, str(ex)[:200], flush=True); continue
            np.savez(f, jd=jd, a=a)
            time.sleep(1.0)
        names.append(dict(pla).get(nm, nm) if kind != "planet" else [p[0] for p in pla if p[1] == nm][0])
        kinds.append(kind); tabs.append(a)
    n = min(len(t) for t in tabs)
    arr = np.array([t[:n] for t in tabs])
    np.savez_compressed(OUT / f"known_{CH}.npz", names=np.array(names), jd=jd[:n], ra=arr[:, :, 0], dec=arr[:, :, 1],
                        V=arr[:, :, 5], kind=np.array(kinds))
    print("wrote", OUT / f"known_{CH}.npz", len(names), "objects", flush=True)


if __name__ == "__main__":
    main()
