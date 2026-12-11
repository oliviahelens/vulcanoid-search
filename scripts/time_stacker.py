#!/usr/bin/env python3
"""Build a Monte Carlo motion library for one pilot window and time both stacking levels on real-sized arrays.
Usage: time_stacker.py NSAMPLES [S] [NFRAMES]"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from vulcan import RAW, frames, ephem, library, stack

NSAMP = int(float(sys.argv[1])); S = int(sys.argv[2]) if len(sys.argv) > 2 else 6
NF = int(sys.argv[3]) if len(sys.argv) > 3 else 36
files = frames.list_frames(RAW, "20081210", "20081216")[:NF]
hdrs = [frames.header(f) for f in files]
jd = np.array([frames.frame_times(h)[1] for h in hdrs])
subs, tref = library.window_geometry(jd, S)
NS = len(subs)
hdr_ref = [hdrs[ix[len(ix) // 2]] for ix in subs]
# STEREO-A positions: dense table from Horizons, interpolated
tj, txyz, _ = ephem.vectors("-234", None, None, tlist=np.linspace(jd[0] - 0.2, jd[-1] + 0.2, 40))
obs_fn = lambda t: np.stack([np.interp(t, tj, txyz[:, i]) for i in range(3)], -1)
REGION = (280, 760, 480, 1024); TILE = 32
H, W = REGION[1] - REGION[0], REGION[3] - REGION[2]
ntx, nty = (W + TILE - 1) // TILE, (H + TILE - 1) // TILE
t = time.time()
rng = np.random.default_rng(2)
lib, n_in = library.build(tref, hdr_ref, obs_fn, REGION, TILE, NSAMP, rng, report=lambda n, i, u: print(f'  samples {n:.1e} in-region {i} unique {u}', flush=True))
counts = np.array([len(v) for v in lib.values()])
print(f"window {NF} frames, NS={NS} sub-windows of {S}; samples {NSAMP:.1e}, in region {n_in}; "
      f"tiles {len(lib)}/{ntx*nty}; unique motions {counts.sum()} (max/tile {counts.max()}); {time.time()-t:.0f}s", flush=True)
start, mc, mox, moy = library.pack(lib, NS, ntx * nty)
tiles = np.array([(ty * TILE, tx * TILE) for ty in range(nty) for tx in range(ntx)], np.int64)
# synthetic frames for timing
rng = np.random.default_rng(0)
fr = rng.standard_normal((S, H, W)).astype(np.float32)
us, vs = stack.cells(); C = len(us)
sub = np.zeros((NS, C, H, W), np.float32)
dt = ((jd[subs[0]] - tref[0]) / stack.FRAME_DT).astype(np.float32)
stack.substack(fr, dt, us, vs, sub[0])   # compile
t = time.time()
for s in range(NS):
    stack.substack(fr, dt, us, vs, sub[s])
t1 = time.time() - t
best = np.full((H, W), -1e9, np.float32); arg = np.zeros((H, W), np.int64)
stack.track_max(sub[:, :, :2, :2].copy(), tiles[:1], np.array([0, 1]), mc[:1], mox[:1], moy[:1], TILE, best[:2, :2].copy(), arg[:2, :2].copy())
t = time.time()
stack.track_max(sub, tiles, start, mc, mox, moy, TILE, best, arg)
t2 = time.time() - t
print(f"C={C} velocity cells, sub array {sub.nbytes/1e9:.2f} GB; level1 {t1:.1f}s, level2 {t2:.1f}s "
      f"({counts.sum()*NS*TILE*TILE/t2/1e9:.2f} G adds/s)")
