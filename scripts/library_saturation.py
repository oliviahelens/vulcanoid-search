#!/usr/bin/env python3
"""How many distinct quantised tracks does a window need? Grow a Monte Carlo library and watch the unique count.
Usage: library_saturation.py NSAMPLES NFRAMES S"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from vulcan import RAW, frames, ephem, library

NSAMP, NF, S = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3])
files = frames.list_frames(RAW, "20081210", "20081216")[:NF]
hdrs = [frames.header(f) for f in files]
jd = np.array([frames.frame_times(h)[1] for h in hdrs])
subs, tref = library.window_geometry(jd, S)
hdr_ref = [hdrs[ix[len(ix) // 2]] for ix in subs]
tj, txyz, _ = ephem.vectors("-234", None, None, tlist=np.linspace(jd[0] - 0.2, jd[-1] + 0.2, 40))
obs_fn = lambda t: np.stack([np.interp(t, tj, txyz[:, i]) for i in range(3)], -1)
t0 = time.time()
lib, n_in = library.build(tref, hdr_ref, obs_fn, (280, 760, 480, 1024), 32, NSAMP, np.random.default_rng(3),
                          report=lambda n, i, u: print(f"samples {n:.1e} in-region {i} unique {u}  ({time.time()-t0:.0f}s)", flush=True))
print("final unique", sum(len(v) for v in lib.values()))
