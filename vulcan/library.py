"""Trial-motion library for one stacking window, built by Monte Carlo over vulcanoid orbits.

Each library entry is a distinct quantised track: for every sub-window s, the integer pixel offset of the object at
the sub-window reference time relative to its position at sub-window 0, and the velocity cell it has there.
Entries are grouped by the tile that holds the track's sub-window-0 position.
"""
import numpy as np
from . import orbits, stack, ephem, fastorb

STEP = stack.FRAME_DT


def window_geometry(jd_frames, S):
    """Split a window of frame times into sub-windows of S frames. Returns list of index arrays and reference times."""
    n = len(jd_frames) // S
    subs = [np.arange(s * S, (s + 1) * S) for s in range(n)]
    tref = np.array([jd_frames[ix].mean() for ix in subs])
    return subs, tref


def track_samples(el, epoch, tref, hdrs, jds, obs_fn):
    """Pixel positions and velocities (px / frame) at each reference time. obs_fn(jd array) -> STEREO-A xyz (n,3).
    hdrs, jds: frame headers and mid-times used to interpolate the RA/Dec->pixel mapping in time."""
    t3 = np.concatenate([tref - STEP / 2, tref, tref + STEP / 2])
    n_ = len(el["a"])
    rel, _ = fastorb.apparent(el["a"], el["e"], el["i"], el["om"], el["w"], el["ma"], np.full(n_, epoch), t3, obs_fn(t3))
    n = len(tref)
    px, py = orbits.to_pixels_t(rel, t3, hdrs, jds)
    x0, x1, x2 = px[:, :n], px[:, n:2 * n], px[:, 2 * n:]
    y0, y1, y2 = py[:, :n], py[:, n:2 * n], py[:, 2 * n:]
    return x1, y1, x2 - x0, y2 - y0


def build(tref, hdrs, jds, obs_fn, region, tile, n_samples, rng, batch=200000, epoch=None, report=None):
    """Return dict tile -> int array (n_motions, 3*NS) of distinct quantised tracks [ox..., oy..., cell...], and the
    number of samples that fell in the region. region = (ymin, ymax, xmin, xmax) in full-frame pixels."""
    ymin, ymax, xmin, xmax = region
    epoch = tref[0] if epoch is None else epoch
    H, W = ymax - ymin, xmax - xmin
    ntx = (W + tile - 1) // tile
    acc = []
    n_in = 0
    for b0 in range(0, n_samples, batch):
        el = orbits.sample(min(batch, n_samples - b0), rng)
        x, y, u, v = track_samples(el, epoch, tref, hdrs, jds, obs_fn)
        x = x - xmin; y = y - ymin
        ins = (x[:, 0] >= 0) & (x[:, 0] < W) & (y[:, 0] >= 0) & (y[:, 0] < H)
        c, okc = stack.cell_index(u, v)
        ins &= okc.all(axis=1)
        X0 = np.round(x[ins, 0]).astype(np.int32); Y0 = np.round(y[ins, 0]).astype(np.int32)
        ox = np.round(x[ins]).astype(np.int32) - X0[:, None]
        oy = np.round(y[ins]).astype(np.int32) - Y0[:, None]
        tid = (Y0 // tile) * ntx + (X0 // tile)
        acc.append(np.unique(np.c_[tid, ox, oy, c[ins]].astype(np.int32), axis=0))
        n_in += int(ins.sum())
        if len(acc) >= 10:
            acc = [np.unique(np.concatenate(acc), axis=0)]
        if report and (b0 // batch) % 10 == 9:
            u_ = np.unique(np.concatenate(acc), axis=0)
            acc = [u_]
            report(b0 + batch, n_in, len(u_))
    allm = np.unique(np.concatenate(acc), axis=0)
    lib = {}
    if len(allm):
        cut = np.flatnonzero(np.diff(allm[:, 0])) + 1
        for part in np.split(allm, cut):
            lib[int(part[0, 0])] = part[:, 1:]
    return lib, n_in


def pack(lib, NS, ntiles):
    """Convert library to arrays for stack.track_max: start (ntiles+1,), cell (M,NS), ox (M,NS), oy (M,NS)."""
    start = np.zeros(ntiles + 1, np.int64)
    parts = []
    for t in range(ntiles):
        m = lib.get(t, np.zeros((0, 3 * NS), np.int32))
        parts.append(m)
        start[t + 1] = start[t] + len(m)
    a = np.concatenate(parts).astype(np.int32)
    return start, np.ascontiguousarray(a[:, 2 * NS:]), np.ascontiguousarray(a[:, :NS]), np.ascontiguousarray(a[:, NS:2 * NS])
