#!/usr/bin/env python3
"""Run one chunk of the vulcanoid search.

  run_chunk.py CHUNK lib                 motion libraries (one per 2-day block)
  run_chunk.py CHUNK prep MODE           preprocessing; MODE = real | fakes1 | fakes2 | fakes3
  run_chunk.py CHUNK stack MODE          half-day window stacks; MODE = real | fakesN | shuffleN
  run_chunk.py CHUNK all                 lib, prep real, shuffle1-3, prep+stack fakes1-3, stack real
                                        (chunks Y*: lib, prep real + fakes1-3, stack shuffle2, fakes1-3, real)
  run_chunk.py CHUNK dates               print the frame date range

CHUNK = A | B | C (see CHUNKS.md) or PILOT.
Data products go to data/ (git-ignored); small result tables to results/chunk_<CHUNK>/.
"""
import sys, os, time, csv, gzip, pickle
from pathlib import Path
from multiprocessing import Pool
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# spacecraft of this run (vulcan.SCCONF): chunks SB* are STEREO-B; set before any vulcan module is imported
os.environ["VULCAN_SC"] = "B" if len(sys.argv) > 1 and sys.argv[1].upper().startswith("SB") else "A"
# season (vulcan.SEASONS): chunks Y* are the second HI-1A year
os.environ["VULCAN_SEASON"] = "2010" if len(sys.argv) > 1 and sys.argv[1].upper().startswith("Y") else "2009"
import numpy as np
from scipy.ndimage import maximum_filter, spline_filter
from astropy.time import Time
from vulcan import RAW, DATA, REPO, SC, CONF, frames, ephem, library, stack, preprocess, fakes as fk_mod, fastorb

CHUNKS = {  # core = window start dates (inclusive); dl = frames used (core + margins)
    "A": (("2008-12-10", "2009-01-05"), ("2008-12-10", "2009-01-06")),
    "B": (("2009-01-06", "2009-02-01"), ("2009-01-05", "2009-02-02")),
    "C": (("2009-02-02", "2009-02-28"), ("2009-02-01", "2009-02-28")),
    # season extension (2009-03-01 -> 2009-05-20): gives >= 4 passes up to a = 0.21 AU
    "D": (("2009-03-01", "2009-03-27"), ("2009-02-28", "2009-03-28")),
    "E": (("2009-03-28", "2009-04-23"), ("2009-03-27", "2009-04-24")),
    "F": (("2009-04-24", "2009-05-20"), ("2009-04-23", "2009-05-21")),
    # STEREO-B HI-1, base season (same dates as A, B, C)
    "SB1": (("2008-12-10", "2009-01-05"), ("2008-12-10", "2009-01-06")),
    "SB2": (("2009-01-06", "2009-02-01"), ("2009-01-05", "2009-02-02")),
    "SB3": (("2009-02-02", "2009-02-28"), ("2009-02-01", "2009-02-28")),
    "PILOT": (("2008-12-10", "2008-12-15"), ("2008-12-10", "2008-12-16")),
    "SBPILOT": (("2009-01-05", "2009-01-06"), ("2009-01-04", "2009-01-07")),   # HI-1B test days
}
# second HI-1A year (season 2010): Y01-Y13, 28-day cores from 2009-12-10 to 2010-12-08, frames core +- 1 day
for _k in range(13):
    _c0 = Time("2009-12-10").jd + 28 * _k
    _d = lambda jd: Time(jd, format="jd").iso[:10]
    CHUNKS[f"Y{_k + 1:02d}"] = ((_d(_c0), _d(_c0 + 27)), (_d(_c0 - 1), _d(_c0 + 28)))
S = 6                 # frames per sub-window
NSUB = 3              # sub-windows per window (half day)
WSTEP = 9             # window start step (slots) = quarter day
NMIN = 12             # minimum frames in a window
LIB_DAYS = 2.0
LIB_SAMPLES = int(2e7)
TILE = 32
CLIP = 4.0            # per-frame S/N clip before stacking (cosmic rays, transient spots)
SNR_STORE = 5.0       # store local maxima above this (final threshold is set later from shuffles)
NPROC = 3
DT = stack.FRAME_DT

CH = sys.argv[1]
CORE, DL = CHUNKS[CH]
d8 = lambda s: s.replace("-", "")
PREP = DATA / "prep" / CH
LIB = DATA / "lib" / CH
RES = REPO / "results" / f"chunk_{CH}"
for p in (PREP, LIB, RES):
    p.mkdir(parents=True, exist_ok=True)


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


# ---------------------------------------------------------------- frame index and observer
def index():
    cache = DATA / f"index_{CH}.pkl"
    if cache.exists():
        return pickle.load(open(cache, "rb"))
    files = frames.list_frames(RAW, d8(DL[0]), d8(DL[1]))
    hdrs = [frames.header(f) for f in files]
    jd = np.array([frames.frame_times(h)[1] for h in hdrs])
    o = np.argsort(jd)
    idx = dict(files=[files[i] for i in o], hdrs=[hdrs[i] for i in o], jd=jd[o])
    pickle.dump(idx, open(cache, "wb"))
    return idx


def observer():
    cache = DATA / f"stereo{SC}_{CH}.npz"
    if not cache.exists():
        t0, t1 = Time(DL[0]).jd - 1.5, Time(DL[1]).jd + 2.5
        tl = np.arange(t0, t1, 1 / 24)
        tj, xyz, _ = ephem.vectors(CONF["naif"], None, None, tlist=tl)
        tj = Time(tj, format="jd", scale="tdb").utc.jd      # Horizons vector tables are labelled in TDB
        np.savez(cache, t=tj, xyz=xyz)
    z = np.load(cache)
    t, xyz = z["t"], z["xyz"]
    return lambda tt: np.stack([np.interp(tt, t, xyz[:, i]) for i in range(3)], -1)


def load_fakes(setno=None):
    rows = list(csv.DictReader(open(REPO / "fakes" / "fakes.csv")))
    if setno is not None:
        rows = [r for r in rows if int(r["set"]) == setno]
    f = {k: np.array([float(r[k]) for r in rows]) for k in ("a", "e", "i", "om", "w", "ma", "epoch", "D")}
    f["id"] = np.array([int(r["id"]) for r in rows]); f["hidden"] = np.array([int(r["hidden"]) for r in rows])
    return f


PLANETS = (("Mercury", "199"), ("Venus", "299"), ("Earth", "399"), ("Mars", "499"), ("Jupiter", "599"),
           ("Saturn", "699"))


def planets():
    """Pixel positions and V of bright planets in every frame (Horizons, observer = this run's spacecraft), cached."""
    cache = DATA / f"planets_{CH}.npz"
    if not cache.exists():
        idx = index()
        out = np.full((len(idx["jd"]), len(PLANETS), 3), np.nan)
        for p, (name, cmd) in enumerate(PLANETS):
            e, _ = ephem.observer_radec(cmd, idx["jd"])
            for k, h in enumerate(idx["hdrs"]):
                x, y = frames.wcs_radec(h).world_to_pixel_values(e[k, 0], e[k, 1])
                out[k, p] = (x, y, e[k, 5])
        np.savez(cache, xyv=out)
    return np.load(cache)["xyv"]


def frame_planets(xyv_k, margin=60):
    return [tuple(v) for v in xyv_k if np.isfinite(v[0]) and -margin < v[0] < 1024 + margin
            and -margin < v[1] < 1024 + margin and v[2] < 6]


# ---------------------------------------------------------------- preprocessing
def _prep_day(args):
    day, mode = args
    out = PREP / mode / f"{day}.npz"
    if out.exists():
        return day, "cached"
    idx = index(); obs_fn = observer()
    names = [f.parent.name for f in idx["files"]]
    core = [i for i, n in enumerate(names) if n == day]
    if not core:
        return day, "no frames"
    lo, hi = max(core[0] - 36, 0), min(core[-1] + 37, len(names))
    raw, hdrs = [], []
    fk = load_fakes(int(mode[-1])) if mode.startswith("fakes") else None
    for i in range(lo, hi):
        img, h = frames.load(idx["files"][i])
        if fk is not None:
            img = preprocess.inject_all(img, h, fk, obs_fn, idx["hdrs"], idx["jd"])
        raw.append(preprocess.highpass_full(img)); hdrs.append(h)
    # missing pixels (NaN rows in some frames) would spread through the spline prefilter: zero them there; the
    # target frame keeps its NaNs so they are masked in its difference image
    filt = [spline_filter(np.nan_to_num(r, nan=0.0).astype(np.float64), order=3).astype(np.float32) for r in raw]
    pl = planets()
    snr = np.array([preprocess.process(raw, filt, hdrs, i - lo, planets=frame_planets(pl[i])) for i in core], np.float16)
    tmp = out.with_suffix(".tmp.npz")
    np.savez(tmp, snr=snr, jd=idx["jd"][core], names=np.array([idx["files"][i].name for i in core]))
    os.replace(tmp, out)
    return day, f"{len(core)} frames"


def prep(mode):
    (PREP / mode).mkdir(parents=True, exist_ok=True)
    idx = index(); observer(); planets()
    days = sorted(set(f.parent.name for f in idx["files"]))
    t = time.time()
    with Pool(NPROC) as pool:
        for day, msg in pool.imap_unordered(_prep_day, [(d, mode) for d in days]):
            log("prep", mode, day, msg)
    log("prep", mode, "done in %.0f s" % (time.time() - t))


# ---------------------------------------------------------------- windows and libraries
def windows():
    idx = index()
    T0 = idx["jd"][0]
    slot = np.round((idx["jd"] - T0) / DT).astype(int)
    c0, c1 = Time(CORE[0]).jd, Time(CORE[1]).jd + 1
    out = []
    for s0 in range(0, slot.max() + 1, WSTEP):
        ts = T0 + s0 * DT
        if not (c0 <= ts < c1):
            continue
        members = [[i for i in np.flatnonzero((slot >= s0 + m * S) & (slot < s0 + (m + 1) * S))] for m in range(NSUB)]
        n = sum(len(m) for m in members)
        tref = np.array([T0 + (s0 + m * S + (S - 1) / 2) * DT for m in range(NSUB)])
        out.append(dict(w=len(out), s0=s0, t0=ts, tref=tref, members=members, n=n))
    return out


def lib_for(t):
    b = int(np.floor((t - Time(CORE[0]).jd) / LIB_DAYS))
    return LIB / f"lib_{b:03d}.npz", b


def build_libs():
    idx = index(); obs_fn = observer()
    ws = windows()
    blocks = sorted(set(lib_for(w["t0"])[1] for w in ws))
    for b in blocks:
        path = LIB / f"lib_{b:03d}.npz"
        if path.exists():
            continue
        tc = Time(CORE[0]).jd + (b + 0.5) * LIB_DAYS
        tref = tc + np.arange(NSUB) * S * DT
        t = time.time()
        lib, n_in = library.build(tref, idx["hdrs"], idx["jd"], obs_fn, preprocess.REGION, TILE, LIB_SAMPLES,
                                  np.random.default_rng(1000 + b), epoch=tref[0])
        y0, y1, x0, x1 = preprocess.REGION
        ntiles = ((y1 - y0 + TILE - 1) // TILE) * ((x1 - x0 + TILE - 1) // TILE)
        start, mc, mox, moy = library.pack(lib, NSUB, ntiles)
        np.savez(path, start=start, mc=mc, mox=mox, moy=moy)
        log("lib", b, "tracks", len(mc), "in-region samples", n_in, "%.0f s" % (time.time() - t))


# ---------------------------------------------------------------- stacking
class SNRStore:
    def __init__(self, mode):
        self.dir = PREP / mode; self.cache = {}

    def get(self, i, idx):
        day = idx["files"][i].parent.name
        if day not in self.cache:
            if len(self.cache) > 4:
                self.cache.pop(next(iter(self.cache)))
            z = np.load(self.dir / f"{day}.npz")
            self.cache[day] = {n: k for k, n in enumerate(z["names"])}, z["snr"]
        lut, arr = self.cache[day]
        return arr[lut[idx["files"][i].name]].astype(np.float32)


def stack_mode(mode):
    idx = index(); obs_fn = observer()
    base = "real" if mode.startswith("shuffle") or mode == "real" else mode
    store = SNRStore(base)
    y0, y1, x0, x1 = preprocess.REGION
    H, W = y1 - y0, x1 - x0
    ntx, nty = (W + TILE - 1) // TILE, (H + TILE - 1) // TILE
    tiles = np.array([(ty * TILE, tx * TILE) for ty in range(nty) for tx in range(ntx)], np.int64)
    us, vs = stack.cells()
    sub = np.zeros((NSUB, len(us), H, W), np.float32)
    fk = load_fakes(int(mode[-1])) if mode.startswith("fakes") else None
    shuffle_seed = int(mode[-1]) if mode.startswith("shuffle") else None
    cand_rows, fake_rows, win_rows = [], [], []
    libcache = {}
    for w in windows():
        if w["n"] < NMIN:
            win_rows.append(dict(w=w["w"], t0=w["t0"], n=w["n"], status="too few frames"))
            continue
        t = time.time()
        lpath, b = lib_for(w["t0"])
        if b not in libcache:
            libcache.clear(); z = np.load(lpath); libcache[b] = (z["start"], z["mc"], z["mox"], z["moy"])
        start, mc, mox, moy = libcache[b]
        allm = [i for m in w["members"] for i in m]
        data = {i: store.get(i, idx) for i in allm}
        # remove structure fixed in the (Sun-fixed) frame: per-pixel median over the window's frames
        med = np.median(np.array([data[i] for i in allm]), axis=0)
        data = {i: np.clip(data[i] - med, -CLIP, CLIP) for i in allm}   # no single frame may dominate a track
        if shuffle_seed is not None:      # shuffled time order: permute frame data among the window's time slots
            perm = np.random.default_rng(shuffle_seed * 100000 + w["w"]).permutation(allm)
            data = {i: data[j] for i, j in zip(allm, perm)}
        for m, mem in enumerate(w["members"]):
            if not mem:
                sub[m] = 0; continue
            fr = np.array([data[i] for i in mem])
            dtm = ((idx["jd"][mem] - w["tref"][m]) / DT).astype(np.float32)
            stack.substack(fr, dtm, us, vs, sub[m])
        best = np.full((H, W), -1e9, np.float32); arg = np.zeros((H, W), np.int64)
        stack.track_max(sub, tiles, start, mc, mox, moy, TILE, best, arg)
        snr = best / np.sqrt(w["n"])
        pk = (snr == maximum_filter(snr, size=5)) & (snr >= SNR_STORE)
        for yy, xx in zip(*np.nonzero(pk)):
            m = arg[yy, xx]
            cand_rows.append([w["w"], f"{w['tref'][0]:.6f}", x0 + xx, y0 + yy, f"{snr[yy, xx]:.3f}", w["n"], m]
                             + list(mox[m]) + list(moy[m]) + list(mc[m]))
        nloc = [int(((snr == maximum_filter(snr, size=5)) & (snr >= th)).sum()) for th in (5, 5.5, 6, 6.5, 7, 8)]
        if fk is not None:
            fake_rows += fake_truth(fk, w, idx, obs_fn, sub, snr)
        win_rows.append(dict(w=w["w"], t0=w["t0"], n=w["n"], status="ok", sec=round(time.time() - t, 1),
                             **{f"n_ge_{th}": v for th, v in zip((5, 5.5, 6, 6.5, 7, 8), nloc)}))
        log(mode, "window", w["w"], "n", w["n"], "peaks>=6:", nloc[2], ">=7:", nloc[4], "%.1fs" % (time.time() - t))
    hdr = (["w", "tref0", "x", "y", "snr", "n", "motion"] + [f"ox{s}" for s in range(NSUB)]
           + [f"oy{s}" for s in range(NSUB)] + [f"cell{s}" for s in range(NSUB)])
    with gzip.open(RES / f"cands_{mode}.csv.gz", "wt", newline="") as fh:
        wr = csv.writer(fh); wr.writerow(hdr); wr.writerows(cand_rows)
    if fake_rows:
        with gzip.open(RES / f"fakes_{mode}.csv.gz", "wt", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(fake_rows[0])); wr.writeheader(); wr.writerows(fake_rows)
    # written last: its presence marks the mode as finished (see 'all')
    with open(RES / f"windows_{mode}.csv", "w", newline="") as fh:
        keys = sorted({k for r in win_rows for k in r}, key=lambda k: list(win_rows[-1]).index(k) if k in win_rows[-1] else 99)
        wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); wr.writerows(win_rows)
    log(mode, "done:", len(cand_rows), "stored peaks")


def fake_truth(fk, w, idx, obs_fn, sub, snr):
    """Per fake in this window: position/velocity at the sub-window reference times, V, and the S/N obtained by
    stacking along its own (quantised) true track ('forced'), plus the blind-search S/N map value at its position."""
    x, y, u, v = _fake_track(fk, w["tref"], idx["hdrs"], idx["jd"], obs_fn)
    y0, y1, x0, x1 = preprocess.REGION
    H, W = y1 - y0, x1 - x0
    rel, hel = fastorb.apparent(fk["a"], fk["e"], fk["i"], fk["om"], fk["w"], fk["ma"], fk["epoch"],
                                w["tref"][1:2], obs_fn(w["tref"][1:2]))
    V = fk_mod.vmag(fk["D"], np.linalg.norm(hel[:, 0], axis=1), np.linalg.norm(rel[:, 0], axis=1),
                    fk_mod.phase_angle(hel[:, 0], rel[:, 0]))
    rows = []
    cell, okc = stack.cell_index(u, v)
    for j in range(len(fk["a"])):
        X, Y = x[j, 0] - x0, y[j, 0] - y0
        if not (0 <= X < W and 0 <= Y < H):
            continue
        Xi, Yi = int(round(X)), int(round(Y))
        forced = 0.0; ok = bool(okc[j].all())
        for m in range(NSUB):
            xm, ym = int(round(x[j, m] - x0)), int(round(y[j, m] - y0))
            if 0 <= xm < W and 0 <= ym < H and okc[j, m]:
                forced += sub[m, cell[j, m], ym, xm]
        forced /= np.sqrt(w["n"])
        blind = float(snr[max(Yi - 1, 0):Yi + 2, max(Xi - 1, 0):Xi + 2].max())
        rows.append(dict(w=w["w"], id=int(fk["id"][j]), hidden=int(fk["hidden"][j]), D=round(float(fk["D"][j]), 4),
                         V=round(float(V[j]), 3), x=round(x[j, 0], 2), y=round(y[j, 0], 2),
                         u=round(float(u[j, 0]), 3), v=round(float(v[j, 0]), 3), in_grid=int(ok),
                         forced=round(float(forced), 3), blind_map=round(blind, 3)))
    return rows


def _fake_track(fk, tref, hdrs, jds, obs_fn):
    from vulcan.orbits import to_pixels_t
    t3 = np.concatenate([tref - DT / 2, tref, tref + DT / 2])
    rel, _ = fastorb.apparent(fk["a"], fk["e"], fk["i"], fk["om"], fk["w"], fk["ma"], fk["epoch"], t3, obs_fn(t3))
    n = len(tref)
    px, py = to_pixels_t(rel, t3, hdrs, jds)
    return px[:, n:2 * n], py[:, n:2 * n], px[:, 2 * n:] - px[:, :n], py[:, 2 * n:] - py[:, :n]


if __name__ == "__main__":
    cmd = sys.argv[2]
    if cmd == "dates":                # frame date range (for scripts/run_year.sh)
        print(DL[0], DL[1])
    elif cmd == "lib":
        build_libs()
    elif cmd == "prep":
        prep(sys.argv[3])
    elif cmd == "stack":
        stack_mode(sys.argv[3])
    elif cmd == "all":
        # rerunnable: libraries and prepared days are skipped file by file, finished stack modes are skipped whole.
        # Every stage runs in a fresh process: the stacker starts OpenMP threads, and a process that has done so
        # cannot fork the preprocessing pool ("fork() called from a process already using GNU OpenMP").
        import subprocess

        def run(*a):
            subprocess.run([sys.executable, "-I", __file__, CH, *a], check=True)

        def done(m):
            return (RES / f"windows_{m}.csv").exists()
        run("lib")
        run("prep", "real")
        if CH.upper().startswith("Y"):
            # second year: all preparation first, then the raw frames can go (VULCAN_DROP_RAW=1: delete this chunk's
            # raw days that the next Y chunk does not use); one shuffle only (shuffle2, the base season's
            # false-alarm shuffle); prepared fakes are deleted once stacked (disk budget; NOTES)
            for m in ("fakes1", "fakes2", "fakes3"):
                if not done(m): run("prep", m)
            if os.environ.get("VULCAN_DROP_RAW") == "1":
                import shutil
                nxt = CHUNKS.get(f"Y{int(CH[1:]) + 1:02d}")
                keep = set() if nxt is None else {d8(Time(Time(nxt[1][0]).jd + k, format="jd").iso[:10])
                                                   for k in range(40)}
                for dd in sorted(RAW.iterdir()):
                    if d8(DL[0]) <= dd.name <= d8(DL[1]) and dd.name not in keep:
                        shutil.rmtree(dd)
                log("raw days of", CH, "deleted (kept", len(keep & {x.name for x in RAW.iterdir()}), "for the next chunk)")
            for m in ("shuffle2", "fakes1", "fakes2", "fakes3", "real"):
                if not done(m): run("stack", m)
                if m.startswith("fakes"):
                    import shutil; shutil.rmtree(PREP / m, ignore_errors=True)
        else:
            for m in ("shuffle1", "shuffle2", "shuffle3"):
                if not done(m): run("stack", m)
            for m in ("fakes1", "fakes2", "fakes3"):
                if not done(m): run("prep", m); run("stack", m)
            if not done("real"): run("stack", "real")
        log("ALL DONE")
