"""Second stage: link per-window detections into single-pass tracklets, fit orbits, check other passes.

Conventions (scripts/run_chunk.py): a stored peak is a local maximum (>= 5 sigma) of a half-day window's track-max S/N
map. (x, y) is the object's position at the window's first sub-window reference time tref0; (x + ox_s, y + oy_s) its
position at tref_s = tref0 + 6 s frames (s = 0, 1, 2) and cell_s its velocity cell there (px / frame). Pixel
coordinates are full-frame, 0-based, in the Sun-fixed image frame.
"""
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from . import DATA, REPO, SCCONF, SEASONS, sc_of_chunk, season_of_chunks, sungrazer_file, ephem, fastorb, frames, stack
from .orbits import to_pixels_t

DT = stack.FRAME_DT            # days per frame slot (40 min)
SUB = 6                        # frames between sub-window reference times
STEP = 9 * DT                  # window start step (quarter day)
WIN = 18 * DT                  # window length: windows closer than this share frames
REGIONS = {sc: c["region"] for sc, c in SCCONF.items()}   # y0, y1, x0, x1 per spacecraft (= preprocess.REGION)
REGION = REGIONS["A"]
POS_SIG, VEL_SIG = 0.5, 0.12   # per-peak position (integer offsets) and velocity-cell errors
SIDS = {sc: np.array(c["sid"]) for sc, c in SCCONF.items()}   # star drift, px / frame, season median
SID = SIDS["A"]
SID_TAB = {sc: np.array(c["sid_table"]) for sc, c in SCCONF.items()}


def sid_at(sc, t):
    """Star drift (u, v) in px/frame of spacecraft sc at JD t (array), interpolated in SCCONF's sid_table (uniform
    over the region to +-0.03)."""
    tab = SID_TAB[sc]; t = np.asarray(t, float)
    return np.stack([np.interp(t, tab[:, 0], tab[:, 1]), np.interp(t, tab[:, 0], tab[:, 2])], -1)


SID_TOL = 0.3
# linking tolerances vs window separation in steps: 99th percentiles of visible-fake pairs (pilot week)
K_TAB = np.array([1., 2., 3., 4.])
TP_TAB = 1.3 * np.array([2.5, 4.0, 6.5, 8.5])      # x1.3: accelerating fakes were split at the 99th pctl
TV_TAB = 1.3 * np.array([0.4, 0.5, 0.75, 0.8])
MAX_LINK_DT = 4.2 * STEP
MU = ephem.K_GAUSS ** 2
CHUNK_CORES = {"A": ("2008-12-10", "2009-01-05"), "B": ("2009-01-06", "2009-02-01"),
               "C": ("2009-02-02", "2009-02-28"), "PILOT": ("2008-12-10", "2008-12-15")}


# ---------------------------------------------------------------- season context: pointing and observer
class Pointing:
    """Per-frame RA/Dec WCS of several chunks merged in time order (duplicates dropped)."""

    def __init__(self, chunks):
        import pickle, sys
        sys.path.insert(0, str(REPO / "scripts"))
        import export_wcs
        rows = {}
        for ch in chunks:
            p = DATA / f"index_{ch}.pkl"
            if p.exists():
                idx = pickle.load(open(p, "rb"))
                for f, h, jd in zip(idx["files"], idx["hdrs"], idx["jd"]):
                    rows[f.name] = (jd, h)
            else:
                names, hdrs, jds = export_wcs.load(REPO / "results" / f"chunk_{ch}" / f"wcs_{ch}.json.gz")
                for n, h, jd in zip(names, hdrs, jds):
                    rows[n] = (jd, h)
        o = sorted(rows.values(), key=lambda r: r[0])
        self.jds = np.array([r[0] for r in o]); self.hdrs = [r[1] for r in o]
        self._w = {}

        # AZP projection parameters per frame (checked against astropy in tests: < 1e-6 px)
        g = lambda k: np.array([float(h[k]) for h in self.hdrs])
        for h in self.hdrs:
            assert h["CTYPE1A"] == "RA---AZP" and "PV2_2A" not in h and h.get("LONPOLEA", 180) == 180
        self.a0, self.d0 = np.deg2rad(g("CRVAL1A")), np.deg2rad(g("CRVAL2A"))
        self.mu = g("PV2_1A")
        self.crpix = np.stack([g("CRPIX1A"), g("CRPIX2A")], -1)
        M = np.stack([np.stack([g("PC1_1A") * g("CDELT1A"), g("PC1_2A") * g("CDELT1A")], -1),
                      np.stack([g("PC2_1A") * g("CDELT2A"), g("PC2_2A") * g("CDELT2A")], -1)], -2)   # (F, 2, 2)
        self.Minv = np.linalg.inv(M)

    def wcs(self, k):
        if k not in self._w:
            self._w[k] = frames.wcs_radec(self.hdrs[k])
        return self._w[k]

    def _proj(self, k, ra, dec):
        """World (rad) -> 0-based pixel with frame k's AZP WCS; k broadcastable with ra."""
        da = ra - self.a0[k]
        phi = np.pi + np.arctan2(-np.cos(dec) * np.sin(da),
                                 np.sin(dec) * np.cos(self.d0[k]) - np.cos(dec) * np.sin(self.d0[k]) * np.cos(da))
        sth = np.sin(dec) * np.sin(self.d0[k]) + np.cos(dec) * np.cos(self.d0[k]) * np.cos(da)
        cth = np.sqrt(np.clip(1 - sth ** 2, 0, None))
        mu = self.mu[k]
        R = np.degrees(1.0) * (mu + 1) * cth / (mu + sth)
        x, y = R * np.sin(phi), -R * np.cos(phi)
        Mi = self.Minv[k]
        px = Mi[..., 0, 0] * x + Mi[..., 0, 1] * y + self.crpix[k, 0] - 1
        py = Mi[..., 1, 0] * x + Mi[..., 1, 1] * y + self.crpix[k, 1] - 1
        return px, py

    def to_pixels(self, rel, ts):
        """rel (n, m, 3) observer->object vectors at times ts (m,) -> px, py (n, m). The RA/Dec->pixel mapping is
        interpolated linearly in time between the two frames around each time (as orbits.to_pixels_t)."""
        rel = np.asarray(rel); ts = np.asarray(ts, float)
        r = np.linalg.norm(rel, axis=-1)
        ra = np.arctan2(rel[..., 1], rel[..., 0]); dec = np.arcsin(rel[..., 2] / r)
        a = np.clip(np.searchsorted(self.jds, ts) - 1, 0, len(self.jds) - 2); b = a + 1
        f = (ts - self.jds[a]) / (self.jds[b] - self.jds[a])
        xa, ya = self._proj(a[None, :], ra, dec)
        xb, yb = self._proj(b[None, :], ra, dec)
        return xa + f * (xb - xa), ya + f * (yb - ya)

    def to_unit(self, x, y, t):
        """Pixel positions (n,) at time t -> ICRF unit vectors (n, 3) (mapping interpolated in time)."""
        a = int(np.clip(np.searchsorted(self.jds, t) - 1, 0, len(self.jds) - 2)); b = a + 1
        f = (t - self.jds[a]) / (self.jds[b] - self.jds[a])
        out = []
        for k in (a, b):
            ra, dec = self.wcs(k).pixel_to_world_values(x, y)
            ra, dec = np.deg2rad(ra), np.deg2rad(dec)
            out.append(np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1))
        u = (1 - f) * out[0] + f * out[1]
        return u / np.linalg.norm(u, axis=-1, keepdims=True)


SEASON = SEASONS["2009"]["span"]    # observer tables cover the whole searched span plus margins (per season)


def observer_season(t0=None, t1=None, sc="A", season="2009"):
    """STEREO-A (or -B) heliocentric ICRF position and velocity (AU, AU/day) as functions of UTC JD (hourly table,
    cached). The table spans `season` (vulcan.SEASONS) unless t0, t1 are given."""
    t0 = t0 or SEASONS[season]["span"][0]; t1 = t1 or SEASONS[season]["span"][1]
    cache = DATA / f"stereo{sc}_season_{t0}_{t1}.npz"
    if not cache.exists():
        tj, xyz, vxyz = ephem.vectors(SCCONF[sc]["naif"], t0, t1, "1h")
        tj = Time(tj, format="jd", scale="tdb").utc.jd
        np.savez(cache, t=tj, xyz=xyz, v=vxyz)
    z = np.load(cache)
    t, xyz, v = z["t"], z["xyz"], z["v"]
    pos = lambda tt: np.stack([np.interp(tt, t, xyz[:, i]) for i in range(3)], -1)
    vel = lambda tt: np.stack([np.interp(tt, t, v[:, i]) for i in range(3)], -1)
    return pos, vel


class Ctx:
    """Pointing and observer of every spacecraft in a set of chunks (chunks SB* are STEREO-B)."""

    def __init__(self, chunks):
        self.scs = sorted({sc_of_chunk(c) for c in chunks})
        self.season = season_of_chunks(chunks)
        self.pt = {sc: Pointing([c for c in chunks if sc_of_chunk(c) == sc]) for sc in self.scs}
        self.obs = {sc: observer_season(sc=sc, season=self.season) for sc in self.scs}


# ---------------------------------------------------------------- peaks
_t = np.array([0., SUB, 2. * SUB])
_A = np.vstack([np.c_[np.ones(3), _t, _t ** 2 / 2] / POS_SIG, np.c_[np.zeros(3), np.ones(3), _t] / VEL_SIG])
_AP = np.linalg.pinv(_A)


class Peaks:
    """All stored peaks of one mode over several chunks, with kinematic fits."""

    def __init__(self, chunks, mode, res=REPO / "results"):
        parts, wparts = [], []
        for ch in chunks:
            d = Path(res) / f"chunk_{ch}"
            df = pd.read_csv(d / f"cands_{mode}.csv.gz"); df["chunk"] = ch; df["sc"] = sc_of_chunk(ch)
            parts.append(df)
            wd = pd.read_csv(d / f"windows_{mode}.csv"); wd["chunk"] = ch; wd["sc"] = sc_of_chunk(ch)
            wparts.append(wd)
        self.df = c = pd.concat(parts, ignore_index=True)
        self.win = pd.concat(wparts, ignore_index=True)
        self.win["tref0"] = self.win.t0 + (SUB - 1) / 2 * DT
        self.mode = mode
        self.P = np.stack([c[["ox0", "ox1", "ox2"]].values + c.x.values[:, None],
                           c[["oy0", "oy1", "oy2"]].values + c.y.values[:, None]], -1).astype(float)   # (n, 3, 2)
        cells = c[["cell0", "cell1", "cell2"]].values
        self.sc = c.sc.values.astype(str)
        self.U = np.zeros(cells.shape + (2,))                                                             # (n, 3, 2)
        for sc in np.unique(self.sc):                       # velocity cells of each spacecraft's grid
            us, vs = stack.cells(sc); m = self.sc == sc
            self.U[m] = np.stack([us[cells[m]], vs[cells[m]]], -1)
        self.C = np.stack([(_AP @ np.r_[self.P[:, :, a].T / POS_SIG, self.U[:, :, a].T / VEL_SIG]).T for a in (0, 1)], 1)
        self.t0 = c.tref0.values
        self.snr = c.snr.values
        sid = np.zeros((len(c), 2))
        for s_ in np.unique(self.sc):
            m = self.sc == s_; sid[m] = sid_at(s_, self.t0[m])
        sid = sid.reshape(-1, 1, 2)
        self.sidereal = (np.hypot(*np.moveaxis(self.U - sid, -1, 0)) < SID_TOL).all(axis=1)
        self.known = np.zeros(len(c), bool)          # set by veto_known
        self.known_name = np.array([""] * len(c), dtype=object)

    def ev(self, rows, tm):
        """Kinematic position and velocity of peaks `rows` at tm frames after their tref0 -> (2, n), (2, n)."""
        C = self.C[rows]
        p = np.array([C[:, a, 0] + C[:, a, 1] * tm + C[:, a, 2] * tm ** 2 / 2 for a in (0, 1)])
        v = np.array([C[:, a, 1] + C[:, a, 2] * tm for a in (0, 1)])
        return p, v

    def obs(self, rows):
        """Observation list for orbit fits: times (k,), x (k,), y (k,) from the three sub-window positions."""
        t = (self.t0[rows][:, None] + np.arange(3)[None] * SUB * DT).ravel()
        return t, self.P[rows, :, 0].ravel(), self.P[rows, :, 1].ravel()

    def obs_sc(self, rows):
        """Spacecraft of each observation of pk.obs(rows)."""
        return np.repeat(self.sc[np.asarray(rows, int)], 3)


# ---------------------------------------------------------------- known objects
class Known:
    """Known asteroids, comets and planets (scripts/known_objects.py tables) for several chunks."""

    def __init__(self, chunks):
        names, kinds, tabs = [], [], []
        self.parts = []
        files = [(REPO / "results" / "known" / f"known_{ch}.npz", sc_of_chunk(ch)) for ch in chunks]
        for sc in sorted({sc_of_chunk(ch) for ch in chunks}):   # scripts/sungrazers.py (MPEC orbits), per spacecraft
            sg = sungrazer_file(sc, season_of_chunks(chunks))
            if sg.exists():
                files.append((sg, sc))
        for f, sc in files:
            z = np.load(f, allow_pickle=True)
            self.parts.append(dict(names=z["names"], kind=z["kind"], jd=z["jd"], ra=z["ra"], dec=z["dec"], V=z["V"],
                                   sc=sc))

    def at(self, ts, ctx, sc):
        """Positions of all objects at times ts in spacecraft sc's frames: list of (name, kind, px, py, V) (m,)."""
        out = []
        pointing = ctx.pt[sc]
        for p in self.parts:
            if p["sc"] != sc:
                continue
            inside = (ts >= p["jd"][0]) & (ts <= p["jd"][-1])
            if not inside.any():
                continue
            tt = ts[inside]
            for j in range(len(p["names"])):
                ra = np.interp(tt, p["jd"], np.unwrap(np.deg2rad(p["ra"][j])))
                dec = np.deg2rad(np.interp(tt, p["jd"], p["dec"][j]))
                u = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)[None]
                px, py = pointing.to_pixels(u, tt)
                V = np.interp(tt, p["jd"], p["V"][j])
                X = np.full(len(ts), np.nan); Y = X.copy(); VV = X.copy()
                X[inside], Y[inside], VV[inside] = px[0], py[0], V
                out.append((str(p["names"][j]), str(p["kind"][j]), X, Y, VV))
        return out


def veto_radius(kind, V):
    """Pixel radius around a known object inside which peaks are attributed to it."""
    V = np.where(np.isfinite(V), V, 12.0)
    if kind == "planet":
        return np.where(V < 0, 150.0, 60.0)      # Mercury (V -1.4) raises the shuffle peak density to 150 px
    if kind == "comet":
        return np.full(V.shape, 25.0)
    return 5.0 + 2.5 * np.clip(13.5 - V, 0, None)


VETO_VLIM = 17.0    # known objects fainter than this (when V is known) cannot make a peak: not used for vetoes
VETO_DV = 0.6       # px/frame: a peak is attributed to a known object only if its velocity also matches


def veto_known(pk, known, ctx):
    """Flag peaks attributed to known objects: within veto_radius of the object at the peak's own sub-window times
    and with matching velocity (sub-window 0), for objects with V <= VETO_VLIM or unknown V. Planets: position only
    (ghosts and bleed do not move with the planet), plus the saturation column of planets brighter than V = 0.
    Each spacecraft's peaks against the objects as seen from that spacecraft."""
    for sc in np.unique(pk.sc):
        idx = np.flatnonzero(pk.sc == sc)
        P, U = pk.P[idx], pk.U[idx]
        ts = np.unique(pk.t0[idx])
        tidx = {t: k for k, t in enumerate(ts)}
        cols = np.array([tidx[t] for t in pk.t0[idx]])
        m = len(ts)
        T = np.concatenate([ts + s_ * SUB * DT for s_ in range(3)] + [ts - DT / 2, ts + DT / 2])
        for name, kind, X, Y, V in known.at(T, ctx, sc):
            xs = np.stack([X[s_ * m:(s_ + 1) * m] for s_ in range(3)], 1)[cols]          # (n_peaks, 3)
            ys = np.stack([Y[s_ * m:(s_ + 1) * m] for s_ in range(3)], 1)[cols]
            v = V[:m][cols]
            ok = np.isfinite(xs).all(axis=1)
            if not ok.any():
                continue
            R = veto_radius(kind, v)
            d = np.hypot(P[:, :, 0] - xs, P[:, :, 1] - ys).min(axis=1)
            if kind == "planet":
                hit = ok & (d < R)
                hit |= ok & (v < 0) & (np.abs(P[:, :, 0] - xs).min(axis=1) < 8)
            else:
                ux = (X[4 * m:5 * m] - X[3 * m:4 * m])[cols]; uy = (Y[4 * m:5 * m] - Y[3 * m:4 * m])[cols]
                dv = np.hypot(U[:, 0, 0] - ux, U[:, 0, 1] - uy)
                bright = ~np.isfinite(v) | (v <= VETO_VLIM)
                hit = ok & bright & (d < R) & (dv < VETO_DV)
            pk.known[idx[hit]] = True
            pk.known_name[idx[hit]] = name


# ---------------------------------------------------------------- linking within a pass
def link_edges(pk, keep):
    """Pairs of kinematically consistent peaks in windows 0 < dt <= MAX_LINK_DT apart (compared at the midpoint),
    within one spacecraft's data."""
    I, J, SC = [], [], []
    for sc in np.unique(pk.sc):
        _link_edges_sc(pk, keep & (pk.sc == sc), I, J, SC)
    return np.array(I, int), np.array(J, int), np.array(SC)


def _link_edges_sc(pk, keep, I, J, SC):
    rows = np.flatnonzero(keep)
    wt = np.unique(pk.t0[rows])
    byw = {t: rows[pk.t0[rows] == t] for t in wt}
    for a, t1 in enumerate(wt):
        r1 = byw[t1]
        for t2 in wt[a + 1:]:
            dt = t2 - t1
            if dt > MAX_LINK_DT:
                break
            r2 = byw[t2]
            k = dt / STEP
            tp, tv = np.interp(k, K_TAB, TP_TAB), np.interp(k, K_TAB, TV_TAB)
            dtf = dt / DT
            p1, v1 = pk.ev(r1, dtf / 2); p2, v2 = pk.ev(r2, -dtf / 2)
            tree = cKDTree(p2.T)
            for i, lst in enumerate(tree.query_ball_point(p1.T, tp)):
                for j in lst:
                    dv = np.hypot(*(v1[:, i] - v2[:, j]))
                    if dv < tv:
                        dp = np.hypot(*(p1[:, i] - p2[:, j]))
                        I.append(r1[i]); J.append(r2[j]); SC.append(dp / tp + dv / tv + 0.25 * (k - 1))


def runs(t, gap):
    """Sorted times -> intervals [(lo, hi)] split where consecutive times are more than `gap` apart."""
    t = np.sort(np.asarray(t, float))
    if not len(t):
        return []
    cut = np.flatnonzero(np.diff(t) > gap)
    return [(float(t[i]), float(t[j])) for i, j in zip(np.r_[0, cut + 1], np.r_[cut, len(t) - 1])]


def count_disjoint(intervals, exclude=None):
    """Largest number of mutually non-overlapping intervals [(lo, hi), ...] (greedy by end time), ignoring those
    that overlap `exclude`. Used to count passes: one spacecraft's passes never overlap; a pass of the other
    spacecraft at the same time does not count again."""
    iv = sorted((iv for iv in intervals if exclude is None or iv[1] < exclude[0] or iv[0] > exclude[1]),
                key=lambda iv: iv[1])
    n, end = 0, -np.inf
    for lo, hi in iv:
        if lo > end:
            n += 1; end = hi
    return n


def n_independent(times):
    """Greedy count of mutually non-overlapping windows (start times >= one window length apart)."""
    cnt, last = 0, -1e9
    for t in np.sort(np.unique(times)):
        if t >= last + WIN - 1e-6:
            cnt += 1; last = t
    return cnt


def tracklets(pk, I, J, SC):
    """Chains by greedy assignment of links (lowest score first; one successor and one predecessor per peak). Each
    chain is one object's track through the windows; parallel chains of side peaks of the same bright object are
    merged afterwards (same positions within 3 px at common times)."""
    # greedy assignment: best-scored links first, each peak gets at most one successor and one predecessor;
    # a peak whose window already holds a chosen peak of the same chain-in-progress cannot be used twice
    succ, pred = {}, {}
    for e in np.argsort(SC, kind="stable"):
        i, j = int(I[e]), int(J[e])
        if i in succ or j in pred:
            continue
        succ[i] = j; pred[j] = i
    has_pred = set(pred)
    out = []
    for start in succ:
        if start in has_pred:
            continue
        chain = [start]
        while chain[-1] in succ:
            chain.append(succ[chain[-1]])
        sel = np.array(chain)
        out.append(dict(rows=sel, n_win=len(sel), n_ind=n_independent(pk.t0[sel]),
                        snr_sum=float(pk.snr[sel].sum()), snr_max=float(pk.snr[sel].max()),
                        t_first=float(pk.t0[sel].min()), t_last=float(pk.t0[sel].max())))
    return merge_parallel(pk, out)


SID_CHAIN_TOL = 0.15   # px/frame


def chain_motion(pk, rows):
    """Mean motion (px/frame) of a chain: least-squares line through all its sub-window positions."""
    t, x, y = pk.obs(rows)
    tf = (t - t.mean()) / DT
    if np.ptp(tf) == 0:
        return np.array([np.nan, np.nan])
    return np.array([np.polyfit(tf, x, 1)[0], np.polyfit(tf, y, 1)[0]])


def sidereal_chain(pk, rows):
    """Chains whose mean motion equals the star drift: star residuals that are coherent in time order even when
    the per-window velocity cells are biased (seen in the pilot: cells 1.0-1.2, chain motion 1.39-1.52 px/frame)."""
    m = chain_motion(pk, rows)
    return bool(np.hypot(*(m - sid_at(pk.sc[rows[0]], pk.t0[rows].mean()))) < SID_CHAIN_TOL)


def merge_parallel(pk, trk, rmax=3.0):
    """Drop chains that duplicate a stronger chain (side peaks of the same object): >= half of their windows have
    the stronger chain's peak within rmax px."""
    trk = sorted(trk, key=lambda t: -t["snr_sum"])
    kept = []
    for t in trk:
        pos = {pk.t0[r]: pk.P[r, 0] for r in t["rows"]}
        dup = False
        for k in kept:
            if pk.sc[k["rows"][0]] != pk.sc[t["rows"][0]]:
                continue
            common = [pk.P[r, 0] for r in k["rows"] if pk.t0[r] in pos]
            if not common:
                continue
            near = sum(np.hypot(*(pk.P[r, 0] - pos[pk.t0[r]])) < rmax for r in k["rows"] if pk.t0[r] in pos)
            if near >= 0.5 * len(t["rows"]):
                dup = True; break
        if not dup:
            kept.append(t)
    return kept


# ---------------------------------------------------------------- orbits
_E = ephem.EPS
_R_EQ2ECL = np.array([[1, 0, 0], [0, np.cos(_E), np.sin(_E)], [0, -np.sin(_E), np.cos(_E)]])


def elements(r, v):
    """Heliocentric ICRF state(s) (n, 3) AU, AU/day -> ecliptic J2000 elements a, e, i, om, w, ma (deg)."""
    r = r @ _R_EQ2ECL.T; v = v @ _R_EQ2ECL.T
    rn = np.linalg.norm(r, axis=-1); v2 = (v ** 2).sum(-1)
    h = np.cross(r, v); hn = np.linalg.norm(h, axis=-1)
    a = 1 / (2 / rn - v2 / MU)
    ev = ((v2 - MU / rn)[:, None] * r - (r * v).sum(-1)[:, None] * v) / MU
    e = np.linalg.norm(ev, axis=-1)
    inc = np.degrees(np.arccos(np.clip(h[:, 2] / hn, -1, 1)))
    nod = np.c_[-h[:, 1], h[:, 0], np.zeros(len(h))]
    nn = np.linalg.norm(nod, axis=-1)
    small = nn < 1e-12
    nod[small] = [1, 0, 0]; nn[small] = 1
    om = np.degrees(np.arctan2(nod[:, 1], nod[:, 0])) % 360
    # argument of latitude of perihelion and of the position, measured from the node in the orbit plane
    hu = h / hn[:, None]
    nu_ = nod / nn[:, None]
    m_ = np.cross(hu, nu_)
    es = np.where(e[:, None] > 1e-10, ev / np.maximum(e, 1e-300)[:, None], nu_)
    w = np.degrees(np.arctan2((es * m_).sum(-1), (es * nu_).sum(-1))) % 360
    lat = np.arctan2((r * m_).sum(-1), (r * nu_).sum(-1))
    nu = lat - np.radians(w)
    E = 2 * np.arctan2(np.sqrt(np.clip(1 - e, 0, None)) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))
    ma = np.degrees(E - e * np.sin(E)) % 360
    return a, e, inc, om, w, ma


def predict(state, epoch, ts, ctx, sc):
    """states (n, 6) heliocentric ICRF at `epoch` -> px, py (n, m) at times ts (light time included) in the frames
    of spacecraft sc (a letter, or one per time). Unbound or e >= 0.9 states give NaN."""
    a, e, inc, om, w, ma = elements(state[:, :3], state[:, 3:])
    bad = ~((a > 0) & (e < 0.9))
    a = np.where(bad, 0.2, a); e = np.where(bad, 0.0, e)
    ts = np.asarray(ts, float)
    if isinstance(sc, str):
        groups = [(sc, slice(None))]
    else:
        sc = np.asarray(sc)
        groups = [(s_, sc == s_) for s_ in np.unique(sc)]
    px = np.full((len(a), len(ts)), np.nan); py = px.copy()
    for s_, m in groups:
        tt = ts[m]
        app = fastorb.apparent_serial if len(a) <= 64 else fastorb.apparent
        rel, _ = app(a, e, inc, om, w, ma, np.full(len(a), epoch), tt, ctx.obs[s_][0](tt))
        px[:, m], py[:, m] = ctx.pt[s_].to_pixels(rel, tt)
    px[bad] = np.nan; py[bad] = np.nan
    return px, py


A_RNG = (0.04, 0.35)   # orbit prior for fits: semimajor axis (AU) and eccentricity (generous around the search
E_MAX = 0.5            # population a 0.07-0.21, e <= 0.15)
DCHI2 = 60.0           # admissible ranging states: chi2 < min + DCHI2


def _states(S, Sd, R, RD, L, Ld, tm):
    """Heliocentric states at time tm from observer state, topocentric distance/rate and line of sight/rate. The
    object is at S + R L at the emission time tm - R / c; it is moved along its velocity to tm (light time is
    applied again in predict)."""
    pos = S[None] + R[:, None] * L
    vel = Sd[None] + RD[:, None] * L + R[:, None] * Ld
    pos = pos + vel * (R / ephem.C_AU_D)[:, None]
    return np.c_[pos, vel]


def range_grid(pk, rows, ctx, extra=None, nrho=200, nrdot=161, rmax=0.40, gn_iter=2):
    """Systematic ranging. The line of sight L0 and its rate at the middle sub-window of the middle peak of `rows`
    come from that peak's kinematic fit; on a grid of (topocentric distance, its rate) the four line-of-sight
    parameters of every grid state are then improved by damped Gauss-Newton steps on all observations (the peaks'
    sub-window positions, plus `extra` (t, x, y, spacecraft)). States outside the orbit prior are dropped. Returns
    (states (k, 6) at epoch tm, tm, chi2 (k,)) for the admissible states, chi2 < min + DCHI2, best first."""
    sca = pk.sc[rows[0]]                     # the anchor tracklet is one spacecraft's
    pointing = ctx.pt[sca]
    obs_pos, obs_vel = ctx.obs[sca]
    mid = rows[len(rows) // 2]
    tm = pk.t0[mid] + SUB * DT
    h = 1.0 * SUB
    (p0, _), (pm, _), (pp, _) = (pk.ev(np.array([mid]), SUB + d) for d in (0, -h, h))
    L0 = pointing.to_unit(p0[0], p0[1], tm)[0]
    Ld0 = (pointing.to_unit(pp[0], pp[1], tm + h * DT)[0] - pointing.to_unit(pm[0], pm[1], tm - h * DT)[0]) / (2 * h * DT)
    S, Sd = obs_pos(np.array([tm]))[0], obs_vel(np.array([tm]))[0]
    sl = S @ L0; s2 = S @ S
    disc = sl ** 2 - s2 + rmax ** 2
    if disc <= 0:
        return None
    rho = np.linspace(max(-sl - np.sqrt(disc), 0.05), -sl + np.sqrt(disc), nrho)
    rdot = np.linspace(-0.12, 0.12, nrdot)
    R, RD = np.meshgrid(rho, rdot, indexing="ij"); R = R.ravel(); RD = RD.ravel()
    e1 = np.cross([0., 0., 1.], L0); e1 /= np.linalg.norm(e1); e2 = np.cross(L0, e1)
    E = np.stack([e1, e2])
    sub = rows if len(rows) <= 8 else rows[np.linspace(0, len(rows) - 1, 8).astype(int)]   # ranging: <= 8 peaks
    t, x, y = pk.obs(sub)
    so = pk.obs_sc(sub)
    if extra is not None:
        k = len(extra[0]) // 3
        e = np.arange(len(extra[0])) if k <= 4 else (3 * np.linspace(0, k - 1, 4).astype(int)[:, None] + np.arange(3)).ravel()
        t, x, y = np.r_[t, extra[0][e]], np.r_[x, extra[1][e]], np.r_[y, extra[2][e]]
        so = np.r_[so, extra[3][e]]
    so = sca if (so == sca).all() else so
    D = np.zeros((len(R), 4))

    def build(D):
        L = L0[None] + D[:, :2] @ E
        L /= np.linalg.norm(L, axis=1, keepdims=True)
        return _states(S, Sd, R, RD, L, Ld0[None] + D[:, 2:] @ E, tm)

    def resid(D):
        px, py = predict(build(D), tm, t, ctx, so)
        return np.concatenate([px - x, py - y], axis=1) / POS_SIG          # (N, 2k)

    a, e = elements(*np.split(build(D), 2, axis=1))[:2]
    keep = (a > A_RNG[0]) & (a < A_RNG[1]) & (e < E_MAX * 1.5)
    R, RD, D = R[keep], RD[keep], D[keep]
    if not len(R):
        return None
    steps = np.array([3e-4, 3e-4, 1e-3, 1e-3])     # rad, rad, rad/day, rad/day (~1 px, ~0.05 px/frame)
    for _ in range(gn_iter):
        r0 = resid(D)
        ok = np.isfinite(r0).all(axis=1)
        r0 = np.where(np.isfinite(r0), r0, 0)
        Jc = []
        for j in range(4):
            Dj = D.copy(); Dj[:, j] += steps[j]
            Jc.append((np.where(np.isfinite(rj := resid(Dj)), rj, 0) - r0) / steps[j])
        Jm = np.stack(Jc, -1)                                               # (N, 2k, 4)
        A = np.einsum("nki,nkj->nij", Jm, Jm); g = np.einsum("nki,nk->ni", Jm, r0)
        A += 1e-3 * np.einsum("nii->ni", A)[:, :, None] * np.eye(4)[None] + 1e-9 * np.eye(4)[None]
        step = -np.linalg.solve(A, g[..., None])[..., 0]
        D = np.where(ok[:, None], D + step, D)
    st = build(D)
    a, e = elements(st[:, :3], st[:, 3:])[:2]
    r = resid(D)
    chi2 = np.where(np.isfinite(r).all(axis=1), (np.nan_to_num(r) ** 2).sum(axis=1), np.inf)
    chi2[~((a > A_RNG[0]) & (a < A_RNG[1]) & (e < E_MAX))] = np.inf
    o = np.argsort(chi2)
    if not np.isfinite(chi2[o[0]]):
        return None
    o = o[chi2[o] < chi2[o[0]] + DCHI2]
    return st[o], tm, chi2[o]


TRIM_PX = 3.0     # peaks with a sub-window residual above this are dropped (one at a time) and the orbit refitted


def fit_orbit(pk, rows, ctx, extra_rows=(), trim=True, max_trim=4, nstart=5, x0=(), rmax=0.40):
    """Least-squares orbit (Cartesian state at the anchor time) to the sub-window positions of peaks `rows` (the
    anchor tracklet, used for ranging) plus `extra_rows` (peaks of other tracklets, e.g. other passes). Orbit prior
    as soft penalties. With trim, the worst peak is dropped while its largest residual exceeds TRIM_PX, as long as
    the anchor keeps >= 3 independent windows. Returns dict or None:
    state, epoch, cov, chi2, dof, rms (px), maxres (px), elements, cloud (admissible ranging states of the anchor),
    rows, extra_rows (peaks kept). x0: extra starting states (at the same anchor epoch, e.g. from earlier fits with
    fewer chains), tried besides the ranging starts."""
    rows = np.asarray(rows, int); extra_rows = np.asarray(extra_rows, int)
    g = range_grid(pk, rows, ctx, extra=(*pk.obs(extra_rows), pk.obs_sc(extra_rows)) if len(extra_rows) else None,
                   rmax=rmax)
    if g is None:
        return None
    st0, ep, _ = g
    scale = np.full(6, 1e-4)

    def run(rows, extra_rows, starts):
        allr = np.r_[rows, extra_rows].astype(int)
        t, x, y = pk.obs(allr)
        so = pk.obs_sc(allr)
        so = so[0] if (so == so[0]).all() else so

        def res(p):
            px, py = predict(p[None], ep, t, ctx, so)
            r = np.r_[px[0] - x, py[0] - y] / POS_SIG
            a, e = elements(p[None, :3], p[None, 3:])[:2]
            pen = [max(A_RNG[0] - a[0], 0, a[0] - A_RNG[1]) / 0.005, max(e[0] - E_MAX, 0) / 0.02]
            return np.r_[np.where(np.isfinite(r), r, 1e3), pen]

        best = None
        for s0 in starts:
            try:
                f = least_squares(res, s0, x_scale=scale, diff_step=1e-7, max_nfev=200)
            except Exception:
                continue
            if best is None or f.cost < best.cost:
                best = f
        if best is None:
            return None
        k = len(t)
        r = best.fun[:2 * k] * POS_SIG
        per = np.hypot(r[:k], r[k:]).reshape(-1, 3).max(axis=1)        # per peak: worst sub-window residual
        return best, allr, per

    starts = st0[np.linspace(0, len(st0) - 1, min(nstart, len(st0))).astype(int)]
    if len(x0):
        starts = np.r_[starts, np.atleast_2d(x0)]
    out = run(rows, extra_rows, starts)
    if out is None:
        return None
    for _ in range(max_trim if trim else 0):
        best, allr, per = out
        if per.max() <= TRIM_PX:
            break
        drop = allr[per.argmax()]
        r2 = rows[rows != drop]
        if n_independent(pk.t0[r2]) < 3:
            break
        rows, extra_rows = r2, extra_rows[extra_rows != drop]
        out = run(rows, extra_rows, [best.x])
        if out is None:
            return None
    best, allr, per = out
    k = 3 * len(allr)
    J = best.jac[:2 * k]
    dof = max(2 * k - 6, 1)
    chi2 = float((best.fun[:2 * k] ** 2).sum())
    try:
        cov = np.linalg.inv(J.T @ J) * max(chi2 / dof, 1.0)
    except np.linalg.LinAlgError:
        cov = None
    r = best.fun[:2 * k] * POS_SIG
    return dict(state=best.x, epoch=ep, cov=cov, chi2=chi2, dof=dof, cloud=st0, rows=rows, extra_rows=extra_rows,
                rms=float(np.sqrt(np.mean(r ** 2))), maxres=float(per.max()),
                elements=[float(v[0]) for v in elements(best.x[None, :3], best.x[None, 3:])])


def cloud_distance(fit, pk, rows, ctx):
    """Smallest distance (px) between the anchor's admissible-state predictions and the positions of peaks `rows`
    (worst over those peaks' tref0 positions, best over states): a cheap test before a joint fit."""
    t = pk.t0[rows]
    px, py = predict(fit["cloud"], fit["epoch"], t, ctx, pk.sc[rows[0]])
    d = np.hypot(px - pk.P[rows, 0, 0][None], py - pk.P[rows, 0, 1][None]).max(axis=1)
    return float(np.nanmin(d)) if np.isfinite(d).any() else np.inf


def clones(fit, n, rng):
    """Orbit clones drawn from the fit covariance (states at fit['epoch'])."""
    if fit["cov"] is None:
        return fit["state"][None]
    L = np.linalg.cholesky(fit["cov"] + 1e-30 * np.eye(6))
    return fit["state"][None] + rng.standard_normal((n, 6)) @ L.T
