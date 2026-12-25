#!/usr/bin/env python3
"""Vet the best candidates of a mode (normally `real`): the stage-1 detections and confirmations, filled up to
N_BEST with the strongest other chains so that the report can show why each one passed or failed.

  vet.py MODE [CHUNKS] [N_BEST]   -> results/analysis/<MODE>_vet.json, results/analysis/<MODE>_cutreq_<CH>.json

Per candidate:
  * stage-1 / stage-2 status, times, windows, S/N, motion, vulcanoid-prior orbit fit;
  * nearest known object of any brightness (asteroids, comets, the NRL sungrazer list with MPEC orbits, planets) over
    the chain's peaks: distance and velocity difference;
  * warm pixel test: a chain that is stationary in the Sun-fixed frame (|motion| < 0.15 px/frame);
  * star test: motion relative to the star drift;
  * sungrazer-like motion: the component of the motion towards the Sun, and whether the track points at the Sun;
  * free orbit fit (a up to 50 AU, e < 0.89, heliocentric distance up to 6 AU): whether a distant or eccentric orbit
    fits the single-pass track as well as a vulcanoid orbit does.
Cutout requests (for scripts/cutouts.py, per chunk) are written for every candidate.
"""
import sys, json, pickle
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent)); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from astropy.time import Time
from vulcan import link, REPO, SCCONF, ANALYSIS, sc_of_chunk, season_of_chunks
import analyse as an

A = ANALYSIS                       # per season (VULCAN_SEASON)
def free_fit(pk, rows, ctx):
    keep = link.A_RNG, link.E_MAX
    link.A_RNG, link.E_MAX = (0.04, 50.0), 0.89
    try:
        f = link.fit_orbit(pk, rows, ctx, rmax=6.0, nstart=9)
    finally:
        link.A_RNG, link.E_MAX = keep
    return f


def nearest_known(pk, rows, kn, ctx):
    ts = pk.t0[rows]
    best = None
    for name, kind, X, Y, V in kn.at(ts, ctx, pk.sc[rows[0]]):
        if not np.isfinite(X).any():
            continue
        d = np.hypot(pk.P[rows, 0, 0] - X, pk.P[rows, 0, 1] - Y)
        if not np.isfinite(d).any():
            continue
        k = int(np.nanargmin(d))
        if best is None or d[k] < best["dist_px"]:
            Vk = float(V[k]) if np.isfinite(V[k]) else None
            best = dict(name=name, kind=kind, dist_px=float(d[k]), V=Vk, median_dist_px=float(np.nanmedian(d)))
    return best


GHOST_C = np.array([511.5, 511.5])   # HI-1 internal-reflection ghost: the planet's point reflection through the image centre


def planet_ghost(pk, rows, kn, ctx):
    """Tests against the bright planets over the chain's peaks: 'column' (V <= 4) = x offset from the planet's CCD
    column (HI has no shutter: bright objects smear along their column during readout); 'mirror' (V <= 3) = offset
    from the planet's point reflection through the image centre (a ghost sits on it); 'direct' (V <= 3) = offset
    from the planet itself (an artefact that moves with the planet keeps a fixed offset). Returns the best of each:
    (planet, |mean offset| px, scatter px[, distance along the column])."""
    ts = pk.t0[rows]
    out = {}
    for name, kind, X, Y, V in kn.at(ts, ctx, pk.sc[rows[0]]):
        fin = np.isfinite(X)
        if kind != "planet" or fin.sum() < 0.8 * len(X) or np.nanmedian(V) > 4:
            continue
        Q = np.stack([X, Y], -1)[fin]; P = pk.P[rows, 0][fin]
        dx = P[:, 0] - Q[:, 0]                       # 'column': on the planet's CCD column (shutterless readout smear)
        c = (name, float(abs(dx.mean())), float(dx.std()), float(np.median(Q[:, 1] - P[:, 1])))
        if "column" not in out or c[1] < out["column"][1]:
            out["column"] = c
        if np.nanmedian(V) > 3:
            continue
        for how, G in (("mirror", 2 * GHOST_C - Q), ("direct", Q)):
            off = P - G
            m, s = float(np.hypot(*off.mean(0))), float(np.hypot(*off.std(0)))
            if how not in out or m < out[how][1]:
                out[how] = (name, m, s)
    return out


def main(mode, chunks, nbest):
    ctx, kn = an.context(chunks)
    season = season_of_chunks(chunks)
    for sc in sorted({sc_of_chunk(c) for c in chunks}):   # periodic comets the known tables miss: vetting only
        f = REPO / "results" / "known" / ("periodic_" + season + ("" if sc == "A" else "_" + sc) + ".npz")
        if f.exists():
            z = np.load(f, allow_pickle=True)
            kn.parts.append(dict(names=z["names"], kind=z["kind"], jd=z["jd"], ra=z["ra"], dec=z["dec"], V=z["V"], sc=sc))
    pk = link.Peaks(chunks, mode)
    s1 = pickle.load(open(A / f"{mode}_stage1.pkl", "rb"))["tracklets"]
    p2 = A / f"{mode}_stage2.pkl"
    s2 = {r["A"]: r for r in pickle.load(open(p2, "rb"))} if p2.exists() else {}
    sj = A / "summary.json"
    nthr = json.load(open(sj)).get("nind_threshold", an.NIND_STAGE1) if sj.exists() else an.NIND_STAGE1
    good = [t for t in s1 if an.stage1_ok(t, nthr)]
    key = lambda t: (s2.get(t["id"], {}).get("confirmed", False), s2.get(t["id"], {}).get("n_pass_loo") or 0,
                     s2.get(t["id"], {}).get("n_pass", 0), t["n_ind"], t["snr_sum"])
    good.sort(key=key, reverse=True)
    gid = {t["id"] for t in good}
    rest = sorted([t for t in s1 if t["id"] not in gid and t["n_ind"] >= 2 and not t["sidereal"]],
                  key=lambda t: (t["n_ind"], t["snr_sum"]), reverse=True)
    cands = good + rest[:max(0, nbest - len(good))]
    out, req = [], {}
    for t in cands:
        rows = np.asarray(t["rows"])
        mot = np.asarray(t["motion"], float)
        pos = pk.P[rows, 0].mean(axis=0)
        sc = str(pk.sc[rows[0]])
        sun = np.array(SCCONF[sc]["sun"])                 # Sun position in the Sun-fixed frames (px)
        to_sun = (sun - pos) / np.linalg.norm(sun - pos)
        f = t.get("fit")
        ff = free_fit(pk, rows, ctx)
        r2 = s2.get(t["id"], {})
        fails = []
        if t["n_ind"] < nthr: fails.append(f"only {t['n_ind']} independent windows (< {nthr})")
        if t["n_win"] < t["n_ind"] + 1: fails.append("no detection in the overlapping windows between independent ones")
        if f is None: fails.append("no vulcanoid-range orbit fits")
        elif f["rms"] >= an.FIT_RMS or f["maxres"] > an.FIT_MAX:
            fails.append(f"vulcanoid-range orbit fit poor (rms {f['rms']:.2f} px, max {f['maxres']:.1f} px)")
        if np.hypot(*mot) < 0.15: fails.append("stationary in the Sun-fixed frame (warm pixel / artefact)")
        nk = nearest_known(pk, rows, kn, ctx)
        if nk and nk["dist_px"] < 10: fails.append(f"within {nk['dist_px']:.1f} px of known {nk['kind']} {nk['name']}")
        gh = planet_ghost(pk, rows, kn, ctx)
        span = float(np.hypot(*(pk.P[rows, 0].max(0) - pk.P[rows, 0].min(0))))
        g = gh.get("column")
        if g and g[1] < 3 and g[2] < 4:
            fails.append(f"on the CCD column of {g[0]} ({g[3]:+.0f} px away along it; column offset "
                         f"{g[1]:.1f} px, scatter {g[2]:.1f} px): readout smear")
        g = gh.get("mirror")
        if g and g[1] < 25 and g[2] < 8:
            fails.append(f"ghost of {g[0]}: {g[1]:.0f} px from its reflection through the image centre, "
                         f"scatter {g[2]:.1f} px")
        notes = []
        g = gh.get("direct")
        if g and g[2] < 5 and span > 10 and g[1] < 400:
            notes.append(f"keeps a fixed offset from {g[0]} ({g[1]:.0f} px, scatter {g[2]:.1f} px) while moving "
                         f"{span:.0f} px: likely a {g[0]} artefact")
        if f is not None and f["elements"][2] > 40:
            notes.append(f"vulcanoid-range fit is highly inclined (i = {f['elements'][2]:.0f} deg)")
        if ff is not None and ff["elements"][0] > link.A_RNG[1] and (f is None or ff["rms"] < f["rms"] - 0.1):
            notes.append(f"a distant orbit fits better (a = {ff['elements'][0]:.2f} AU, rms {ff['rms']:.2f} px)")
        if ff is not None and ff["elements"][0] * (1 - ff["elements"][1]) < 0.06:
            notes.append("free fit has a sungrazer-like perihelion (q < 0.06 AU)")
        if not r2.get("confirmed"):
            msg = f"not confirmed: reappears in {r2.get('n_pass', 0)} other passes"
            if r2.get("n_pass_loo") is not None:
                msg += f", {r2['n_pass_loo']} of them predicted within {an.LOO_PX} px by orbits fitted without them"
            fails.append(msg + f" (need {an.N_CONFIRM})")
        rec = dict(
            id=t["id"], spacecraft=sc, chunks=sorted({str(c) for c in pk.df.chunk.values[rows]}),
            t_first=Time(t["t_first"], format="jd").isot[:16], t_last=Time(t["t_last"], format="jd").isot[:16],
            n_win=t["n_win"], n_ind=t["n_ind"], snr_sum=float(t["snr_sum"]), snr_max=float(t["snr_max"]),
            x=float(pos[0]), y=float(pos[1]), motion_px_per_frame=[float(m) for m in mot],
            motion_toward_sun=float(mot @ to_sun), star_drift_offset=float(np.hypot(*(mot - link.sid_at(sc, pk.t0[rows].mean())))),
            fit=None if f is None else dict(rms=f["rms"], maxres=f["maxres"], a=f["elements"][0], e=f["elements"][1],
                                            i=f["elements"][2]),
            free_fit=None if ff is None else dict(rms=ff["rms"], maxres=ff["maxres"], a=ff["elements"][0],
                                                  e=ff["elements"][1], q=ff["elements"][0] * (1 - ff["elements"][1]),
                                                  i=ff["elements"][2]),
            stage1=an.stage1_ok(t, nthr), n_pass=r2.get("n_pass", 0), n_pass_loo=r2.get("n_pass_loo"),
            loo_offsets_px=r2.get("loo"), confirmed=bool(r2.get("confirmed", False)),
            other_pass_chains=(r2.get("final") or {}).get("kept", []),
            planet_ghost={k: dict(planet=v[0], offset_px=v[1], scatter_px=v[2]) for k, v in gh.items()},  # column: offset in x
            nearest_known=nk, fails=fails, notes=notes)
        out.append(rec)
        byid = {x["id"]: x for x in s1}
        groups = [(f"{mode}_c{t['id']}", rows)] + [(f"{mode}_c{t['id']}_pass{b}", np.asarray(byid[b]["rows"]))
                                                   for b in rec["other_pass_chains"]]
        for name, rr in groups:
            for r in rr:
                ch = str(pk.df.chunk.values[r]); d = pk.df.iloc[r]
                req.setdefault(ch, {}).setdefault(name, []).append(dict(
                    tref0=float(d.tref0), x=float(d.x), y=float(d.y), snr=float(d.snr), ox=[float(d[f"ox{s}"]) for s in range(3)],
                    oy=[float(d[f"oy{s}"]) for s in range(3)], cells=[int(d[f"cell{s}"]) for s in range(3)]))
        print(json.dumps(rec, default=float), flush=True)
    json.dump(out, open(A / f"{mode}_vet.json", "w"), indent=1, default=float)
    for ch, d in req.items():
        json.dump([dict(name=k, peaks=v) for k, v in d.items()], open(A / f"{mode}_cutreq_{ch}.json", "w"))


if __name__ == "__main__":
    mode = sys.argv[1]
    chunks = sys.argv[2].split(",") if len(sys.argv) > 2 else ["A", "B", "C"]
    nbest = int(sys.argv[3]) if len(sys.argv) > 3 else 5
    main(mode, chunks, nbest)
