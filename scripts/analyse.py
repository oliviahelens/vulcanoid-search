#!/usr/bin/env python3
"""Season analysis of stored per-window peaks (all chunks): vetoes, single-pass tracklets, orbit fits, multi-pass
confirmation, fake matching.

  analyse.py stage1 MODE [CHUNKS]     tracklets + orbit fits  -> results/analysis/<MODE>_stage1.pkl
  analyse.py stage2 MODE [CHUNKS]     cross-pass links        -> results/analysis/<MODE>_stage2.pkl
  analyse.py truth SET [CHUNKS]       fake truth per window   -> results/analysis/truth_fakes<SET>.pkl

MODE = real | shuffleN | fakesN. CHUNKS default "A,B,C". Criteria are module constants (fixed before real-mode
tracklets are looked at; see NOTES.md).
"""
import os, sys, time, pickle, json
from multiprocessing import Pool
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from vulcan import link, fastorb, REPO, ANALYSIS

SNR_MIN = 5.0         # peaks used for linking (= storage threshold)
NIND_STAGE1 = 3       # single-pass detection: >= 3 mutually non-overlapping half-day windows
NIND_CONFIRM = 2      # a reappearance in another pass: chain with >= 2 independent windows
FIT_RMS = 0.6         # px: orbit fit acceptance (visible pilot fakes: 0.23-0.47)
FIT_MAX = TRIM = link.TRIM_PX
COARSE_PX = 150.0     # anchor admissible-state cloud must come this close to every peak of the other chain
PASS_GAP = 3.0        # days: chains whose times are this far apart are in different passes
N_CONFIRM = 3         # passes, other than the anchor's, needed to confirm a candidate
LOO_PX = 2.0         # leave-one-pass-out: max median offset (px) of a pass predicted by the orbit fitted without it
                     # (visible fakes1, chunks A–C: 193 passes, median 0.62, max 1.15 px; see NOTES)

OUT = ANALYSIS; OUT.mkdir(parents=True, exist_ok=True)      # per season: results/analysis[/y2010] (VULCAN_SEASON)


def context(chunks):
    return link.Ctx(chunks), link.Known(chunks)


def load_fakes(setno):
    import csv
    rows = [r for r in csv.DictReader(open(REPO / "fakes" / "fakes.csv")) if int(r["set"]) == setno]
    f = {k: np.array([float(r[k]) for r in rows]) for k in ("a", "e", "i", "om", "w", "ma", "epoch", "D")}
    f["id"] = np.array([int(r["id"]) for r in rows]); f["hidden"] = np.array([int(r["hidden"]) for r in rows])
    return f


def truth(setno, chunks):
    """Fake positions at every window's three sub-window times (all fakes of the set), for matching and pass counts."""
    ctx, _ = context(chunks)
    pk = link.Peaks(chunks, f"fakes{setno}")
    win = pk.win[pk.win.status == "ok"].sort_values(["sc", "tref0"])
    fk = load_fakes(setno)
    n = len(fk["a"])
    PX, PY = [], []
    for sc in ctx.scs:                     # sorted like win
        w = win[win.sc == sc]
        T = (w.tref0.values[:, None] + np.arange(3)[None] * link.SUB * link.DT).ravel()
        rel, _ = fastorb.apparent(fk["a"], fk["e"], fk["i"], fk["om"], fk["w"], fk["ma"], fk["epoch"], T,
                                  ctx.obs[sc][0](T))
        px, py = ctx.pt[sc].to_pixels(rel, T)
        PX.append(px.reshape(n, -1, 3)); PY.append(py.reshape(n, -1, 3))
    out = dict(win_t0=win.tref0.values, win_sc=win.sc.values.astype(str), px=np.concatenate(PX, 1),
               py=np.concatenate(PY, 1), fk=fk)
    pickle.dump(out, open(OUT / f"truth_fakes{setno}.pkl", "wb"))
    return out


def match_fake(pk, rows, tr):
    """Fake id (index in the set) whose truth is within 2 px of >= 80% of the peaks (all 3 sub-positions), else -1."""
    wsc = tr.get("win_sc", np.full(len(tr["win_t0"]), "A"))
    cols = np.flatnonzero(wsc == pk.sc[rows[0]])           # the chain's spacecraft's windows
    widx = cols[np.abs(tr["win_t0"][cols][None, :] - pk.t0[rows][:, None]).argmin(axis=1)]
    good = np.abs(tr["win_t0"][widx] - pk.t0[rows]) < 1e-3
    d = np.hypot(tr["px"][:, widx] - pk.P[rows][None, :, :, 0], tr["py"][:, widx] - pk.P[rows][None, :, :, 1]).max(axis=2)
    hit = (d < 2.0) & good[None]
    frac = hit.mean(axis=1)
    j = int(frac.argmax())
    return j if frac[j] >= 0.8 else -1


NPROC = int(os.environ.get("VULCAN_NPROC", 3))
_CTX = None


def _fit1(rows):
    pk, ctx = _CTX
    f = link.fit_orbit(pk, rows, ctx)
    if f is not None:
        f.pop("cov", None)
    return f


def _fit2(args):
    pk, ctx = _CTX
    rowsA, rowsB = args
    f = link.fit_orbit(pk, rowsA, ctx, extra_rows=rowsB, trim=True)
    if f is None:
        return False, None, None
    ok = f["rms"] < FIT_RMS and f["maxres"] <= FIT_MAX and link.n_independent(pk.t0[f["extra_rows"]]) >= NIND_CONFIRM
    return bool(ok), f["rms"], f["state"]


def chain_ok(fit, chains):
    """Every linked chain keeps >= NIND_CONFIRM independent windows among the peaks the fit kept."""
    kept = set(fit["extra_rows"].tolist())
    return all(link.n_independent(pk_t0_of([r for r in c if r in kept])) >= NIND_CONFIRM for c in chains)


def pk_t0_of(rows):
    return _CTX[0].t0[np.asarray(rows, int)] if len(rows) else np.zeros(0)


def joint_fit(rowsA, chains, x0):
    """One orbit through the anchor and all chains (list of row arrays); None unless it meets the fit criteria.
    x0: starting states (the pairwise solutions; the joint problem has local minima, see NOTES)."""
    pk, ctx = _CTX
    f = link.fit_orbit(pk, rowsA, ctx, extra_rows=np.concatenate(chains), trim=True, x0=x0)
    if f is None or not (f["rms"] < FIT_RMS and f["maxres"] <= FIT_MAX and chain_ok(f, chains)):
        return None
    return f


def region_runs(fit, tgrid):
    """Passes of a fitted orbit: each spacecraft's in-region intervals on tgrid, split where the orbit is out of that
    region for > PASS_GAP d. Returns [(sc, lo, hi)]."""
    pk, ctx = _CTX
    out = []
    for sc in ctx.scs:
        px, py = link.predict(fit["state"][None], fit["epoch"], tgrid, ctx, sc)
        y0, y1, x0, x1 = link.REGIONS[sc]
        t = tgrid[(px[0] >= x0) & (px[0] < x1) & (py[0] >= y0) & (py[0] < y1)]
        out += [(sc, lo, hi) for lo, hi in link.runs(t, PASS_GAP)]
    return out


def run_of(runs, t, sc):
    """Index of the pass (of spacecraft sc) containing time t (or the nearest one)."""
    cand = [k for k, r in enumerate(runs) if r[0] == sc]
    if not cand:
        return -1
    d = [0.0 if runs[k][1] - 0.5 <= t <= runs[k][2] + 0.5 else min(abs(t - runs[k][1]), abs(t - runs[k][2]))
         for k in cand]
    return cand[int(np.argmin(d))]


def _final(args):
    """Joint orbit through the anchor and its pairwise-accepted chains (all at once; if that fails, greedily in order
    of pairwise rms), then passes counted geometrically from that orbit: chains in the anchor's own pass do not
    count."""
    rowsA, tA, bs, tgrid = args            # bs: list of (id, rows, tB, pairwise state), best pairwise rms first
    pk = _CTX[0]
    f = joint_fit(rowsA, [b[1] for b in bs], [b[3] for b in bs])
    kept = list(bs)
    if f is None:
        kept, f = [], None
        for b in bs:
            g = joint_fit(rowsA, [k[1] for k in kept] + [b[1]], [b[3]] + ([f["state"]] if f is not None else []))
            if g is not None:
                kept.append(b); f = g
    if f is None:
        return dict(n_pass=0, kept=[], fit=None)
    runs = region_runs(f, tgrid)
    rA = run_of(runs, tA, pk.sc[rowsA[0]])
    rs = {run_of(runs, b[2], pk.sc[b[1][0]]) for b in kept} - {rA, -1}
    n_pass = link.count_disjoint([runs[k][1:] for k in rs], exclude=runs[rA][1:] if rA >= 0 else None)
    fit = {k: f[k] for k in ("state", "epoch", "rms", "maxres", "elements", "chi2", "dof")}
    groups = {}
    for b in kept:
        groups.setdefault(run_of(runs, b[2], pk.sc[b[1][0]]), []).append(b[0])
    return dict(n_pass=n_pass, kept=[b[0] for b in kept], fit=fit, runs=runs, groups=groups, rA=rA,
                kept_rows=np.r_[f["rows"], f["extra_rows"]].astype(int))


def _loo(args):
    """Leave one pass out: for every counted pass k, fit the anchor plus the chains of all other passes (not k) and
    predict pass k's peaks (only those the joint fit kept). Returns {k: (median, max) per-peak offset in px, or inf}."""
    rowsA, groups, kept_rows, x0 = args          # groups: {run index: [rows of each chain]}
    pk, ctx = _CTX
    keep = set(np.asarray(kept_rows).tolist())
    out = {}
    for k, chs in groups.items():
        rest = [np.asarray(c, int) for kk, cs in groups.items() if kk != k for c in cs]
        f = link.fit_orbit(pk, rowsA, ctx, extra_rows=np.concatenate(rest) if rest else (), trim=True, x0=x0)
        rows = np.array([r for c in chs for r in c if r in keep], int)
        if f is None or not len(rows):
            out[k] = (np.inf, np.inf); continue
        t, x, y = pk.obs(rows)
        px, py = link.predict(f["state"][None], f["epoch"], t, ctx, pk.obs_sc(rows))
        d = np.hypot(px[0] - x, py[0] - y).reshape(-1, 3).max(axis=1)
        out[k] = (float(np.median(d)), float(d.max()))
    return out


def loo_confirm(res, trk, pool):
    """Apply the leave-one-pass-out test to every record with >= N_CONFIRM geometric passes; confirmed then needs
    >= N_CONFIRM mutually disjoint passes (other than the anchor's) whose median offset is <= LOO_PX."""
    byid = {t["id"]: t for t in trk}
    todo = [r for r in res if r.get("final") and r["final"]["n_pass"] >= N_CONFIRM]
    args = []
    for r in todo:
        fin = r["final"]
        groups = {k: [byid[i]["rows"] for i in ids] for k, ids in fin["groups"].items() if k not in (fin["rA"], -1)}
        args.append((byid[r["A"]]["rows"], groups, fin["kept_rows"], fin["fit"]["state"]))
    for r, o in zip(todo, pool.imap(_loo, args)):
        fin = r["final"]; runs = fin["runs"]
        r["loo"] = o
        if LOO_PX is None:          # calibration run: record the offsets only
            continue
        ok = [k for k, (med, mx) in o.items() if med <= LOO_PX]
        r["n_pass_loo"] = link.count_disjoint([runs[k][1:] for k in ok], exclude=runs[fin["rA"]][1:] if fin["rA"] >= 0 else None)
        r["confirmed"] = r["n_pass_loo"] >= N_CONFIRM
    return res


def stage1_ok(t, nind):
    """Stage-1 detection: >= nind independent windows plus at least one overlapping window between them (an object
    seen in two independent windows is also seen in the window that shares half of each one's frames; visible fakes
    always have >= 2 such), not moving with the stars, good orbit fit."""
    f = t.get("fit")
    return (t["n_ind"] >= nind and t["n_win"] >= t["n_ind"] + 1 and not t.get("sidereal", False) and f is not None
            and f["rms"] < FIT_RMS and f["maxres"] <= FIT_MAX)


def stage1(mode, chunks):
    t0 = time.time()
    ctx, kn = context(chunks)
    pk = link.Peaks(chunks, mode)
    link.veto_known(pk, kn, ctx)
    keep = ~pk.sidereal & ~pk.known & (pk.snr >= SNR_MIN)
    I, J, SC = link.link_edges(pk, keep)
    trk = link.tracklets(pk, I, J, SC)
    tr = pickle.load(open(OUT / f"truth_{mode}.pkl", "rb")) if mode.startswith("fakes") else None
    for k, t in enumerate(trk):
        t["id"] = k
        t["fake"] = match_fake(pk, t["rows"], tr) if tr is not None else -1
        t["fit"] = None
        t["motion"] = link.chain_motion(pk, t["rows"])
        t["sidereal"] = link.sidereal_chain(pk, t["rows"])
    todo = [t for t in trk if t["n_ind"] >= NIND_STAGE1 and not t["sidereal"]]
    global _CTX
    _CTX = (pk, ctx)
    with Pool(NPROC) as pool:
        for t, f in zip(todo, pool.imap(_fit1, [t["rows"] for t in todo], chunksize=4)):
            t["fit"] = f
    s1 = [t for t in trk if t["n_ind"] >= NIND_STAGE1]
    good = [t for t in s1 if stage1_ok(t, NIND_STAGE1)]
    print(f"{mode}: peaks {len(pk.df)}, kept {keep.sum()} (sidereal {pk.sidereal.sum()}, known {pk.known.sum()}), "
          f"chains {len(trk)}, n_ind>=2 {sum(t['n_ind'] >= 2 for t in trk)}, stage1 {len(s1)}, good orbit {len(good)}"
          f"  [{time.time() - t0:.0f} s]", flush=True)
    meta = dict(mode=mode, chunks=chunks, n_peaks=len(pk.df), sidereal=pk.sidereal, known=pk.known,
                known_name=pk.known_name, keep=keep)
    pickle.dump(dict(meta=meta, tracklets=trk), open(OUT / f"{mode}_stage1.pkl", "wb"))


def stage2(mode, chunks):
    """For each good stage-1 tracklet (anchor): other-pass chains (n_ind >= NIND_CONFIRM) near its admissible
    cloud are tested by a pairwise joint orbit fit (anchor + that chain). The accepted chains must then fit one orbit
    together with the anchor, and they must lie in >= N_CONFIRM passes other than the anchor's, where passes are the
    separate in-region intervals of that orbit.
    In fakes modes only chains matched to the same fake are tested (real and shuffle modes test all pairs with the
    same criteria)."""
    t0 = time.time()
    ctx, kn = context(chunks)
    pk = link.Peaks(chunks, mode)
    d = pickle.load(open(OUT / f"{mode}_stage1.pkl", "rb"))
    trk = d["tracklets"]
    anchors = [t for t in trk if stage1_ok(t, NIND_STAGE1)]
    others = [t for t in trk if t["n_ind"] >= NIND_CONFIRM and not t["sidereal"]]
    fakes = mode.startswith("fakes")
    if fakes:      # strongest anchor of each fake first; a fake needs only one confirmed anchor
        anchors = sorted([a for a in anchors if a["fake"] >= 0], key=lambda a: (a["fake"], -a["n_ind"]))
    part = os.environ.get("VULCAN_PART")          # "i/n": this machine takes anchors i, i+n, ... (real/shuffle);
    if part:                                      # fakes: the anchors of fakes with id % n == i (fakes are independent)
        ip, npart = map(int, part.split("/"))
        costf = OUT / f"{mode}_s2cost.json"       # real/shuffle: {anchor id: pair count} balances the parts
        if fakes:
            anchors = [a for a in anchors if a["fake"] % npart == ip]
        elif costf.exists():                       # longest first into the least-loaded part (deterministic)
            cost = {int(k): v for k, v in json.load(open(costf)).items()}
            load, mine = np.zeros(npart), []
            for a in sorted(anchors, key=lambda a: (-cost.get(a["id"], 0), a["id"])):
                k = int(np.argmin(load)); load[k] += cost.get(a["id"], 0)
                if k == ip:
                    mine.append(a)
            anchors = sorted(mine, key=lambda a: cost.get(a["id"], 0))
        else:
            anchors = anchors[ip::npart]
        if os.environ.get("VULCAN_ORDER") == "desc":   # helper run: take the same part from its costly end; the
            anchors = anchors[::-1]                     # finished records it caches let the part's own run skip them
        only = os.environ.get("VULCAN_ONLY")            # helper run: just these anchor ids of the part
        if only:
            keep = {int(x) for x in only.split(",")}
            anchors = [a for a in anchors if a["id"] in keep]
        print(f"{mode}: part {ip}/{npart}, {len(anchors)} anchors", flush=True)
    global _CTX
    _CTX = (pk, ctx)
    res, confirmed_fakes = [], set()
    tgrid = np.arange(pk.t0.min() - 1.0, pk.t0.max() + 1.5, 0.25)
    # Real/shuffle runs are resumable: per anchor, the candidate list, every pairwise fit and the finished record are
    # cached in OUT/s2cache (results identical to an uninterrupted run). VULCAN_DEADLINE_S: stop cleanly after that
    # many seconds (exit code 3); rerun the same command to continue.
    deadline = float(os.environ.get("VULCAN_DEADLINE_S", "inf"))
    cdir = OUT / "s2cache"; cdir.mkdir(exist_ok=True)
    trk_by_id = {t["id"]: t for t in trk}
    pool = Pool(NPROC)

    def save(cf, c):
        tmp = cf.with_suffix(".tmp"); pickle.dump(c, open(tmp, "wb")); tmp.replace(cf)

    def stop_if_late(cf=None, c=None):
        if time.time() - t0 > deadline:
            if cf is not None:
                save(cf, c)
            pool.terminate()
            print(f"{mode}: deadline reached after {time.time() - t0:.0f} s; rerun to resume", flush=True)
            sys.exit(3)

    for A in anchors:
        if fakes and A["fake"] in confirmed_fakes:
            continue
        stop_if_late()
        cf = cdir / f"{mode}_A{A['id']}.pkl"
        c = pickle.load(open(cf, "rb")) if (not fakes and cf.exists()) else {}
        if "rec" in c:
            res.append(c["rec"]); continue
        tA = 0.5 * (A["t_first"] + A["t_last"])
        if "cand" not in c:
            cl = []
            for B in others:
                if B["id"] == A["id"]:
                    continue
                if fakes and B["fake"] != A["fake"]:
                    continue
                tB = 0.5 * (B["t_first"] + B["t_last"])
                if abs(tB - tA) < PASS_GAP:
                    continue
                dc = link.cloud_distance(A["fit"], pk, B["rows"], ctx)
                if dc <= COARSE_PX:
                    cl.append((B["id"], tB, dc))
            c = dict(cand=cl, fits={})
            if not fakes:
                save(cf, c)
        cand = [(trk_by_id[i], tB, dc) for i, tB, dc in c["cand"]]
        todo = [B for B, _, _ in cand if B["id"] not in c["fits"]]
        for k0 in range(0, len(todo), 240):
            blk = todo[k0:k0 + 240]
            for B, o in zip(blk, pool.map(_fit2, [(A["rows"], B["rows"]) for B in blk])):
                c["fits"][B["id"]] = o
            if not fakes:
                if k0 // 240 % 5 == 4:          # checkpoint every 1,200 fits
                    save(cf, c)
                stop_if_late(cf, c)
        out = [c["fits"][B["id"]] for B, _, _ in cand]
        links = [dict(B=B["id"], tB=tB, coarse=dc, ok=ok, rms=rms, state=st) for (B, tB, dc), (ok, rms, st) in zip(cand, out)]
        tl = sorted(l["tB"] for l in links if l["ok"])
        gap_passes = 1 + int((np.diff(tl) > PASS_GAP).sum()) if tl else 0     # upper bound on geometric passes
        r = dict(A=A["id"], fake=A["fake"], links=links, n_pass_gap=gap_passes, n_pass=0, confirmed=False)
        if gap_passes >= N_CONFIRM:
            byid = {B["id"]: B for B, _, _ in cand}
            bs = sorted([l for l in links if l["ok"]], key=lambda l: l["rms"])
            fin = pool.apply(_final, ((A["rows"], tA, [(l["B"], byid[l["B"]]["rows"], l["tB"], l["state"]) for l in bs], tgrid),))
            r.update(final=fin, n_pass=fin["n_pass"], confirmed=fin["n_pass"] >= N_CONFIRM)
        res.append(r)
        if not fakes:
            c["rec"] = r; save(cf, c)
        if r["confirmed"]:
            confirmed_fakes.add(A["fake"])
    loo_confirm(res, trk, pool)
    pool.close()
    print(f"{mode}: anchors {len(anchors)}, tested pairs {sum(len(r['links']) for r in res)}, "
          f"accepted {sum(l['ok'] for r in res for l in r['links'])}, confirmed {sum(r['confirmed'] for r in res)}"
          f"  [{time.time() - t0:.0f} s]", flush=True)
    name = f"{mode}_stage2_part{ip}of{npart}.pkl" if part else f"{mode}_stage2.pkl"
    pickle.dump(res, open(OUT / name, "wb"))


def merge2(mode, npart):
    """Join the stage-2 parts written with VULCAN_PART=i/n into <mode>_stage2.pkl (anchors are independent)."""
    res = []
    for ip in range(int(npart)):
        res += pickle.load(open(OUT / f"{mode}_stage2_part{ip}of{npart}.pkl", "rb"))
    res.sort(key=lambda r: r["A"])
    print(f"{mode}: merged {npart} parts, {len(res)} anchors, confirmed {sum(r['confirmed'] for r in res)}")
    pickle.dump(res, open(OUT / f"{mode}_stage2.pkl", "wb"))


if __name__ == "__main__":
    cmd, arg = sys.argv[1], sys.argv[2]
    chunks = sys.argv[3].split(",") if len(sys.argv) > 3 else ["A", "B", "C"]
    if cmd == "merge2":                 # analyse.py merge2 MODE NPARTS
        merge2(arg, sys.argv[3])
    else:
        {"stage1": stage1, "stage2": stage2}.get(cmd, lambda a, c: truth(int(a), c))(arg, chunks)
