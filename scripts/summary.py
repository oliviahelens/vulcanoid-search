#!/usr/bin/env python3
"""Summarise the second stage: false alarms in shuffles, the stage-1 threshold (pre-registered rule), detection
efficiency vs diameter (hidden and visible fakes separately), and the real-mode stage-1 list.

  summary.py [CHUNKS]      -> results/analysis/summary.json, results/figures/efficiency.png (prints tables)
"""
import sys, json, pickle
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent)); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from vulcan import REPO
import analyse as an

A = REPO / "results" / "analysis"
FIG = REPO / "results" / "figures"; FIG.mkdir(parents=True, exist_ok=True)
DBINS = np.array([0.5, 1, 2, 3, 4, 5, 6, 8, 10, 14, 20.0])


def good(t, nind):
    return an.stage1_ok(t, nind)


def load(mode):
    p1, p2 = A / f"{mode}_stage1.pkl", A / f"{mode}_stage2.pkl"
    s1 = pickle.load(open(p1, "rb"))["tracklets"] if p1.exists() else None
    s2 = pickle.load(open(p2, "rb")) if p2.exists() else None
    return s1, s2


def passes_true(tr, chunk_t):
    """Number of passes of every fake: apparitions in a spacecraft's stacking region during its windows, split
    where it is out of the region for > PASS_GAP d; passes of different spacecraft that overlap in time count once
    (as in analyse.stage2)."""
    wsc = tr.get("win_sc", np.full(len(tr["win_t0"]), "A"))
    px, py = tr["px"][:, :, 0], tr["py"][:, :, 0]
    ins = np.zeros(px.shape, bool)
    for sc in np.unique(wsc):
        y0, y1, x0, x1 = an.link.REGIONS[sc]
        m = wsc == sc
        ins[:, m] = (px[:, m] >= x0) & (px[:, m] < x1) & (py[:, m] >= y0) & (py[:, m] < y1)
    out = []
    for j in range(len(px)):
        iv = []
        for sc in np.unique(wsc):
            m = (wsc == sc) & ins[j]
            iv += an.link.runs(tr["win_t0"][m], an.PASS_GAP)
        out.append(an.link.count_disjoint(iv))
    return np.array(out)


def main():
    summ = {}
    # ---- false alarms
    fa = {}
    for k in (1, 2, 3):          # shuffle1 was used to design the criteria; the false-alarm rate uses 2 and 3
        s1, s2 = load(f"shuffle{k}")
        if s1 is None:
            continue
        fa[k] = {n: sum(good(t, n) for t in s1) for n in (3, 4, 5)}
        conf = {r["A"] for r in (s2 or []) if r["confirmed"]}
        fa[k]["confirmed"] = len(conf)
        fa[k]["chains_nind2"] = sum(t["n_ind"] >= 2 for t in s1)
    summ["false_alarms"] = fa
    print("false alarms per season (stage 1 by n_ind threshold; stage 2 confirmed):", fa)
    nthr = 3
    if fa:
        for n in (3, 4, 5):
            nthr = n
            if np.mean([fa[k][n] for k in fa if k != 1] or [fa[k][n] for k in fa]) <= 1:
                break
    summ["nind_threshold"] = nthr
    print("stage-1 threshold n_ind >=", nthr)
    # ---- efficiency
    rows = []
    for k in (1, 2, 3):
        s1, s2 = load(f"fakes{k}")
        tp = A / f"truth_fakes{k}.pkl"
        if s1 is None or not tp.exists():
            continue
        tr = pickle.load(open(tp, "rb")); fk = tr["fk"]
        npass = passes_true(tr, None)
        det = {t["fake"] for t in s1 if t["fake"] >= 0 and good(t, nthr)}
        byid = {t["id"]: t for t in s1}
        conf = {r["fake"] for r in (s2 or []) if r["confirmed"] and good(byid[r["A"]], nthr)}
        for j in range(len(fk["D"])):
            rows.append(dict(set=k, j=j, D=float(fk["D"][j]), a=float(fk["a"][j]), hidden=int(fk["hidden"][j]),
                             npass=int(npass[j]), det=j in det, conf=j in conf))
    if rows:
        D = np.array([r["D"] for r in rows]); H = np.array([r["hidden"] for r in rows])
        det = np.array([r["det"] for r in rows]); conf = np.array([r["conf"] for r in rows])
        npass = np.array([r["npass"] for r in rows]); a = np.array([r["a"] for r in rows])
        tab = []
        for lo, hi in zip(DBINS[:-1], DBINS[1:]):
            for h in (1, 0):
                m = (D >= lo) & (D < hi) & (H == h)
                if m.any():
                    tab.append(dict(Dlo=lo, Dhi=hi, hidden=h, n=int(m.sum()), stage1=float(det[m].mean()),
                                    confirmed=float(conf[m].mean()), npass_ge4=float((npass[m] >= 4).mean()),
                                    npass_ge1=float((npass[m] >= 1).mean())))
        summ["efficiency"] = tab
        print(f"{'D (km)':>10} {'hid':>3} {'n':>4} {'in field':>8} {'>=4 pass':>8} {'stage1':>7} {'confirmed':>9}")
        for r in tab:
            print(f"{r['Dlo']:4.1f}-{r['Dhi']:<5.1f} {r['hidden']:3d} {r['n']:4d} {r['npass_ge1']:8.2f} {r['npass_ge4']:8.2f} "
                  f"{r['stage1']:7.2f} {r['confirmed']:9.2f}")
        # by semimajor axis, D > 6 km, hidden
        tabA = []
        for lo, hi in ((0.07, 0.10), (0.10, 0.13), (0.13, 0.16), (0.16, 0.19), (0.19, 0.21)):
            m = (a >= lo) & (a < hi) & (H == 1) & (D >= 6)
            if m.any():
                tabA.append(dict(alo=lo, ahi=hi, n=int(m.sum()), stage1=float(det[m].mean()), confirmed=float(conf[m].mean()),
                                 npass_ge4=float((npass[m] >= 4).mean())))
        summ["efficiency_vs_a_D_ge_6"] = tabA
        print("hidden fakes D >= 6 km by a:", tabA)
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        for h, ls in ((1, "-"), (0, ":")):
            ms = [((D >= lo) & (D < hi) & (H == h)) for lo, hi in zip(DBINS[:-1], DBINS[1:])]
            xc = np.sqrt(DBINS[:-1] * DBINS[1:])
            lab = "hidden" if h else "visible"
            ax[0].plot(xc, [det[m].mean() if m.any() else np.nan for m in ms], "o" + ls, color="C0", label=f"stage 1 ({lab})")
            ax[0].plot(xc, [conf[m].mean() if m.any() else np.nan for m in ms], "s" + ls, color="C3", label=f"confirmed ({lab})")
        ax[0].axvline(5.7, color="gray", lw=1); ax[0].text(5.8, 0.02, "Steffl+2013: 5.7 km", fontsize=8, color="gray")
        ax[0].set_xscale("log"); ax[0].set_xlabel("diameter (km), albedo 0.05"); ax[0].set_ylabel("fraction detected")
        ax[0].set_ylim(0, 1.02); ax[0].legend(fontsize=7); ax[0].set_title("Detection efficiency, season")
        for lo, hi, c in ((0.07, 0.12, "C2"), (0.12, 0.16, "C1"), (0.16, 0.211, "C4")):
            ms = [((D >= l2) & (D < h2) & (H == 1) & (a >= lo) & (a < hi)) for l2, h2 in zip(DBINS[:-1], DBINS[1:])]
            ax[1].plot(np.sqrt(DBINS[:-1] * DBINS[1:]), [det[m].mean() if m.sum() > 2 else np.nan for m in ms], "o-", color=c,
                       label=f"stage 1, a {lo:.2f}-{hi:.2f}")
            ax[1].plot(np.sqrt(DBINS[:-1] * DBINS[1:]), [conf[m].mean() if m.sum() > 2 else np.nan for m in ms], "s--", color=c,
                       label=f"confirmed, a {lo:.2f}-{hi:.2f}")
        ax[1].set_xscale("log"); ax[1].set_xlabel("diameter (km)"); ax[1].set_ylim(0, 1.02); ax[1].legend(fontsize=6)
        ax[1].set_title("Hidden fakes by semimajor axis")
        fig.tight_layout(); fig.savefig(FIG / "efficiency.png", dpi=130); plt.close(fig)
    json.dump(summ, open(A / "summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
