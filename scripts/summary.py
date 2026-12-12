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
from vulcan import REPO, ANALYSIS, SEASONS, SEASON_ID
import analyse as an

A = ANALYSIS                                   # per season (VULCAN_SEASON)
FIG = REPO / "results" / "figures" / ("" if SEASON_ID == "2009" else f"y{SEASON_ID}"); FIG.mkdir(parents=True, exist_ok=True)
FA_MAX = SEASONS[SEASON_ID]["fa_max"]          # stage-1 false alarms allowed per shuffled season at the threshold
DBINS = np.array([0.5, 1, 2, 3, 4, 5, 6, 8, 10, 14, 20.0])


K_MAX = 30.0


def fit_eff(D, y, x0=None):
    """Maximum-likelihood fit of eps(D) = eps_max / (1 + (D/D50)^-k) to per-fake outcomes y (0/1).
    Returns (eps_max, D50, k, D90 or nan, eps at 5.7 km), and the raw parameters for warm starts."""
    from scipy.optimize import minimize
    D = np.asarray(D, float); y = np.asarray(y, float)

    def unpack(p):      # steepness capped at K_MAX: with few fakes near threshold the MLE otherwise runs to a step
        return 1 / (1 + np.exp(-p[0])), np.exp(p[1]), K_MAX / (1 + np.exp(-p[2]))

    def nll(p):
        em, d50, k = unpack(p)
        e = np.clip(em / (1 + (D / d50) ** (-k)), 1e-9, 1 - 1e-9)
        return -np.sum(y * np.log(e) + (1 - y) * np.log(1 - e))
    starts = [x0] if x0 is not None else [[a, np.log(d), k] for a in (1.0, 3.0) for d in (2, 4, 7)
                                                for k in (-2.6, -1.4, 0.0)]
    r = min((minimize(nll, s0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=4000)) for s0 in starts),
            key=lambda r: r.fun)
    em, d50, k = unpack(r.x)
    d90 = d50 * (em / 0.9 - 1) ** (-1 / k) if em > 0.9 else np.nan
    return dict(eps_max=em, D50=d50, k=k, D90=d90, eps_5p7=em / (1 + (5.7 / d50) ** (-k))), r.x


def fit_with_errors(D, y, nboot=1000, seed=1):
    best, x = fit_eff(D, y)
    rng = np.random.default_rng(seed); D = np.asarray(D); y = np.asarray(y)
    boot = {k: [] for k in best}
    for _ in range(nboot):
        i = rng.integers(0, len(D), len(D))
        b, _ = fit_eff(D[i], y[i], x0=x)
        for k in b:
            boot[k].append(b[k])
    out = {}
    for k in best:
        v = np.array(boot[k]); v = v[np.isfinite(v)]
        lo, hi = (np.percentile(v, [16, 84]) if len(v) else (np.nan, np.nan))
        out[k] = dict(best=float(best[k]), lo=float(lo), hi=float(hi), finite_frac=float(len(v) / nboot))
    return out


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
            if np.mean([fa[k][n] for k in fa if k != 1] or [fa[k][n] for k in fa]) <= FA_MAX:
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
        # ---- size limit (definition fixed in NOTES before scoring): fit to the hidden fakes
        lim = {}
        for name, m in (("all_a", H == 1), ("a_ge_0.10", (H == 1) & (a >= 0.10))):
            for lev, y in (("confirmed", conf), ("stage1", det)):
                lim[f"{lev}_{name}"] = fit_with_errors(D[m], y[m].astype(float))
        summ["limit"] = lim
        for kk, v in lim.items():
            print(f"{kk:>22}: " + "  ".join(f"{q} {v[q]['best']:.2f} [{v[q]['lo']:.2f}, {v[q]['hi']:.2f}]" for q in v))
        fig, ax = plt.subplots(1, 2, figsize=(10, 4))
        for h, ls in ((1, "-"), (0, ":")):
            ms = [((D >= lo) & (D < hi) & (H == h)) for lo, hi in zip(DBINS[:-1], DBINS[1:])]
            xc = np.sqrt(DBINS[:-1] * DBINS[1:])
            lab = "hidden" if h else "visible"
            ax[0].plot(xc, [det[m].mean() if m.any() else np.nan for m in ms], "o" + ls, color="C0", label=f"stage 1 ({lab})")
            ax[0].plot(xc, [conf[m].mean() if m.any() else np.nan for m in ms], "s" + ls, color="C3", label=f"confirmed ({lab})")
        dd = np.geomspace(0.5, 20, 200)
        for key, col in (("confirmed_all_a", "C3"), ("stage1_all_a", "C0")):
            f = {q: lim[key][q]["best"] for q in ("eps_max", "D50", "k")}
            ax[0].plot(dd, f["eps_max"] / (1 + (dd / f["D50"]) ** (-f["k"])), "-", color=col, lw=0.8, alpha=0.6)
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
        # per-fake outcomes, for combining seasons (scripts/combine.py)
        json.dump(rows, open(A / "fake_outcomes.json", "w"))
    json.dump(summ, open(A / "summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
