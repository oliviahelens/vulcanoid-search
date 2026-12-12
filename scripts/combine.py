#!/usr/bin/env python3
"""Combined detection efficiency and size limit over seasons (definition fixed in NOTES before year-2 scoring).

  combine.py SEASON [SEASON ...]     e.g. combine.py 2009 2010
      -> results/analysis/combined_<S1>_<S2>.json, results/figures/efficiency_combined_<S1>_<S2>.png

Each fake (fakes/fakes.csv: set, index j) is one fixed orbit and size, injected into every season. It counts as
found if it is found in any of the seasons (stage 1: a good stage-1 tracklet; confirmed: stage-2 confirmed, each
season with its own threshold and linking). The fit, D50, D90, eps(5.7 km) and bootstrap errors are those of
scripts/summary.py, on the hidden fakes. Inputs: results/analysis[/y<SEASON>]/fake_outcomes.json (summary.py)."""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent)); sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from vulcan import REPO
import summary as sm


def adir(season):
    return REPO / "results" / "analysis" / ("" if season == "2009" else f"y{season}")


def main(seasons):
    per = {}
    for s in seasons:
        per[s] = {(r["set"], r["j"]): r for r in json.load(open(adir(s) / "fake_outcomes.json"))}
    keys = sorted(set.intersection(*(set(p) for p in per.values())))
    first = per[seasons[0]]
    for s in seasons[1:]:                      # same fakes in every season
        for k in keys:
            assert abs(per[s][k]["D"] - first[k]["D"]) < 1e-9 and per[s][k]["hidden"] == first[k]["hidden"], k
    D = np.array([first[k]["D"] for k in keys]); a = np.array([first[k]["a"] for k in keys])
    H = np.array([first[k]["hidden"] for k in keys])
    det = {s: np.array([per[s][k]["det"] for k in keys]) for s in seasons}
    conf = {s: np.array([per[s][k]["conf"] for k in keys]) for s in seasons}
    det_any = np.any([det[s] for s in seasons], axis=0); conf_any = np.any([conf[s] for s in seasons], axis=0)
    out = dict(seasons=seasons, n_fakes=len(keys), n_hidden=int(H.sum()))
    tab = []
    for lo, hi in zip(sm.DBINS[:-1], sm.DBINS[1:]):
        m = (D >= lo) & (D < hi) & (H == 1)
        if m.any():
            row = dict(Dlo=float(lo), Dhi=float(hi), n=int(m.sum()), confirmed_any=int(conf_any[m].sum()),
                       stage1_any=int(det_any[m].sum()))
            for s in seasons:
                row[f"confirmed_{s}"] = int(conf[s][m].sum())
            tab.append(row)
    out["efficiency_hidden"] = tab
    print(f"{'D (km)':>10} {'n':>4} " + " ".join(f"{'conf ' + s:>10}" for s in seasons) + f" {'conf any':>9} {'stage1 any':>10}")
    for r in tab:
        print(f"{r['Dlo']:4.1f}-{r['Dhi']:<5.1f} {r['n']:4d} " + " ".join(f"{r['confirmed_' + s]:10d}" for s in seasons)
              + f" {r['confirmed_any']:9d} {r['stage1_any']:10d}")
    lim = {}
    for name, m in (("all_a", H == 1), ("a_ge_0.10", (H == 1) & (a >= 0.10))):
        for lev, y in (("confirmed", conf_any), ("stage1", det_any)):
            lim[f"{lev}_{name}"] = sm.fit_with_errors(D[m], y[m].astype(float))
    out["limit"] = lim
    for kk, v in lim.items():
        print(f"{kk:>22}: " + "  ".join(f"{q} {v[q]['best']:.2f} [{v[q]['lo']:.2f}, {v[q]['hi']:.2f}]" for q in v))
    tag = "_".join(seasons)
    json.dump(out, open(REPO / "results" / "analysis" / f"combined_{tag}.json", "w"), indent=1)
    fig, ax = plt.subplots(figsize=(6, 4))
    xc = np.sqrt(sm.DBINS[:-1] * sm.DBINS[1:])
    ms = [((D >= lo) & (D < hi) & (H == 1)) for lo, hi in zip(sm.DBINS[:-1], sm.DBINS[1:])]
    for s, c in zip(seasons, ("C0", "C2", "C4")):
        ax.plot(xc, [conf[s][m].mean() if m.any() else np.nan for m in ms], "o:", color=c, label=f"confirmed, season {s}")
    ax.plot(xc, [conf_any[m].mean() if m.any() else np.nan for m in ms], "s-", color="C3", label="confirmed, any season")
    f = {q: lim["confirmed_all_a"][q]["best"] for q in ("eps_max", "D50", "k")}
    dd = np.geomspace(0.5, 20, 200)
    ax.plot(dd, f["eps_max"] / (1 + (dd / f["D50"]) ** (-f["k"])), "-", color="C3", lw=0.8, alpha=0.6)
    ax.axvline(5.7, color="gray", lw=1); ax.text(5.8, 0.02, "Steffl+2013: 5.7 km", fontsize=8, color="gray")
    ax.set_xscale("log"); ax.set_xlabel("diameter (km), albedo 0.05"); ax.set_ylabel("fraction of hidden fakes")
    ax.set_ylim(0, 1.02); ax.legend(fontsize=7); ax.set_title("Detection efficiency, seasons combined")
    fig.tight_layout(); fig.savefig(REPO / "results" / "figures" / f"efficiency_combined_{tag}.png", dpi=130)


if __name__ == "__main__":
    main(sys.argv[1:] or ["2009", "2010"])
