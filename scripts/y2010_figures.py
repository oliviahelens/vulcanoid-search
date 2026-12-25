#!/usr/bin/env python3
"""Report figures for the year-2 (2009-12 → 2010-12) HI-1A candidates.

  VULCAN_SEASON=2010 y2010_figures.py

1. results/figures/candidates/y2010/top5_stacks.png: the half-day track stacks (S/N units, -3 to +6) of the five
   best year-2 detections and of the other-pass chains they linked to, up to 8 windows each (from cutouts.py npz).
2. results/figures/candidates/y2010/planet_tests.png: 1339, 3 and 7 against Venus's point reflection through the
   image centre (x and y against time); 4228 and 6878 against Mercury's CCD column (x against time).
"""
import sys, json, pickle
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.time import Time
from vulcan import link, REPO, ANALYSIS
import analyse as an

OUT = REPO / "results" / "figures" / "candidates" / "y2010"
TOP = [1339, 4228, 6080, 7239, 3]
v = {r["id"]: r for r in json.load(open(ANALYSIS / "real_vet.json"))}

# ---- 1. stacks
rows = []
for i in TOP:
    names = [f"real_c{i}"] + [f"real_c{i}_pass{b}" for b in v[i]["other_pass_chains"]]
    for nm in names:
        for f in sorted(OUT.glob(nm + "_Y??.npz")):
            z = np.load(f)
            lab = nm.replace("real_c", "").replace("_pass", " → other pass ")
            rows.append((lab, f.stem[-3:], z["tot"], z["tref0"]))
ncol = 8
fig, ax = plt.subplots(len(rows), ncol, figsize=(ncol * 1.15, len(rows) * 1.3))
for r, (lab, ch, tot, tr) in enumerate(rows):
    k = np.linspace(0, len(tot) - 1, min(ncol, len(tot))).round().astype(int)
    for c in range(ncol):
        a = ax[r, c]; a.set_xticks([]); a.set_yticks([])
        if c < len(k):
            a.imshow(tot[k[c]], cmap="gray", vmin=-3, vmax=6, origin="lower")
            a.set_title(Time(tr[k[c]], format="jd").isot[5:13].replace("T", " "), fontsize=6, pad=2)
        else:
            a.axis("off")
    ax[r, 0].set_ylabel(f"{lab}\n({ch})", fontsize=7)
fig.suptitle("Year-2 best detections: half-day track stacks, 41×41 px, S/N −3…+6", fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(OUT / "top5_stacks.png", dpi=110)
print("wrote", OUT / "top5_stacks.png")

# ---- 2. planet tests
chunks = ["Y%02d" % k for k in range(1, 14)]
ctx, kn = an.context(chunks)
pk = link.Peaks(chunks, "real")
s1 = {t["id"]: t for t in pickle.load(open(ANALYSIS / "real_stage1.pkl", "rb"))["tracklets"]}
C = np.array([511.5, 511.5])
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
cols = {1339: "C0", 3: "C1", 7: "C2", 4228: "C3", 6878: "C4"}
tt = np.arange(Time("2010-07-10").jd, Time("2010-07-28").jd, 0.05)
VX = VY = None
for name, kind, X, Y, V in kn.at(tt, ctx, "A"):
    if name == "Venus":
        VX = X if VX is None else np.where(np.isfinite(VX), VX, X)
        VY = Y if VY is None else np.where(np.isfinite(VY), VY, Y)
for k, (lab, Vk, c) in enumerate((("x", VX, 0), ("y", VY, 1))):
    a_ = ax[k]
    a_.plot(tt - 2455390, 2 * C[c] - Vk, "k-", lw=1, label="Venus reflected through the image centre")
    a_.plot(tt - 2455390, Vk, "-", color="0.6", lw=1, label="Venus itself (V −4)")
    for i in (1339, 3, 7):
        rr = np.asarray(s1[i]["rows"]); ts = pk.t0[rr]; P = pk.P[rr, 0]
        a_.plot(ts - 2455390, P[:, c], "o", ms=4, color=cols[i], label=f"detection {i}")
    a_.set_xlabel("days after " + Time(2455390.0, format="jd").isot[:16].replace("T", " ") + " UT"); a_.set_ylabel(f"{lab} (px)")
    a_.set_title(f"1339, 3, 7: {lab} position against the reflected Venus", fontsize=9)
ax[0].legend(fontsize=7)
for i in (4228, 6878):
    rr = np.asarray(s1[i]["rows"]); ts = pk.t0[rr]; P = pk.P[rr, 0]
    t2 = np.linspace(ts.min() - 0.3, ts.max() + 0.3, 200)
    for name, kind, X, Y, V in kn.at(t2, ctx, "A"):
        if name == "Mercury":
            ax[2].plot(t2 - 2455340, X, "-", color=cols[i], lw=1, alpha=0.6)
    for name, kind, X, Y, V in kn.at(ts, ctx, "A"):
        if name == "Mercury":
            dy = np.median(Y - P[:, 1])
    ax[2].plot(ts - 2455340, P[:, 0], "o", color=cols[i], ms=5,
               label=f"detection {i} (x); line: Mercury's x, {abs(dy):.0f} px away along the column")
ax[2].set_xlabel("days after " + Time(2455340.0, format="jd").isot[:16].replace("T", " ") + " UT"); ax[2].set_ylabel("x (px)")
ax[2].set_title("4228, 6878 (May 2010): on Mercury's CCD column (readout smear)", fontsize=9)
ax[2].legend(fontsize=7)
fig.tight_layout()
fig.savefig(OUT / "planet_tests.png", dpi=110)
print("wrote", OUT / "planet_tests.png")
