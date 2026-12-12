#!/usr/bin/env python3
"""Images of candidate tracks from one chunk's prepared S/N frames.

  cutouts.py CHUNK MODE REQUESTS.json OUTDIR

REQUESTS.json: list of {"name": str, "peaks": [{"tref0": jd, "x": .., "y": .., "ox": [3], "oy": [3], "cells": [3]}]}
(peaks as stored in cands_<MODE>.csv.gz). Only peaks whose window belongs to CHUNK are drawn. For each peak the
window's frames are prepared exactly as in run_chunk.stack_mode (median subtraction, clip), stacked along the
peak's own track (its three sub-window velocity cells and offsets), and a 41x41 px cutout centred on the track is
saved; plus each sub-window stack separately. All panels in S/N units (unit noise), shown from -3 to +6. Writes OUTDIR/<name>_<CHUNK>.png and .npz."""
import sys, json
from pathlib import Path
CH, MODE, REQ, OUTDIR = sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4])
sys.argv = [sys.argv[0], CH]
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import run_chunk as rc
from vulcan import stack

HALF = 20


def window_stack(w, store, idx, peak, us, vs):
    allm = [i for m in w["members"] for i in m]
    data = {i: store.get(i, idx) for i in allm}
    med = np.median(np.array([data[i] for i in allm]), axis=0)
    data = {i: np.clip(data[i] - med, -rc.CLIP, rc.CLIP) for i in allm}
    y0, y1, x0, x1 = rc.preprocess.REGION
    H, W = y1 - y0, x1 - x0
    subs = []
    for m, mem in enumerate(w["members"]):
        c = int(peak["cells"][m])
        out = np.zeros((1, H, W), np.float32)
        if mem:
            fr = np.array([data[i] for i in mem])
            dtm = ((idx["jd"][mem] - w["tref"][m]) / rc.DT).astype(np.float32)
            stack.substack(fr, dtm, us[c:c + 1], vs[c:c + 1], out)
        X = int(peak["x"] + peak["ox"][m]) - x0; Y = int(peak["y"] + peak["oy"][m]) - y0
        pad = np.pad(out[0] / np.sqrt(max(len(mem), 1)), HALF, constant_values=np.nan)
        subs.append(pad[Y:Y + 2 * HALF + 1, X:X + 2 * HALF + 1])
    nm = np.array([len(m) for m in w["members"]], float)
    return np.array(subs), np.nansum(np.array(subs) * np.sqrt(nm)[:, None, None], axis=0) / np.sqrt(w["n"])


def main():
    idx = rc.index(); ws = rc.windows(); us, vs = stack.cells()
    base = "real" if MODE.startswith("shuffle") or MODE == "real" else MODE
    store = rc.SNRStore(base)
    req = json.load(open(REQ))
    OUTDIR.mkdir(parents=True, exist_ok=True)
    for cand in req:
        rows = []
        for p in cand["peaks"]:
            w = next((w for w in ws if abs(w["tref"][0] - p["tref0"]) < 1e-3), None)
            if w is None or w["n"] < rc.NMIN:
                continue
            subs, tot = window_stack(w, store, idx, p, us, vs)
            rows.append((p, subs, tot))
        if not rows:
            continue
        n = len(rows)
        fig, ax = plt.subplots(n, 4, figsize=(6.4, 1.7 * n + 0.4), squeeze=False)
        for k, (p, subs, tot) in enumerate(rows):
            for j, im in enumerate(list(subs) + [tot]):
                a = ax[k, j]
                a.imshow(im, origin="lower", cmap="gray", vmin=-3, vmax=6)
                a.set_xticks([]); a.set_yticks([])
                if k == 0:
                    a.set_title(["sub 1", "sub 2", "sub 3", "track stack"][j], fontsize=8)
            ax[k, 0].set_ylabel(f"JD {p['tref0'] - 2454800:.2f}\n({p['x']:.0f},{p['y']:.0f})\nS/N {p.get('snr', 0):.1f}",
                                fontsize=7)
        fig.suptitle(f"{cand['name']} — chunk {CH}, {MODE} (41x41 px, 70\"/px)", fontsize=9)
        fig.tight_layout()
        fig.savefig(OUTDIR / f"{cand['name']}_{CH}.png", dpi=110); plt.close(fig)
        np.savez_compressed(OUTDIR / f"{cand['name']}_{CH}.npz", tot=np.array([r[2] for r in rows]),
                            subs=np.array([r[1] for r in rows]), tref0=np.array([r[0]["tref0"] for r in rows]))
        print(cand["name"], CH, n, "windows", flush=True)


if __name__ == "__main__":
    main()
