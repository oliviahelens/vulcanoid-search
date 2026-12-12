"""Star-drift table for SCCONF sid_table: (JD, u, v) in px/frame at the region centre, medians over 9-day
bins of 1-day WCS baselines, from the exported per-chunk WCS (results/chunk_<CH>/wcs_<CH>.json.gz).

    python3 -I scripts/drift_table.py A Y01 Y02 ...      # all chunks of one spacecraft
Prints a Python list to paste into vulcan/__init__.py."""
import gzip, json, sys, warnings
from pathlib import Path
import numpy as np
from astropy import log
from astropy.io import fits
from astropy.wcs import WCS
log.setLevel("ERROR"); warnings.filterwarnings("ignore")
REPO = Path(__file__).resolve().parents[1]
PT = {"A": (750, 520), "B": (272, 520)}


def wcs(e):
    h = fits.Header()
    for k, v in e["cards"].items(): h[k] = v
    return WCS(h, key="A")


def baselines(ch, sc, step=6):
    w = json.load(gzip.open(REPO / f"results/chunk_{ch}/wcs_{ch}.json.gz"))
    jd = np.array([e["jd"] for e in w]); rows = []
    for i in range(0, len(w), step):
        j = np.searchsorted(jd, jd[i] + 1.0)
        if j >= len(w) or abs(jd[j] - jd[i] - 1.0) > 0.05: continue
        nfr = (jd[j] - jd[i]) * 1440 / 40
        r, d = wcs(w[i]).all_pix2world([PT[sc]], 0)[0]
        xb, yb = wcs(w[j]).all_world2pix([[r, d]], 0)[0]
        rows.append((0.5 * (jd[i] + jd[j]), (xb - PT[sc][0]) / nfr, (yb - PT[sc][1]) / nfr))
    return rows


def table(chunks, sc):
    o = np.array([r for ch in chunks for r in baselines(ch, sc)]); o = o[np.argsort(o[:, 0])]
    tab = []
    # bins restart at each gap > 9 d so seasons don't share a bin
    starts = [0] + [k + 1 for k in np.nonzero(np.diff(o[:, 0]) > 9)[0]] + [len(o)]
    for a, b in zip(starts[:-1], starts[1:]):
        s = o[a:b]
        edges = np.arange(s[0, 0], s[-1, 0] + 9, 9)
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (s[:, 0] >= lo) & (s[:, 0] < hi)
            if m.sum() >= 5:
                tab.append((round(float(np.median(s[m, 0])), 1), round(float(np.median(s[m, 1])), 3),
                            round(float(np.median(s[m, 2])), 3)))
    return tab


if __name__ == "__main__":
    sc, chunks = sys.argv[1], sys.argv[2:]
    print(table(chunks, sc))
