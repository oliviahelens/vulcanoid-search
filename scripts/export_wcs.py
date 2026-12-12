#!/usr/bin/env python3
"""Export the per-frame RA/Dec WCS (alternate key A) and frame times of one chunk to a small file, so that orbit fits
can be done on another machine without the 4 GB of frames.  usage: export_wcs.py CHUNK
Writes results/chunk_<CHUNK>/wcs_<CHUNK>.json.gz: list of {name, day, jd, cards: {keyword: value}}."""
import sys, gzip, json, pickle, re
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from vulcan import DATA, REPO

KEEP = re.compile(r"^(NAXIS[12]?|DATE-(OBS|AVG|END)|(CTYPE|CRPIX|CRVAL|CDELT|CUNIT|PC\d_|PV\d_)\S*A|"
                  r"(WCSNAME|LONPOLE|LATPOLE|RADESYS|EQUINOX|MJDREF|DATEREF)A?)$")


def main(ch):
    idx = pickle.load(open(DATA / f"index_{ch}.pkl", "rb"))
    out = []
    for f, h, jd in zip(idx["files"], idx["hdrs"], idx["jd"]):
        cards = {k: h[k] for k in h.keys() if KEEP.match(k)}
        out.append(dict(name=f.name, day=f.parent.name, jd=float(jd), cards=cards))
    p = REPO / "results" / f"chunk_{ch}" / f"wcs_{ch}.json.gz"
    p.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(p, "wt") as fh:
        json.dump(out, fh)
    print(p, len(out), "frames")


def load(path):
    """-> (names, hdrs, jds) with astropy Headers that frames.wcs_radec / frame_times accept."""
    from astropy.io import fits
    d = json.load(gzip.open(path, "rt"))
    hdrs = []
    for r in d:
        h = fits.Header()
        for k, v in r["cards"].items():
            h[k] = v
        hdrs.append(h)
    return [r["name"] for r in d], hdrs, [r["jd"] for r in d]


if __name__ == "__main__":
    main(sys.argv[1])
