#!/usr/bin/env python3
"""Periodic comets that the known-object tables miss: known_objects.py selects comets by SBDB's perihelion time,
which for a periodic comet is that of its current (2020s) orbit, so an earlier apparition inside a search season is
not picked up (2P/Encke's 2010 perihelion, for example). Used for vetting only (vet.py's nearest known object);
the pre-registered peak vetoes are left as they were.

  periodic_comets.py SEASON [SC]   -> results/known/periodic_<SEASON>[_<SC>].npz (names, jd, ra, dec, V, kind)

Selection: SBDB comets with q < 1.3 AU and P < 30 yr, one of whose perihelia (SBDB tp - k P) falls within 120 d of
the season's span, and whose SBDB tp is outside the season's comet window (those are already in known_<CHUNK>.npz).
Positions: JPL Horizons, the apparition before the end of the season (CAP<year), from STEREO-A (@-234) or -B
(@-235), every 3 h. Comets Horizons cannot resolve are listed and skipped."""
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import requests
from astropy.time import Time
from vulcan import REPO, SEASONS, ephem

SEASON = sys.argv[1]
SC = sys.argv[2].upper() if len(sys.argv) > 2 else "A"
NAIF = {"A": "@-234", "B": "@-235"}[SC]
span = SEASONS[SEASON]["span"]
tp0, tp1 = SEASONS[SEASON]["comet_tp"]
j0, j1 = Time(span[0]).jd, Time(span[1]).jd
p = {"fields": "pdes,full_name,q,per,tp", "sb-kind": "c",
     "sb-cdata": json.dumps({"AND": ["q|LT|1.3", "per|LT|10958"]})}
d = requests.get("https://ssd-api.jpl.nasa.gov/sbdb_query.api", params=p, timeout=120).json()
sel = []
for pdes, full, q, per, tp in d["data"]:
    if per is None or tp is None:
        continue
    per, tp = float(per), float(tp)
    if tp0 <= tp <= tp1:
        continue
    ks = np.arange(np.floor((tp - j1 - 120) / per), np.ceil((tp - j0 + 120) / per) + 1)
    if any(j0 - 120 <= tp - k * per <= j1 + 120 for k in ks):
        sel.append((pdes.strip(), full.strip(), float(q)))
print(len(sel), "periodic comets with an apparition near", span, flush=True)
cap = int(span[1][:4]) + 1
names, ras, decs, Vs, jd, skipped = [], [], [], [], None, []
for pdes, full, q in sel:
    try:
        j, a = ephem.observer_table(f"DES={pdes};CAP<{cap};NOFRAG;", span[0], span[1], "3h", observer=NAIF)
    except Exception as ex:
        skipped.append(pdes); print("  skipped", pdes, str(ex)[-160:].replace("\n", " "), flush=True)
        time.sleep(1.0); continue
    if jd is None:
        jd = j
    n = min(len(jd), len(j))
    jd = jd[:n]; ras = [r[:n] for r in ras]; decs = [x[:n] for x in decs]; Vs = [v[:n] for v in Vs]
    names.append(full); ras.append(a[:n, 0]); decs.append(a[:n, 1]); Vs.append(a[:n, 5])
    print("  %-40s q %.3f  V min %.1f" % (full, q, np.nanmin(a[:, 5]) if np.isfinite(a[:, 5]).any() else np.nan), flush=True)
    time.sleep(1.0)
out = REPO / "results" / "known" / ("periodic_" + SEASON + ("" if SC == "A" else "_" + SC) + ".npz")
np.savez_compressed(out, names=np.array(names), jd=jd, ra=np.array(ras), dec=np.array(decs), V=np.array(Vs),
                    kind=np.array(["comet"] * len(names)))
print("wrote", out, len(names), "comets; skipped", skipped)
