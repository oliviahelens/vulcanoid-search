# NOTES — vulcanoid search log

Running log of what was tried, what worked and what failed. Newest entries at the bottom of each section.

## 2026-12-11 — Environment

- Cloud environment `vulcanoid-search`: 4 CPUs, 15 GB RAM, no GPU, ~61 GB free disk.
  The 100 GB budget is therefore capped at ~60 GB in practice.
- Python stack: numpy, scipy, astropy, astroquery, photutils, numba, scikit-image, matplotlib, h5py.
- Allowed hosts: STEREO SSC, JPL (Horizons, SBDB), MPC, NRL sungrazer site, CDS (VizieR), arXiv.

## 2026-12-11 — Prior-art check (has anyone already done this?)

Question: has anyone already run a shift-and-stack (digital tracking) vulcanoid search in STEREO HI-1 data?

Searched: arXiv API (all:vulcanoid, abs:"shift-and-stack" AND STEREO, abs:"heliospheric imager" AND asteroid,
"interior to Mercury", "shift-stacking"), plus web searches restricted to ADS / ScienceDirect / IOP / A&A and general web.

Found (all are *not* shift-and-stack over trial orbits):
- Steffl et al. 2013 (arXiv:1301.3804, Icarus 223, 48): STEREO-A/B HI-1, 2008-12-08 to 2009-03-01, four human
  searchers by eye with synthetic objects; limit 5.7 km (3σ, p_R = 0.05). DPS 2010 abstract (2010DPS....42.1301S) is the
  same work.
- Durda et al. 2000 (SOHO/LASCO C3, V ≈ 8), Schumacher & Gay 2001 (LASCO), Zhao et al. 2009 (2008 eclipse, V ≈ 12.8),
  Durda et al. 2003 (F/A-18B airborne), Merline et al. 2008 (MESSENGER search program), Campins et al. 1996.
- WISPR (Parker Solar Probe) lists a vulcanoid search as a science goal; no published result found.
- A Bologna MSc thesis plans an eclipse-based search (2026/2027); no result found.
- Rice & Laughlin 2020 (arXiv:2010.13791) is the shift-stacking technique reference (TESS, Planet Nine / TNOs), not a
  vulcanoid search.
- Related technique, different target: arXiv:2601.00060 (comet 2001 ME1) stacks HI-1 frames after subtracting a
  sidereally-aligned stack — useful for star removal ideas.
- One web-search summary claimed a MESSENGER limit "tightened to about 5 km"; I could not find a source for this. Unverified.

Gap: ADS full-text and the LPSC/DPS abstract archives could not be queried directly (no ADS token), only via web search.

Verdict: no prior shift-and-stack vulcanoid search found. Proceeding.

## 2026-12-11 — Which Level-2 HI-1A file version to use

Each time stamp has three files ending `h1A_br11.fts`, e.g. for 2008-12-10 03:29:01:
| file | made | type | units | size |
|---|---|---|---|---|
| `_24h1A_br11.fts` | 2013 | float32 | DN/s/CCDPIX | 4.2 MB |
| `_2bh1A_br11.fts` | 2022 | float64 | MSB | 8.4 MB |
| `_2th1A_br11.fts` | 2022 | float64 | S10 | 8.4 MB |

All three share the same processing history (secchi_reduce, hi_correction, desmear, flat field, 11-day running
background = mean of the lowest 25%) and identical WCS. The 2022 files add "diffuse source correction" and new
calibration factors (Tappin et al. 2022, doi:10.1007/s11207-022-01966-x).

Measured on one frame (pixels in the brightest 10%):
- `2t / 2b` is a pure constant (unit change only).
- `2b / 24` is a constant times a smooth map that varies by ≤ 6.5 % across the field (the diffuse / pixel-area correction).

Decision: **use `_24h1A_br11.fts`.**
- Same pixel information; the 2022 versions differ only by a constant and a smooth ≤ 6.5 % map.
- DN/s per pixel (without the diffuse correction) is the right quantity for point-source photometry: a point source's
  summed counts do not depend on pixel solid angle, whereas the diffuse correction converts to surface brightness.
- Photometric zero point will be set from catalog stars in the images themselves (and fakes are injected in the same
  DN/s units), so the absolute calfac does not enter the size limit. The 2022 calfac will be used as a cross-check.
- Half the download and disk (pilot window ≈ 80 d × ~31 frames × 4.2 MB ≈ 10 GB).

Caveat (affects step 2): Level-2 br11 already has an 11-day running background removed by the SSC pipeline. Fakes can
only be injected before *our own* background and star subtraction. A slow-moving object could be partly absorbed by an
11-day lowest-25% background; vulcanoids cross the HI-1 field in days, so this should be small, but I will check it
with the fakes (and Level-1 data would be the fallback).
