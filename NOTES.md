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

## 2026-12-11 — Pilot week (2008-12-10 to 2008-12-16, 247 frames, ~1 GB)

### Known asteroids recovered with Horizons positions seen from STEREO-A (@-234)
Screened 13,238 asteroids with H < 12.5 (SBDB orbits, 2-body) for passage through the frames; ~30 predicted brighter
than V = 14.5. Measured the 11 brightest that stay in the field: star-subtracted frames stacked along each object's
Horizons @-234 track (astrometric ICRF RA/Dec → header WCS key A).

| object | frames | V (Horizons) | phase | stack SNR | offset dx, dy (px) |
|---|---|---|---|---|---|
| 19 Fortuna | 247 | 12.22 | 3.4 | 29.0 | −0.18, +0.14 |
| 416 Vaticana | 247 | 12.58 | 4.6 | 39.6 | −0.37, +0.47 |
| 67 Asia | 247 | 12.65 | 6.2 | 5.6 | −0.01, −0.10 |
| 346 Hermentaria | 70 | 12.64 | 8.8 | 16.2 | +0.28, −0.20 |
| 51 Nemausa | 247 | 12.97 | 8.0 | 4.4 | −0.04, −0.17 |
| 17 Thetis | 59 | 12.93 | 9.4 | 5.1 | +0.07, +0.08 |
| 28 Bellona | 247 | 13.07 | 2.2 | 9.7 | −0.05, +0.06 |
| 234 Barbara | 247 | 13.10 | 6.7 | 2.5 | +0.00, +0.02 |
| 124 Alkeste | 247 | 13.11 | 3.7 | 6.8 | −0.05, −0.12 |
| 47 Aglaja | 247 | 13.30 | 7.2 | 2.1 | +0.15, +0.49 |
| 626 Notburga | 24 | 13.79 | 10.8 | 1.5 | failed (near edge, star residuals) |

- 10 of 11 are visible as point sources at the predicted position (stack image: `data/pilot/png/known_stacks_*.png`).
  Astrometry: all offsets ≤ 0.5 px (0.01°). Horizons @-234 + the Level-2 WCS (key A) are good enough for 1-px tracks.
- The low SNRs (Barbara, Aglaja) are not misses: the stacks show the asteroid clearly, but the control apertures used
  for noise land on horizontal streaks left by imperfect star subtraction. **Star residuals, not photon noise, set the
  noise floor.** This is where the effort must go (step 4).

### Photometric zero point (V of a source giving 1 DN/s)
- From the 8 well-measured asteroids (r = 2.5 px aperture, after our processing): 11.21–11.70, median 11.49, scatter 0.15.
- From the 2022 calibration (`_2t` files are in S10 units; `2t/24` ≈ 780 at field centre, pixel 3.99e-4 deg²):
  a V = 10 solar-type star gives 3.21 DN/s → ZP = 11.27 (total flux).
- Adopted **ZP = 11.27** for injecting fakes (total flux). It is the more conservative choice: fakes get ~20% fewer
  counts than the asteroid-based value would give.
- *Correction (self-review):* I first wrote that the 0.2 mag difference is "consistent with aperture/self-subtraction
  losses". That is backwards: losses would make the asteroid-based ZP *smaller*, but it is *larger* (asteroids look
  ~0.2 mag brighter than the S10 calibration predicts, even within a 2.5 px aperture). Likely causes: asteroid colours
  are redder than solar and the HI-1 band (630–730 nm) is red; H/G errors. Either way 11.27 stays the cautious choice.
  Fakes are pure Gaussians (no PSF wings), which would make them easier to detect than real objects of the same total
  flux; the ~0.2 mag margin above roughly offsets this. To be re-checked with fakes vs. real asteroids in the same frames.
- Albedo convention: p = 0.05 taken as the geometric albedo in the HI-1 band with neutral (solar) colours, as in
  Steffl et al. (p_R = 0.05). Mercury phase curve from Mallama et al. 2002.

### Instrument facts measured
- Star FWHM 1.4–1.5 px (≈ 100″) everywhere in the field; undersampled. Trial tracks must be right to ~0.5 px.
- High-pass noise per pixel 0.013 DN/s (outer edge) to 0.04 DN/s (sunward edge, streamer).
- Vulcanoid zone (elongation 4.2°–12.6° from STEREO-A at 0.96 AU) is only the sunward half of the field: x ≳ 580,
  |ecliptic latitude| ≲ 4°. Stacking region used: y 280–760, x 480–1024.
- Vulcanoid motions over 1 day: dx −93…+115 px, dy ±35 px, curvature up to 17 px at mid-window.

### Things that failed / workarounds
- CDS (VizieR, cdsarc) returns "page unavailable" and redirects to a mirror (vizier.idia.ac.za) that the network does not
  allow → no Tycho-2/Gaia catalogue. Worked around with known asteroids + S10 calibration. Catalogue still wanted
  later for star masking checks.
- Horizons truncates TLIST queries silently (got 80 of 103 epochs) → queries now chunked by 40.
- Horizons column names are `R.A.___(ICRF)` / `DEC____(ICRF)` with EXTRA_PREC → parser now matches by prefix.
- 15×15 median filter took 2.3 s/frame → replaced by 16×16 block median + interpolation; preprocessing now 0.85 s/frame.

### Design: two-level shift-and-stack
- Level 1: sub-stacks of 6 frames (4 h) along 570 linear velocities (0.2 px/frame grid), bilinear shifts.
- Level 2: tracks = per-sub-window (integer offset, velocity cell), from a Monte Carlo library of vulcanoid orbits
  (a 0.07–0.21 AU, e ≤ 0.15, i ≤ 15°), grouped in 32×32-px tiles.
- Library size (distinct quantised tracks; region above):
  | window | samples | in region | distinct tracks | new orbits already covered |
  |---|---|---|---|---|
  | 0.5 d (18 frames, 3 sub-windows) | 1e7 | 2.44e6 | 0.99e6 | ~75% |
  | 1.0 d (36 frames, 6 sub-windows) | 1e7 | 2.43e6 | 2.28e6 | ~6% (far from complete) |
- 1-day windows need ≫ 1e7 tracks each (curvature near the Sun); 0.5-day windows saturate near a few 1e6.
  **Choice: 0.5-day windows** (SNR per window √2 lower than 1 day; recovered by linking windows into orbits).
- Timing (synthetic data, 3 free cores): level 1 ≈ 0.75 s per sub-window; level 2 ≈ 1.1e9 adds/s → ~8 s for 3e6 tracks.

### Runtime estimate
Base season 2008-12-10 → 2009-02-28 (~2,900 frames):
| step | estimate |
|---|---|
| download (~10 GB, sequential, 1 s pauses; observed ~12 files/min) | ~4 h (overlaps with the rest) |
| preprocessing, real + with-fakes | ~0.5 h |
| motion libraries (one per ~5 days, 3e7 samples each) | ~1.5–4 h |
| stacking: 320 half-day windows × ~11 s × (real, fakes, 3 time-shuffles) | ~5 h |
| linking, orbit fits, vetting, figures | ~2–3 h |
| **total** | **~12–16 h** |
Each additional 80-day season: ~12 h more (+ ~10 GB download). Raw frames can be deleted after preprocessing, so disk
is not the limit. Uncertainty ±50% (timings on synthetic data).

## 2026-12-12 — Self-review of work so far (user asked to check for mistakes)

Found and fixed:
1. Horizons *vector* tables are labelled in TDB, but I interpolated them with UTC frame times (TDB − UTC = 65–66 s).
   Effect ≈ 2,000 km of STEREO-A motion ≈ 0.04 px — negligible, but fixed in `run_chunk.observer()`. (Observer-table
   queries for known asteroids already used TIME_TYPE=UT, so the pilot astrometry is unaffected.)
2. Zero-point reasoning in the pilot entry was backwards (see correction above). The adopted value is unchanged.

Found, not a bug but a limitation to handle:
3. **Time-shuffled stacks cannot see false alarms from star residuals.** Residuals of stars move coherently at the
   sidereal rate in real time order, so a track with star-like motion can pile them up; shuffling the frames destroys
   that coherence. Warm pixels (fixed in the frame) are coherent in both orders, so shuffles do count those.
   Plan: a sidereal-motion veto (reject tracks within ~0.3 px/frame of the local star drift in every sub-window),
   applied identically to real candidates and fakes so the efficiency includes it; plus a check of the real-order
   peak counts at the sidereal velocity against the shuffled counts.
4. Fast vulcanoids (inner orbits) can exceed the velocity grid (u −3.4…+4.0, v ±1.4 px/frame) and are then not in the
   track library at all. The fake tables record `in_grid` so the efficiency loss is measured, not hidden.
5. Pipeline development time was not in the 5–7 h estimate for the 3-session run; it adds ~1–2 h before the workers
   start processing.

Checked and OK: ecliptic→equatorial rotation, orbit orientation (P, Q vectors), light-time iteration, phase-angle
definition, H(D, p) formula, Mallama 2002 Mercury phase polynomial, library/stacker offset and tile conventions,
sub-stack shift direction, velocity-cell rounding (≤ 0.25 px over a sub-window), fake trailing over 30 sub-exposures,
hidden flag split (600 / 600).

### Bug found in the self-review: velocities in the wrong frame (fixed 2026-12-12)
- Symptom: fakes stacked along their *own* true track gave S/N ≈ 0 below 6 km and only 4.9 for a 19 km fake whose
  single-frame S/N was 7.6 (expected ≈ 30 for 18 frames; summing its frames by hand gave 23).
- Cause: track velocities (library, fake truth table) and fake trails within an exposure were computed with a *single*
  frame's RA/Dec WCS, i.e. relative to the stars. The images are Sun-fixed; the camera turns with STEREO-A and stars drift
  ~1.4 px per frame. So every sub-stack velocity was off by the star drift (example: true +0.95 px/frame, computed
  −0.56), smearing objects by up to ~4 px. Track positions also used the nearest frame's WCS (up to ~0.7 px off).
- Fix: `orbits.to_pixels_t` interpolates the RA/Dec→pixel mapping linearly in time between the two frames around each
  epoch. Used for the motion library, fake truth tables and fake injection (trails now include the camera motion).
  The known-asteroid pilot was not affected (each frame used its own WCS at its own mid-time; offsets ≤ 0.5 px).
- Consequence: libraries and fake runs made before the fix are discarded; first shuffle false-alarm counts (≈200 peaks
  ≥ 6σ per window) were made with wrong velocity cells and are superseded.

### More fixes before the production run (2026-12-12)
- **Planet mask.** Mercury crosses the vulcanoid zone from ~Dec 22 into January (x 1082 → 524). Planets (Mercury–Saturn,
  Horizons @-234, V < 6) are masked: disk r = 30 px, plus a ±4 px column band for V < 0 (saturation bleed). Residual
  ghosts near Mercury remain; any candidate near a planet track is vetted explicitly.
- **NaN rows.** Some frames have missing (NaN) rows; the cubic-spline prefilter spread them over the whole frame, so every
  neighbour reference became NaN and the full day was masked (all of 2008-12-27). Fixed by zeroing NaNs before the
  prefilter (the target frame keeps its NaNs, so they are masked in its difference image). Rerun: S/N std 1.31,
  masked fraction 0.017.
- Pilot-week results in `results/chunk_PILOT/` were made before these two changes (no planet in that week).

## 2026-12-12 — Second stage design and pre-registered criteria (fixed before any real-mode candidate is seen)

Developed on the pilot week (shuffle1 and the *visible* half of fakes1 only). Code: `vulcan/link.py`,
`scripts/analyse.py`; known objects: `scripts/known_objects.py`, `scripts/sungrazers.py`.

**What failed on the way**
- Connected components of the link graph merged several fakes (400 fakes per set is crowded): replaced by greedy
  assignment of links (best-scored first, one successor and one predecessor per peak). Mutual-best links fragmented
  tracks badly (fakes seen in 7–12 independent windows gave chains of 2–5); greedy assignment recovers nearly
  complete chains.
- Single-pass orbit fits from a plain (distance, distance-rate) grid with the line of sight held fixed gave clouds
  that missed the true orbit by up to hundreds of px 15 days later; a Gauss–Newton step on the four line-of-sight
  parameters of every grid state (systematic ranging) fixed it. Short arcs still leave a/e poorly fixed (a 0.12 AU
  fake fit as 0.56 AU without a prior), hence the orbit prior below.
- 2-body positions of catalogue asteroids (2026 epoch) are 20–80 px off in 2008–09: used only to screen; positions
  for vetting come from Horizons @-234.
- Time-shuffled stacks still contain bright, slowly moving *real* objects (main-belt asteroids move 0.2–0.8 px/frame
  in this Sun-fixed frame and survive shuffling within half a day). In the pilot shuffle all chains with ≥ 3
  independent windows were known asteroids (Fortuna, Asia, Bellona, …). Known objects are therefore vetoed in every
  mode before linking.

**Pre-registered pipeline and criteria**
1. Peaks: stored local maxima, S/N ≥ 5 in a half-day window.
2. Vetoes (all modes alike, so the fake efficiency includes them):
   - sidereal: all three sub-window velocities within 0.3 px/frame of the star drift (1.43, 0.03) px/frame;
   - known objects within a radius at any of the three sub-window positions: asteroids (SBDB H < 12.5, screened
     2-body, Horizons @-234 positions) 5 + 2.5·max(0, 13.5 − V) px; comets (SBDB q < 1.3 AU, perihelion 2008-05 …
     2009-09; all 35 SOHO sungrazers with perihelion 2008-12-01 … 2009-03-08, MPEC parabolic orbits) 25 px;
     planets 60 px (90 px and an 8-px column band if V < 0).
3. Links between windows ≤ 1.05 d apart, compared at the midpoint with each peak's kinematic fit (positions and
   velocity cells of its three sub-windows): position within 2.5 / 4 / 6.5 / 8.5 px and velocity within
   0.4 / 0.5 / 0.75 / 0.8 px/frame for 1 / 2 / 3 / 4 window steps (99th percentiles of visible-fake pairs).
   Chains by greedy assignment; parallel chains of side peaks merged.
4. **Stage 1 (single-pass detection):** chain with ≥ 3 mutually non-overlapping half-day windows, and an orbit fit
   (systematic ranging + least squares, prior 0.04 < a < 0.35 AU, e < 0.5, outlier peaks > 3 px dropped while ≥ 3
   independent windows remain) with rms < 0.8 px and largest residual ≤ 3 px.
   Pilot: all 28 visible-fake stage-1 chains pass the fit; 11 of 13 chains not matched to a fake fail it.
5. **Stage 2 (confirmation = the brief's rule):** the stage-1 orbit (one pass) predicts other passes; a chain with
   ≥ 2 independent windows in another pass (≥ 3 d away) counts as a reappearance if the anchor's admissible orbits
   come within 150 px of all its peaks and a joint fit of both passes has rms < 0.8 px and largest residual ≤ 3 px.
   A candidate is **confirmed** with reappearances in ≥ 3 other passes. (Fakes modes test only chains of the same
   fake; real and shuffle modes test all pairs with the same criteria.)
6. Threshold rule, fixed now: stage 1 uses n_ind ≥ 3 unless the three season shuffles give more than 1 stage-1
   false alarm per season on average; then n_ind is raised to 4 (then 5) until they do not. Decided from the
   shuffles alone, before the real-mode stage-1 list is produced.
7. Efficiency vs diameter on the hidden fakes, for stage 1 (≥ 1 pass detected) and stage 2 (confirmed).

### Changes after the pilot check of the second stage (2026-12-12, still before any real-mode candidate)
Tuned on visible fakes1 and shuffle1 of the pilot week and on chunk A shuffle1 only:
- Link tolerances ×1.3 (2.5/4/6.5/8.5 px → 3.3/5.2/8.5/11 px; velocities likewise): a strongly accelerating fake
  (u 0 → 2.8 px/frame in 1.2 d) was split because one link missed by 0.1 px, and a neighbouring chain took its
  remaining peaks. Pilot: stage-1 chains with good orbits 50 → 59 (visible fakes 28 → 30); shuffle still 0.
- Known-object veto now also requires the peak's velocity to match the object's (within 0.6 px/frame) and skips
  objects fainter than V = 17 (79P at V 21.7 and the 25-px zone around P/2008 Y12 were removing bright fakes).
  Planets keep a position-only veto.
- **Chain-level sidereal veto:** chains whose mean motion (line fit to all positions) is within 0.15 px/frame of the
  star drift. In the pilot fakes1 run, 15 unmatched chains with good orbit fits moved at 1.39–1.52 px/frame along x
  over 1–2.5 days although their velocity cells read 1.0–1.2: star residuals, coherent only in time order (so the
  shuffles cannot show them). No visible-fake chain is within 0.15 (closest 0.18).
- **Mercury:** in chunk A shuffle1 the peak density near Mercury (V −1.4, in the field from ~Dec 22) is 70–80× the
  baseline within 60 px, 10× at 60–90, 4.5× at 90–120, 1.5× at 120–150 px and normal beyond. The pixel mask
  (30 px disk + column) is fine, but the halo is not subtracted. Peak-level veto radius for planets brighter than
  V = 0 raised from 90 to 150 px. This removes ~27% of the region while Mercury is in it.
- Chunk A shuffle1 (first full-chunk shuffle): 17 chains with ≥ 3 independent windows, one with an acceptable orbit
  (rms 0.77 px, a at the prior edge). Most are three alternate windows with nothing in the overlapping windows
  between them. Visible pilot fakes: orbit rms ≤ 0.47 px, and always ≥ 2 detections in overlapping windows
  (n_win − n_ind ≥ 2). Added: **orbit rms < 0.6 px** (was 0.8) and **n_win ≥ n_ind + 1**.
- Because shuffle1 has now been used to design criteria, **the false-alarm rate is taken from shuffles 2 and 3**
  (shuffle1 reported separately), and the n_ind-raising rule uses shuffles 2 and 3.

### Change to the multi-pass test (2026-12-12, before any real-mode stage 2 and before shuffles 2–3 stage 2)
Found while re-checking stage 2:
- **Passes were counted from detection times** (accepted chains more than 3 d apart). One long apparition with a
  detection gap (e.g. at a ≈ 0.2 AU, or across the Mercury veto zone) could count as two passes, and chains in the
  anchor's own apparition could count. Now passes are counted **geometrically**: the in-region intervals of the
  fitted orbit (split where it is out of the region for > 3 d, the same definition used for the fakes' true pass
  counts), and chains in the anchor's own interval do not count.
- **Each other-pass chain was only checked against the anchor** (pairwise joint fit). Pairwise-accepted chains must
  now also fit **one orbit together** with the anchor (rms < 0.6 px, largest residual ≤ 3 px, each chain keeping
  ≥ 2 independent windows). If they don't, chains are added greedily in order of pairwise rms and those that break
  the joint fit are dropped.
- The joint fit has local minima: on simulated tracks of a = 0.07 AU (4 passes, 0.3 px noise) one true pass was
  dropped because the fit started from ranging states settled at a = 0.0724 (rms 1.0 px). Seeding it with the
  pairwise solutions fixed this. Six simulated a = 0.07–0.08 AU tracks: every true pass kept. A decoy chain offset
  by 5 px was always rejected.
- The pairwise step is unchanged and is now a necessary pre-filter: the joint fit runs only for anchors with ≥ 3
  pairwise-accepted passes by the old count, which is never smaller than the geometric count.
- Float16 overflow warnings in chunk A's prepared frames (Dec 24: 669 pixels, Jan 5: 317) are at the region edge
  where Mercury enters/leaves (region x 540–543 and 0–4). In stacking they become ±4 after the per-frame clip
  (median over the window stays finite), so nothing turns into NaN; they lie inside Mercury's 150-px veto anyway.

## 2026-12-12 — Season extension and STEREO-B (user approved both)

Why: with one 80-day HI-1A season, objects at a ≳ 0.15 AU (synodic period 22–39 d) get only 2–3 passes, so the
"3 passes besides the one used for the orbit" rule cannot be met there at all.
- **Extension:** HI-1A to 2009-05-20 (chunks D, E, F, 27 days each). Observer tables and the sungrazer list now cover
  2008-12-06 – 2009-05-25 (sungrazers with perihelion in that span: 66, MPEC elements for all 66).
- **STEREO-B HI-1** for the base season (chunks SB1–SB3). HI-1B looks at the other (west) side of the Sun, so each
  object passes through one of the two fields twice per synodic period. Orbit fits mix observations of both
  spacecraft.

STEREO-B adaptation (vulcan.SCCONF; chunk names starting with SB select it):
- HI-1B Level-2 files `*_24h1B_br11.fts`, same WCS convention (RA---AZP, key A). The Sun is at pixel (−202.5, 508.4),
  i.e. the field is roughly a mirror image of HI-1A's (Sun at (1224.7, 519.4)).
- Vulcanoid-zone orbits (a 0.07–0.21, e ≤ 0.15, i ≤ 15°; 20 000 samples on 2009-01-05) fall at x 0–479, y 321–669
  in HI-1B frames (HI-1A: x 514–1024, y 303–700). Region for B: y 280–760, x 0–544 (mirror of A's).
- Star drift in the Sun-fixed HI-1B frames, from the WCS of two frames one day apart: (+1.17, +0.13) px/frame,
  uniform to ±0.02 over the field (HI-1A: (+1.43, +0.03)). STEREO-B is farther from the Sun and slower.
- Velocity range in the Sun-fixed frames (sky motion + star drift; 0.1–99.9 percentile): HI-1B u −3.3…+3.4,
  v −1.0…+1.3 → grid u −3.6…+3.6, v −1.4…+1.4 (555 cells; HI-1A −3.4…+4.0, 570 cells, unchanged).
  *Caught while doing this:* velocities computed with a single frame's WCS are sky-relative; the stacking grid is in
  Sun-fixed frames (the same mistake the self-review found earlier, see above).
- Test days 2009-01-04 – 01-07 (chunk SBPILOT, 139 frames): known asteroids recovered at their Horizons @-235
  positions (median peak offset 0, ≤ 1 px), stacked S/N 15–19 at V ≈ 13.8–14.0 over ~100–140 frames. A shuffled
  stack of the same days gives 0–36 peaks ≥ 6σ per window (HI-1A chunk A: 8–42).
- Failed first: I named the test chunk "PILOTB"; the spacecraft switch keys on names starting with "SB", so that run
  used HI-1A frames and the STEREO-A observer. Caught from the cache name (stereoA_PILOTB); outputs deleted, rerun as
  SBPILOT.

Season analysis with two spacecraft (vulcan.link, scripts/analyse.py):
- Linking into single-pass tracklets stays within one spacecraft's frames; known-object vetoes use positions seen
  from that spacecraft (known_<chunk>.npz; sungrazers.npz / sungrazers_B.npz).
- Orbit fits and ranging take observations from both spacecraft (each predicted with its own observer and WCS).
- **Passes:** each spacecraft's in-region intervals of the fitted orbit (split at > 3 d outside); a pass of one
  spacecraft that overlaps in time with a counted pass of the other (or with the anchor's pass) does not count again
  (largest set of mutually non-overlapping intervals). For HI-1A alone this equals the previous count. The fakes'
  true pass counts use the same rule.
- Regression check: chunk A shuffle2 stage 1/2 and the simulated multi-pass tests give identical results before and
  after the change.

## 2026-12-12 — Chunks B and C in; per-chunk sanity checks (visible fakes and shuffle2 only)

Workers finished chunk B (979 frames) and chunk C (989 frames); results are copied into this branch.
Noise peaks in the shuffle2 stacks fall steadily through the season (median per window: A 155, C 24; total
A 15287, B 6153, C 2867). ~~This is expected: in December HI-1A's field contains the Galactic centre, and by
February it has moved off it.~~ Wrong; corrected in "Noise sources by chunk" below (it is mainly Mercury).

Chunk C on its own (pipeline unchanged; only visible fakes were inspected):

| | A | C |
|---|---|---|
| shuffle2: stage-1 chains / good orbit | 24 / 0 | 4 / 0 |
| visible fakes in field, stage 1, 4–6 km | 0.40 | 0.52 |
| same, 6–20 km | 0.67–0.84 | 0.87–1.00 |
| same, D ≥ 6 km at a 0.07–0.10 | 0.57 | 0.67 |
| any chain, 2–4 km | 0.02 | 0.07 |

The single-pass floor is about 4–5 km in both chunks: no visible fake below 4 km reaches stage 1.
Warnings in the worker logs ("All-NaN slice" in align.py; "overflow encountered in cast" at the float16 store)
are the known, harmless ones (see the float16 overflow check above).

## 2026-12-12 — Leave-one-pass-out test added to stage 2 (before any real-mode stage 2)
The brief asks for reappearances "at predicted positions on 3+ separate passes that weren't used to fit its orbit".
Before this change, each other-pass chain was predicted from the anchor pass alone (its admissible-orbit cloud must
come within 150 px), and then fitted together with the anchor. That is a loose prediction, and the chain is part of
the fit that accepts it. Added: for every counted pass, refit the anchor plus the chains of all *other* passes, predict
this pass's peaks (the ones the joint fit kept), and require a median offset ≤ **LOO_PX = 2.0 px**. Confirmed now
means ≥ 3 mutually disjoint passes (other than the anchor's) that each pass this test.
- Calibration (visible fakes1, chunks A–C, HI-1A only): 47 confirmed fakes, 193 passes; median offset 0.62 px,
  99th percentile 1.08, max 1.15 px (per-peak max offsets: median 0.99, max 3.06 px). 2.0 px keeps all of them.
  Hidden fakes were not looked at.
- In fakes mode a fake whose first confirmed anchor fails this test is not retried with its other anchors
  (conservative: it can only lower the measured efficiency).
- Shuffle2 over chunks A–C (80 days): 47 stage-1 chains, 0 with a good orbit, 0 anchors, 0 confirmed.

First multi-pass efficiency, chunks A–C only (HI-1A, 80 days; visible fakes1, before this test, which changes none of them):
5–6 km 0.50, 6–8 km 0.83, 8–10 km 0.78, 10–20 km ~0.57. Of the D ≥ 6 km fakes at a > 0.16 AU only 0–11% have
≥ 4 true passes in 80 days (periods 23–35 d), so none is confirmed; at a 0.07–0.10 0.62, 0.10–0.13 0.94. Given ≥ 4
true passes, 0.78–0.83 of fakes ≥ 6 km are confirmed. The season extension and STEREO-B add passes.

## 2026-12-12 — Analysis speed-up (results unchanged)
Profiling stage-1 orbit fits: ~75% of the time was thread start-up in the parallel numba propagator
(`fastorb.apparent`), called thousands of times per fit with one state. Added `fastorb.apparent_serial` (same code,
no threads; bit-identical output for n = 1…5000) and `link.predict` uses it for ≤ 64 states. Chunk C fakes1 stage 1:
924 s → 168 s; all 347 fits identical (state to 1e-12, same rms). Projected full-season analysis (9 chunks, 3 fake
sets) drops from ~15 h to ~4 h.

## 2026-12-12 — Chunk E in; noise sources by chunk (correction)
Worker C finished chunk E (1010 frames, 97 known objects: 71 asteroids, 20 comets). Stored peaks:

| chunk | shuffle2 | shuffle3 | real | real / shuffle |
|---|---|---|---|---|
| A | 15286 | 15435 | 29437 | 1.9 |
| B | 6152 | 5766 | 18077 | 3.0 |
| C | 2866 | 2765 | 14238 | 5.1 |
| D | 5930 | 5797 | 18883 | 3.2 |
| E | 15948 | 15229 | 38421 | 2.5 |
| F | 10221 | 9369 | 36847 | 3.8 |

(The real excess is mostly known asteroids, comets and planets; real-mode peaks were only counted, not inspected.)

**Correction.** I wrote above that chunk A is noisy because HI-1A's field holds the Galactic centre. It does not:
the search region (from the stored WCS, region centre) is at b ≈ −34° → −54° in A, −55° → −60° in B–C,
−25° → +1° in E and +1° → +25° in F. What the shuffle2 noise peaks show:
- **A:** peaks sit in a band at y ≈ 400–460, strongest next to the occulter. That is Mercury's track (V ≈ −1.4,
  enters at x ≈ 1003 on 12-24 and leaves past x ≈ 453 on 01-06) despite its 30-px mask. Windows with Mercury within
  150 px of the region: median 180 peaks (70 windows); other windows: 85 (38 windows). The remaining excess over C (23)
  is not pinned down; Jupiter (V −1.9) sits just behind the occulter edge at the start of A and Venus (V −4.0)
  ~6° beyond the far edge.
- **A–D:** 59–73% of peaks fall in the third of the region nearest the Sun (coronal residuals).
- **E–F:** peaks spread evenly over the field (each third 29–37%): the region crosses the Galactic plane near the
  anticentre (l ≈ 180°) at the end of April.
The shuffles measure all of this directly, so the threshold rule needs no change; it matters for the README's
"what limited the search".

## 2026-12-12 — Preview: HI-1A chunks A–F together (162 days), before STEREO-B is in
Ran truth/stage 1/stage 2 over A–F for shuffle2, shuffle3 and fakes1 (only *visible* fakes looked at; hidden fakes
and real mode not touched). Purpose: check the analysis at full-season length and see what the extension buys.
- shuffle2: 56 403 peaks, 343 chains with ≥ 3 independent windows, **1 good orbit** (chunk E, 2009-04-15 → 04-19,
  n_ind 5, rms 0.58 px, e = 0.50 at the prior edge; the region is crossing the Galactic plane then), 0 confirmed.
- shuffle3: 54 361 peaks, 280 chains, **0 good orbits**, 0 confirmed.
- Mean of shuffles 2–3: 0.5 stage-1 false alarms per season → n_ind ≥ 3 would stand (to be re-decided on all nine
  chunks).
- fakes1: 192 249 peaks, 1342 good stage-1 orbits, 1310 anchors, 156 confirmed (stage 1 1678 s, stage 2 2287 s,
  both sharing the CPUs with chunk SB1).

Visible fakes1, A–F (n per bin is small: 6–25 above 4 km):

| D (km) | n | stage 1 | confirmed |
|---|---|---|---|
| 0.5–2 | 83 | 0.00 | 0.00 |
| 2–4 | 41 | 0.02 | 0.00 |
| 4–5 | 13 | 0.77 | 0.62 |
| 5–6 | 12 | 0.92 | 0.92 |
| 6–8 | 6 | 1.00 | 1.00 |
| 8–10 | 9 | 1.00 | 0.89 |
| 10–14 | 23 | 0.91 | 0.87 |
| 14–20 | 25 | 0.96 | 0.96 |

D ≥ 6 km by a: 0.07–0.10 0.76 confirmed (n 21), 0.10–0.21 1.00 (n 42). Every visible fake now has ≥ 4 true passes
(80 days gave 0–11% at a > 0.16). Compared with A–C alone (5–6 km 0.50, 6–8 km 0.83), the extension mostly lifts the
multi-pass step; the floor (nothing below 4 km) is set by single-pass sensitivity and does not move.

## 2026-12-12 — HI-1B photometry: fakes were too bright; HI-1B fake sets re-run
Question: HI-1B fakes were injected with HI-1A's zero point (ZP 11.27). Is that right for HI-1B?
Both cameras' Level-2 frames are in DN/s/CCDPIX with no conversion to physical units, so each camera's own
sensitivity matters.
- **Method.** The pilot's known-asteroid method (`scripts/zp_check.py`): star-subtract each frame with sidereally
  aligned neighbours, subtract a 15-px median, stack cutouts along the Horizons track (seen from each spacecraft),
  r = 2.5 px aperture, ZP = V + 2.5 log10(flux). Same code and same days for both cameras: asteroids with V < 13.5
  in the field ≥ 20 frames, centroid within 1.5 px. Logs: `results/calib/`.
- **Results.**

  | days | HI-1A | HI-1B | A − B |
  |---|---|---|---|
  | 2008-12-12 → 12-15 | median 11.51 (9 objects, sd 0.21) | 11.26 (7, sd 0.20) | 0.25 |
  | 2008-12-29 → 01-01 | 11.42 (6; asteroid 47 excluded: it sits on Mercury's track, flux ×20) | 11.17 (6, sd 0.12) | 0.25 (means 0.28) |

  The same asteroid measured on the two date ranges repeats to ±0.15 mag. The PSF width is the same in both cameras
  (moment sigma of the stacks 1.10–1.13 vs 1.04–1.12 px), so the deficit is sensitivity, not a broader PSF.
  Apertures of r = 4.5 px are too noisy to use (the 15-px median filter eats the wings).
- **Consequence.** With ZP 11.27, HI-1A fakes are ~0.23 mag *fainter* than real objects of the same V (the
  deliberate margin, which offsets the fakes' ideal Gaussian PSF), but HI-1B fakes were about as bright as real
  objects, i.e. ~0.25 mag brighter than the HI-1A convention. That would flatter the efficiency.
- **Fix.** Per-camera injection ZP (`SCCONF[...]["zp"]`): A 11.27 (unchanged), B 11.27 − 0.25 = **11.02**. If the
  offset were not real, the change only makes the HI-1B fakes fainter (more conservative). Re-run for SB1–SB3: fake
  preprocessing and stacks of fakes1–3 only; the real and shuffled stacks do not involve the ZP and are kept.
  Cached prepared fake frames are deleted first (the prep step skips existing day files).
- Neither the hidden fakes nor any real-mode output were looked at for this.

## 2026-12-12 — How the size limit will be stated (fixed before the hidden fakes are scored)

Written before `summary.py` is run on the nine chunks, i.e. before any hidden-fake result. The A–F preview used visible
fakes only; it suggests the confirmed rate levels off just under 0.9 for large objects because inner orbits
(a < 0.10 AU) have short passes. So a "90 % of all sizes above X" rule could be undefined, and binned values for ~50
fakes per bin scatter by ±0.05. Therefore:
- **Efficiency** = fraction of the *hidden* fakes confirmed (stage 2, at the n_ind threshold fixed from shuffles 2–3).
  Denominator: every hidden fake, whether or not it ever entered the field, so the rate is per object drawn from the
  orbit prior (a 0.07–0.21 AU, e ≤ 0.15, i ≤ 15°, random phase). Stage 1 (single pass) reported alongside.
- **Fit:** ε(D) = ε_max / (1 + (D / D50)^−k), maximum likelihood with binomial counts per fake. Uncertainties by
  bootstrap over fakes (1000 resamples, 16–84 %).
- **Size limit (headline):** D50 (half of all vulcanoids that size would have been confirmed) and D90 (ε = 0.9).
  If ε_max < 0.9, D90 is reported for a ≥ 0.10 AU only, and ε_max is given for the full prior.
- **Comparison with Steffl et al. (5.7 km):** ε at 5.7 km from the fit, and the binned 5–6 km rate.
- Binned tables (hidden; visible shown separately) as in `summary.py`.
- Dry run of the fit on the A–F preview with the hidden/visible labels swapped (so only visible fakes were scored):
  the steepness k ran off to a step (k ~ 10^3–10^13) because only ~13 fakes per km sit near the threshold, which
  made the bootstrap ranges meaninglessly narrow. **k is capped at 30** (10–90 % width ≥ a factor 1.16 in D).
  Decided on visible fakes only.

## 2026-12-12 — Chunk SB2 in (worker B); its extra noise is Mercury and Venus
SB2 shuffle2 has 8,899 stored peaks against 2,959 in SB1. Both planets are within 150 px of the HI-1B region
from JD 2454843.3 to 2454854.3 (Jan 22 – Feb 1): Mercury (V 1.7) in 40 of 108 windows, Venus (V −4.0) in 45. Median
peaks per window: 126–143 near them, 15–16 otherwise. Same cause as chunk A (Mercury). Same treatment: the planet
veto (150 px for V < 0, 60 px otherwise), applied to fakes too, so the detection rates include the lost area.

## 2026-12-12 — Final analysis, nine chunks: threshold fixed from shuffles 2–3 (before any real-mode run)
Chunks A–F (HI-1A, 162 d) + SB1–SB3 (HI-1B, 80 d). Split: coordinator truth 1, shuffles 2–3, fakes1, real; worker B
fakes2 + shuffle1; worker C fakes3.
- shuffle2: 73,567 peaks, 3,805 chains, 360 with ≥ 3 independent windows, **1 good orbit** (the same chunk-E chain
  as in the A–F preview: JD 2454936.6–40.3, n_ind 5, rms 0.58 px); stage 2: 960 pairs tested, 0 accepted, **0 confirmed**.
- shuffle3: 71,432 peaks, 3,542 chains, 300 with ≥ 3 independent windows, **0 good orbits**, 0 confirmed.
- Pre-registered rule: mean of shuffles 2–3 = 0.5 stage-1 false alarms per season (≤ 1) → **n_ind ≥ 3 stands**.
  Real mode is run only now, with this threshold.

### Bug found in the first real-mode stage 1: HI-1B star drift was wrong (all analysis modes rerun)
- First real-mode stage 1 (nine chunks, n_ind ≥ 3): 97 good-orbit single-pass detections against 0–1 in shuffles
  2–3. **93 of the 97 were HI-1B**, nearly all moving at (1.40 ± 0.07, 0.00 ± 0.05) px/frame, which is close to a
  star drift, but not to HI-1B's configured one (1.17, 0.13).
- HI-1B's drift had been measured from the WCS of a single pair of frames. Measured now from every frame
  (1-day baselines, region centre, medians in 9-day bins): **HI-1B 1.31 → 1.41 px/frame over Dec 10 – Feb 28** (v ≈
  0.01–0.02); HI-1A 1.447 → 1.478 over Dec 10 – May 20 (configured 1.43, within tolerance but also drifting).
  Uniform over each region to ±0.03 px/frame.
- Effect: the peak-level (0.3 px/frame) and chain-level (0.15 px/frame) sidereal vetoes, as pre-registered, were
  checking HI-1B against the wrong rate, so HI-1B star residuals passed. As NOTES says earlier, these are coherent
  only in time order, so the shuffles could not show them. Star subtraction itself aligns frames with the per-frame
  WCS and was not affected; nor were the prep, stacking or fake injection.
- Fix: per-spacecraft (JD, u, v) table in `SCCONF[sc]["sid_table"]`; both vetoes (and `vet.py`) use the drift
  interpolated at the peak's / chain's time (`link.sid_at`). Tolerances unchanged.
- Check on the 97: 87 of the 93 HI-1B anchors are now chain-level sidereal; 10 remain (6 HI-1B, 4 HI-1A).
- This changes linking for every mode (the peak-level veto acts before linking), so **truth, shuffles 1–3,
  fakes 1–3 and real are all rerun** with the fix, and the threshold rule is re-applied to the new shuffles 2–3
  before the new real-mode run. The first real-mode results are discarded.
- Rerun with the fix: shuffle2 1 good orbit (the same chunk-E chain), 970 pairs tested in stage 2, 0 confirmed;
  shuffle3 0 good orbits. Mean 0.5 per season → **n_ind ≥ 3 stands**. Real mode rerun only now.

## 2026-12-12 — Hidden fakes scored (nine chunks, after the drift fix)
- Shuffle1 (worker B, with the fix): 0 good orbits. Stage-1 false alarms per season: shuffles 1/2/3 = 0/1/0; none
  confirmed in stage 2.
- Stage 2 on fakes: fakes1 158 confirmed (1,639 anchors), fakes2 137, fakes3 139.
- **Size limit (definition as fixed above; hidden fakes, full orbit prior, n = 600):** confirmed (≥ 3 other passes):
  ε_max 0.96 [0.94, 0.97], **D50 4.54 km [4.44, 4.65], D90 5.23 km [4.94, 5.55], ε(5.7 km) 0.94 [0.92, 0.96]**.
  Stage 1 only (one pass): D50 4.26, D90 5.36. For a ≥ 0.10 AU: confirmed D50 4.35, D90 4.69 [4.62, 4.77],
  ε(5.7 km) 0.99. Brackets are bootstrap 16–84 %.
- The a ≥ 0.10 confirmed fit runs to the k cap (30) in every resample: the efficiency is a step between the 4–5 and
  5–6 km bins, and the D90 interval there reflects only the bin edges, not the true uncertainty (it is quoted as is).
- Innermost orbits limit the search: hidden fakes with D ≥ 6 km are confirmed at 0.89 for a 0.07–0.10 AU and 0.94–1.00
  beyond. All hidden fakes have ≥ 4 passes through a field during the season, so pass count is not the limit; their
  short, fast passes close to the Sun (bright background, fewer independent windows) are.
- Hidden and visible fakes agree (visible: confirmed 0.51 at 4–5 km vs 0.43 hidden; 0.93 vs 0.80 at 5–6 km). The
  visible 6–8 km dip (0.77) is small-number scatter (31 fakes).

## 2026-12-12 — Vetting the five real stage-1 detections (stage 2 part 2/3 done here: 1 anchor, 6,872 pairs, 0 accepted)
- **Known objects, deeper than the veto list.** JPL sb_ident (two-pass, numerical orbits; observer = STEREO-A/B
  heliocentric ICRF state from Horizons; 3°×3° box, V ≤ 18) at each detection's strongest window: nothing within
  11 px of any of them (`results/analysis/real_sbident.json`). Nearest: 2081 → 36 px, 155 → 30 px (769 Tatjana,
  V 14.5; offset grows 22 → 38 px over the day, so not it), 235 → 13.5 px (2459 Spellmann, V 17.1), 267 → 11.3 px
  (7889 1994 LX, V 16.8) and 12.4 px (983 Gunila, V 15.7), 1390 → 18.8 px (V 17.8).
- **Brightness check.** S/N of real-mode peaks attributed to known asteroids vs Horizons V
  (`results/analysis/real_known_snr_vs_V.csv`): median S/N 11 at V 12.5–13 (HI-1A), 10 at V 12–13 (HI-1B); peaks
  "attributed" to objects fainter than V ≈ 14 have S/N 6 whatever V is (chance coincidences inside the veto radius).
  The detections' strongest windows (S/N 7–12) therefore correspond to V ≈ 12.5–14. Any asteroid that bright is
  catalogued, and sb_ident lists none: they are not unknown main-belt asteroids.
- **Images** (`results/figures/candidates/real_c*_<chunk>.png`, half-day stacks along each peak's own track,
  S/N units; the "S/N 0.0" row labels are a display bug: the requests carry no S/N):
  - 235 (E) and 267 (E): clusters of blobs and short streaks that change from window to window; the field is the
    Galactic plane near the anticentre (late April). Star-subtraction residuals in a crowded field.
  - 1390 (C): a vertical +/− pair in the first window next to the bright inner corona (x ≈ 930 of 1024), faint
    blobs after; one sub-window masked. Artefact.
  - 155 (SB3): a pair of blobs ~9 px apart with dark lobes, in all five windows, moving steadily at 1.05 px/frame
    (stars 1.39). Checked in 50 raw Level-2 frames (2009-02-05 16:09 → 02-07 00:49, `data/raw/sb3_check`): the two
    blobs are **a pair of bright stars** (RA/Dec from the frame WCS constant to 0.02° over 33 h; together ~50 DN/s,
    V ≈ 7). The detection's fitted track slides across them (`results/figures/candidates/real_c155_raw_check.png`):
    the stacks picked up their subtraction residuals at 0.36 px/frame off the star rate, just outside the peak-level
    (0.3) and chain-level (0.15) sidereal tolerances. (A first look along the fitted track alone suggested a
    transient V ≈ 7 source; frame-by-frame centroids showed the drift relative to the track, i.e. stars.)
  - 2081 (SB2): a sharp vertical stripe through every window. Checked in 29 raw Level-2 frames (2009-01-26 12:09 →
    01-27 06:49, downloaded to `data/raw/sb2_check`): shifted along 2081's track they show a **curved arc ~250 px
    long**, concave towards Venus (V −4.5, just outside the region), moving at −1.87 px/frame while Venus moves at
    +1.67. The point-source filter picked up the arc's vertical apex. A reflection ghost of Venus, not an object
    (`results/figures/candidates/real_c2081_venus_ghost.png`).
- Free (unconstrained) orbit fits: 267 and 1390 give sungrazer-like q < 0.06 AU, but over 1–3 days from one
  spacecraft these fits are unconstrained (e up to 0.89); none of the five is near a catalogued sungrazer.
- All five lie at the edge of the fit prior (e = 0.50 for 267, 1390, 2081; a = 0.35 for 155, 235) or are retrograde
  (155, 267), which also argues against real vulcanoids. The pre-registered decision is stage 2.

## 2026-12-12 — Real-mode stage 2 complete: nothing confirmed
- Split three ways (worker B part 0, worker C part 1, here part 2), merged with `analyse.py merge2 real 3`.
- Pairs tested per detection (other-pass chains inside each detection's predicted region): 155 8,127; 235 7,763;
  267 6,872; 1390 5,163; 2081 8,283 (36,208 in all). **Accepted 0, confirmed 0.** None reappears on any other pass.
- Final `real_vet.json` (with the merged stage 2): all five fail "reappears in 0 other passes (need 3)".
- Verdict: null result. The size limit is the one scored on the hidden fakes above (D90 5.2 km). README.md written.

## 2026-12-12 — Second HI-1A year (2009-12-10 → 2010-12-08): plan fixed before any year-2 data are processed
Asked for: add more HI-1A years; scope agreed: one more year, then decide. Written before any year-2 frame was
preprocessed or stacked.
- **Data.** HI-1A Level-2 `h1A_br11`, 13 chunks Y01–Y13 of 28-day cores from 2009-12-10 to 2010-12-08 (frames core
  ± 1 day; `run_chunk.CHUNKS`). Availability probe: 36 frames/day in 2009–2010. Geometry check on raw headers: Sun at
  (1225.2, 519.4) px on 2008-12-10, (1224.3, 519.5) on 2009-05-20, (1225.7, 519.6) on 2009-12-09; plate scale 71.93″/px
  on all three. So the stacking region, Sun position and velocity grids are unchanged.
- **Same pipeline and parameters**: preprocessing, track library, stacking, S/N store, linking tolerances, stage-1 and
  stage-2 criteria, LOO 2 px, fit priors. Only season-dependent inputs change (`vulcan.SEASONS`, chunks Y* → season
  2010): observer tables over 2009-12-05 → 2010-12-13; sungrazers with perihelion 2009-12-01 → 2010-12-15 (NRL
  tables 2009, 2010); SBDB comets with q < 1.3 AU and perihelion 2009-06 → 2011-06; the star-drift table
  (`sid_table`) extended with year-2 entries measured from the year-2 WCS by the same method (9-day bins of 1-day
  baselines); outputs in `results/analysis/y2010/` and `results/figures/y2010/`.
- **Fakes.** The same 1,200 fakes (`fakes/fakes.csv`: fixed orbits, propagated to each frame) with the same hidden
  flags. Injection ZP 11.27 unless the known-asteroid check (`scripts/zp_check.py`, same method, on 2009-12-12 → 12-15
  and 2009-12-29 → 2010-01-01, the base season's days one year on; base: 11.51 and 11.42) shows HI-1A has lost more
  than 0.1 mag; then the year-2 ZP is lowered by the measured loss (fainter fakes: conservative). A gain keeps 11.27.
- **False alarms and threshold.** One shuffled stack per chunk (shuffle2's seeds; shuffles 1 and 3 are not run, for
  time). Keep n_ind ≥ 3 if the year-2 shuffle gives ≤ 2 stage-1 false alarms (the base season allowed ≤ 1 per ~162
  days; 2 per 364 days is the same rate); otherwise the smallest n_ind with ≤ 2. Real-mode year-2 detections are not
  looked at before this is fixed.
- **Linking.** Within year 2 only: a year-2 candidate needs ≥ 3 other year-2 passes, as before. Base-season and
  year-2 detections are not linked to each other.
- **Scoring.** (a) Year 2 alone: `summary.py` (VULCAN_SEASON=2010), same fit and bootstrap. (b) Combined: a hidden fake
  counts as confirmed if it is confirmed in either season (`scripts/combine.py 2009 2010`), same fit; the headline is
  the combined confirmed D90 (all a), with D50 and ε(5.7 km). Base-season numbers stay in the report as they are.
- **Disk.** Raw frames of a chunk are deleted once all its modes are preprocessed (`VULCAN_DROP_RAW=1`), prepared fake
  frames once stacked; base-season raw HI-1A/B frames here are deleted (re-downloadable). Real prepared frames are
  kept for cutouts.
- **Split.** Here Y01–Y05; worker B Y06–Y09; worker C Y10–Y13 (one chunk at a time, the next chunk's download
  overlapping the current run).
- Code: season config in `vulcan/__init__.py`; `link.Ctx`/`Known`, `sungrazers.py`, `known_objects.py`,
  `analyse.py`, `summary.py` (also writes per-fake outcomes `fake_outcomes.json`), `vet.py` made season-aware;
  base-season `summary.py` re-run after the change: `summary.json` and `efficiency.png` unchanged byte for byte.
- **Sungrazers, 2010** (`sungrazers.py A 2010`): 190 in the NRL tables with perihelion 2009-12-01 → 2010-12-15. 107
  rows link an MPEC; for the others the elements now come from the comet's MPC object page (checked on C/2009 X7:
  identical to its MPEC). Orbits for 173; the 17 without are unconfirmed, undesignated "C/2010 ??" (perihelia
  2010-06-17 … 12-04). Any year-2 candidate near one of those dates gets checked by hand against them.
- **Year-2 photometry** (`zp_check.py hi1a Y01 …`, logs `results/calib/zp_y2010{a,b}_hi1a.log`; same code, same
  calendar days one year on):

  | days | 2008-09 (base) | 2009-10 (year 2) | loss |
  |---|---|---|---|
  | 12-12 → 12-15 | 11.51 (9 objects) | 11.33 (7, sd 0.25, sem 0.10) | 0.17 |
  | 12-29 → 01-01 | 11.42 (6) | 11.25 (10, sd 0.27, sem 0.09) | 0.17 |

  HI-1A gives 0.17 mag less signal for the same V (about 1.7σ combined; it could partly be noise, but the rule fixed
  above says lower the ZP when the loss is > 0.1 mag). Year-2 injection ZP = 11.27 − 0.17 = **11.10**
  (`SEASONS["2010"]["zp"]`, used by `preprocess.ZP` when VULCAN_SEASON=2010). PSF width unchanged (moment sigma 1.09–
  1.26 px vs 1.10–1.13). Fixed before any year-2 fake was injected.
- **Year-2 run log** (2026-12-12/13). Chunks take 2 h 20 min – 3 h each (lib, 4 preps, 5 stacks).
  - Worker B's container was reclaimed twice while its session was idle (no tracked task running), killing Y07 during
    stacking (~00:34 and ~02:30); about 4 h lost. Fix: B now runs each pipeline stage itself as a harness-tracked
    background task (each < 2 h), not a detached process; cached stages are skipped on resume (stack modes restart
    from window 0). No result changed: a killed mode leaves no `windows_<mode>.csv` and is rerun whole.
  - Warnings in every chunk: `run_chunk.py:156` float16 overflow when storing per-frame S/N (a few hundred pixels per
    day of saturated spots become ±inf; base chunk A had the same), and `align.py` All-NaN slices. Harmless: the
    stacker clips each frame's S/N to ±4 first. New in Y07 only: `run_chunk.py:260` "invalid value in subtract" (7
    windows), where a pixel is inf in more than half a window's frames, so inf − inf = NaN. Also harmless:
    `stack.track_max` keeps a track only if `acc > best`, so NaN tracks are skipped; no NaN in any Y07 output.
  - Shuffle2 peak counts (S/N ≥ 6, median per window): Y01 62, Y02 6, Y03 6, Y06 15, Y07 68, Y10 21, Y11 34, Y12 24;
    base A 50, B 10, C 2, D 8, E 33, F 14. Y01 and Y07 are as busy as base chunk A (Y01 is the same sky as A, one
    year on). The pre-registered threshold rule handles this; fakes measure the efficiency there.
  - Y08 (2010-06-24 → 07-21) is the busiest chunk in either season: median 140 shuffle2 peaks per window at
    S/N ≥ 6, n_ge_8 sum 2882 (Y01 1124). High through the whole chunk, not one bad day, so likely dense star fields
    (HI-1A's field crosses the Milky Way near the anticentre in June–July, as it nears the galactic centre in
    December for chunk A). `:260` invalid-subtract warning also seen in Y08 (5 windows); all windows ok.
  - Y05 (2010-04 → 05) has 4 windows marked "too few frames" (a data gap), 108 ok; shuffle2 median 28 peaks.
  - Deviation, for the record: the Y05 completeness check printed the median peak count per window for every mode,
    real included (real 210 vs shuffle2 28 at S/N ≥ 6). Only this one aggregate number was seen, no candidate or
    position. Real stacks always have more peaks than shuffles (star residuals stack coherently only in time
    order; the sidereal veto removes them later), and nothing was tuned on it. Later checks skip real mode.

## 2026-12-13 — Year-2 analysis (HI-1A, Y01–Y13)

- Star-drift table extended with Y01–Y13 (`scripts/drift_table.py`): 1.447 → 1.480 → 1.447 px/frame over the year,
  matching the base season at the same dates. Known objects computed for all 13 chunks.
- `analyse.py`: `VULCAN_PART=i/n` now also splits fake-set stage 2, by fake id (each fake's anchors stay in one
  part, so results equal an unsplit run). Needed to keep each worker task under 2 h.
- **Threshold fixed (09:59 UTC, before any real-mode stage-1/2 run):** shuffle2, 13 chunks: 208,778 peaks, 117,409
  kept (sidereal 6,640, known 86,621), 13,713 chains, 2,014 with n_ind ≥ 3, **1 with a good orbit**. That is ≤ 2
  (`fa_max`), so the pre-registered rule keeps **n_ind ≥ 3**, as in the base season. Stage 2 on shuffle2: 1
  anchor, 1,960 pairs tested, 0 accepted, **0 confirmed**.
- The known-object veto removes 41% of shuffle2 peaks (base season 33%). Almost all are planet residuals: Mercury
  30,497, Venus 23,436, Mars 17,920, Jupiter 8,941, Saturn 4,179; asteroids ≤ 104 each. Fakes near planets are
  lost to the same veto, so the efficiency includes this.
- Fake sets: set 1 here, set 2 on worker C, set 3 on worker B (truth, stage 1, stage 2 in two parts, merge).
- Fake sets 2 (worker C) and 3 (worker B) done with d2156c2: stage 1 good orbits 2,336 / 2,384; stage 2 confirmed
  139 / 139 fakes. Set 1 here: stage 1 good orbits 2,426.
- **Real stage 1 (after the threshold was fixed):** 494,942 peaks, 263,305 kept, 48,514 chains, 7,519 with
  n_ind ≥ 3, **50 good-orbit anchors** (base season 5; shuffle2 1). Most are slow (0.3–0.5 px/frame) and fall in
  2010-06-16 → 07-27 (Y07/Y08, the Milky Way crossing).
- **Stage-2 cost problem.** 25,203 "other" chains (n_ind ≥ 2, not sidereal); each anchor's coarse cloud passes
  1,000–21,000 of them, ~1.1 CPU-s per pairwise fit: ~130–180 CPU-h in total, too long for the planned split. The
  coarse cut cannot be tightened safely: in base-season visible fakes, accepted pairs reach 149.8 px of the 150 px
  limit. Asked the user whether to run it on 3 sessions (~11–15 h) or add sessions.
- `analyse.py` stage 2 made resumable for real/shuffle runs: per-anchor cache (candidate list, every pairwise fit,
  finished record) in `y2010/s2cache/`, `VULCAN_DEADLINE_S` (clean stop, exit 3), cost-balanced parts from
  `<mode>_s2cost.json`, `VULCAN_NPROC`. Checks: shuffle2 stopped at 485 s and resumed gives the identical record
  (1,960 links, same ok/rms); fakes3 part 0 rerun on worker B with the new code is identical record by record (90
  records). A name clash in the first version (`byid`) crashed fakes1 stage 2 after the first confirmed fake; fixed
  (7c36e82) before any result was kept.
- Fake set 1 stage 2 (here, after the fix): 147 fakes confirmed. Sets 2/3: 139/139.
- **Year-2 scoring (hidden fakes; `summary.py`, VULCAN_SEASON=2010):** stage-1 threshold n_ind ≥ 3 (shuffle2: 1
  at n ≥ 3, 0 at n ≥ 5; 0 confirmed). Confirmed, all a: ε_max 0.98 [0.97, 0.99], D50 4.84 [4.73, 4.94], D90 5.47
  [5.15, 5.68], ε(5.7) 0.94 [0.91, 0.97]. Slightly less sensitive than the base season (D50 4.54), as expected
  from the 0.17 mag lower response.
- **Combined (pre-registered headline: `combine.py 2009 2010`, confirmed, all a):** ε_max 0.98 [0.97, 0.99], D50
  4.59 [4.48, 4.69], **D90 5.32 [4.96, 5.55]**, ε(5.7) 0.95 [0.92, 0.97]. Base season alone: ε_max 0.96, D50
  4.54, D90 5.23 [4.94, 5.55], ε(5.7) 0.94.
  - The combined D90 is 0.09 km larger even though no fake does worse (a fake counts if found in either season).
    The fit's plateau rose (0.96 → 0.98), and with the 4–5 km bin unchanged the 3-parameter curve is a little
    shallower, so it crosses 0.9 later. The two intervals are nearly the same. The headline stays as defined.
  - Per fake: year 2 confirms 4 hidden fakes the base season missed, all large (7.1–17.6 km), 3 of them at
    a < 0.082 AU. It misses 9 near-threshold fakes (4.1–5.2 km) the base season confirmed. So year 2 fills in
    geometry gaps at large D but does not move the threshold.
- **Real stage 2, year 2 (split 3 ways by pair count; part 0 here, 1 on B, 2 on C; started ~01:00 UTC 2026-12-24):**
  - The 17.5 h estimate was wrong. `s2_cost.py` timed fits in one process, where the parallel numba kernel
    (`fastorb.apparent`, used for > 64 orbits) quietly ran on all 4 cores. Measured in production at 4 workers:
    about 1.9 CPU-s per pair, 7–8k pairs/h per machine, so about 28–30 h per part (finish ~05:00–08:00 UTC
    2026-12-25).
  - Part 0 was restarted twice at checkpoints (03:17, 03:36): first with OPENBLAS_NUM_THREADS=1 (no effect; the
    extra threads are numba's), then with NUMBA_NUM_THREADS=1 to stop 16 threads competing for 4 cores. No clear
    speed change within the scatter of per-anchor fit cost. Results are unaffected (the serial and parallel
    kernels are bit-identical; resume was validated on shuffle2).
  - The corrected runtime is over 24 h, so the user was asked (brief's rule). The user chose to keep running
    (2026-12-24 ~07:50 UTC). Progress at 07:44: part 0 24.5%, part 1 (B) 14.8%, part 2 (C) 19.1%. B was at
    load ~9 on 4 cores (same numba oversubscription); B and C switch to NUMBA_NUM_THREADS=1 at their next resume.
  - 11:37 UTC: part 0 39.6% (~8,800 pairs/h), B 25.4% (~6,100/h even after the thread change; it also restarts
    every ~1.8 h), C 32.5% (~7,900/h). Projected: part 0 ~03:00, C ~05:00, B ~13:00 UTC 2026-12-25.
    Added `VULCAN_ORDER=desc` to analyse.py stage 2: the same part's anchors, costliest first. Plan: when part 0
    ends, run part 1 here from its costly end; B copies the finished per-anchor caches (`rec` set) from this
    branch at each resume and skips them. Records are per anchor (LOO too), so the merged result is unchanged.
  - 17:28 UTC: part 0 63.2%, B 40.5% (~5,600/h), C 57.6% (~11,000/h). Added `VULCAN_ONLY=<ids>` (helper runs
    take just those anchors of a part). Part 1's remaining anchors split: B 673, 5892, 1691, 509; C (after part 2)
    6878, 3570; here (after part 0) 2189. The full part1of3 is then assembled here by rerunning part 1 with every
    anchor's finished cache in place (records are read from cache, LOO reapplied).
  - 21:30 UTC, at the user's question, the finished stage-2 records were inspected (41 of 50 anchors; the
    threshold and all rules were fixed on 2026-12-13, nothing was changed). None reaches 3 geometric passes in
    the joint fit, so none goes to the LOO test. Three anchors had >= 3 pairwise gap-passes (1339: 6, 6080: 5,
    7239: 3), but the joint fit keeps only 1 pass for each. Long single-pass tracklets 3 (2010-07-12, 7.8 d,
    n_ind 15) and 7 (2010-07-19, 7.0 d, n_ind 14) link to no other pass; they will be vetted (sungrazers).
  - 2026-12-25 00:51 UTC: B finished its 4 helper-split anchors ("anchors 4, tested pairs 79150, accepted 2,
    confirmed 0"; caches at b5a546b on its branch). Anchor 3570 moved from C to B; C takes only 6878 after part 2.
  - Part 0 finished 00:51 UTC: "real: anchors 17, tested pairs 219031, accepted 11, confirmed 0 [76548 s]".
    Committed as real_stage2_part0of3.pkl.gz. Helper for part-1 anchor 2189 started here at 00:52.
  - Part 2 finished on C at 01:00 UTC: "real: anchors 17, tested pairs 218911, accepted 24, confirmed 0 [5732 s]"
    (C's last run). Pulled from C (4735bb0). C then started part-1 anchor 6878.
  - Part 1 finished from its pieces: helper 2189 here (02:54 UTC, 22,849 pairs, 0 accepted), 3570 on B (21,394, 0),
    6878 on C (03:20 UTC, 24,141, 2 accepted). All 16 part-1 caches were copied here and checked (`rec` set, fit
    count = pair count), and part 1 was assembled from cache: "real: anchors 16, tested pairs 218383, accepted 5,
    confirmed 0".
- **Year-2 real stage 2 result: `merge2 real 3` → 50 anchors, 656,325 pairs tested, 40 accepted pairwise,
  0 confirmed.** No anchor reaches 3 geometric passes in the joint fit, so none goes to the LOO test.

## 2026-12-25 — Vetting the year-2 detections

`vet.py real Y01,…,Y13` covers all 50 stage-1 detections. All fail the brief's rule (≥ 3 other passes). Two checks
were added to `vet.py`. Both are for explaining candidates only; no veto or threshold changed.
- **Planet ghosts.** In June–July 2010 the HI-1A field held Venus (V −4.0), Jupiter (−2.9), Mercury (to −1.5),
  Mars (1.5) and Saturn (0.9) at once. The test: for each planet with median V ≤ 3, measure the track's offset
  from the planet's point reflection through the image centre (511.5, 511.5) and from the planet itself, as a
  mean and a scatter over the track's peaks.
  - **1339, 3 and 7 are a Venus ghost.** They sit 6, 4 and 19 px from the reflected Venus, with scatter 3.4, 4.9
    and 3.7 px. The reflection centres fitted from the tracks are (515, 511), (510, 510) and (502, 509).
  - 3 and 7 are one crossing of 2010-07-12 → 07-26, split at a gap; it is the strongest year-2 detection (n_ind 15
    and 14).
  - The ghost moves opposite to Venus at Venus's speed (Venus −0.30 px/frame in x, the track +0.28). Ghost
    criterion: offset < 25 px and scatter < 8 px. Only these three meet it.
  - Three more (208, 259, 1691; July) keep a fixed offset of about 170 px from Mars, with scatter < 5 px, while
    moving. They are noted as likely Mars artefacts but not failed on it.
  - Base season: no detection meets either test. 2081's Venus ghost there is a different, arc-shaped reflection,
    found in the raw frames.
- **Periodic comets missing from the known tables.** `known_objects.py` selects comets by SBDB's `tp`. For a
  periodic comet, `tp` is the perihelion of the current (2020s) orbit, so earlier apparitions inside a season were
  not picked up: 2P/Encke (perihelion 2010-08-06), 141P, 169P, P/1999 J6 (SOHO), 210P/Christensen (2009-01), 67P,
  and others.
  - `scripts/periodic_comets.py` lists them (q < 1.3 AU, P < 30 yr, a perihelion within 120 d of the span) and
    fetches Horizons positions for that apparition (`CAP<year`) from STEREO-A/-B. That gives 34 comets for 2010 and
    18 for 2009 (`results/known/periodic_*.npz`).
  - `vet.py` adds them to its nearest-known check only. The stage-1 vetoes are left as pre-registered: a missed
    comet can only add peaks, not remove fakes.
  - Encke entered the field only in late August 2010, at V 16–17; the nearest candidate (2046, Sep 1) is 237 px
    from it. No candidate is within 10 px of any of these comets. The nearest is 384P at 25 px from 4228, but at V 24.7, far too faint.
  - The base-season vet is unchanged with these added.
- **Sungrazers.** 4228 (2010-05-28/29) moves toward the Sun at 2.5 px/frame. Its orbit fits are retrograde
  (vulcanoid range i = 160°; free fit q = 0.035 AU, i = 140°, close to the Kreutz i ≈ 144°). Kreutz comets
  C/2010 K9–K12 reached perihelion May 28 – Jun 1 (SOHO C2), but none of the 173 sungrazer orbits comes within
  570 px of it.
  - As a test, every year-2 sungrazer orbit was refitted with its perihelion time free. The best is 60 px rms off,
    so 4228 is sungrazer-like but not identified.
  - 6080 and 7239 match no sungrazer either: 534 px and 480 px to the nearest, and family templates are 135–310 px
    rms off.
- **Images.** Cutouts for the five best (1339, 4228, 6080, 7239, 3, and the other-pass chains that 1339, 4228,
  6080 and 7239 linked to) are made on the machine that holds each chunk's prepared frames: Y05 here, Y07/Y08 on
  B, Y11 on C. `vet.py` now passes each peak's S/N to `cutouts.py`, which fixes the "S/N 0.0" labels.
- **Planet columns.** HI has no shutter, so a bright object smears along its CCD column during readout. A third
  test compares the track's x with the planet's x (planets with V ≤ 4).
  - 4228 runs along Mercury's column (mean |dx| 0.6 px, scatter 0.8 px, 369 px from Mercury). That explains it
    better than a sungrazer; its stacks show a sharp vertical stripe.
  - 6878 also follows Mercury's column (0.3 ± 0.5 px); 222 and 352 follow Mars's (1.4 ± 3.0, 1.9 ± 3.9 px).
  - Rule: |mean dx| < 3 px and scatter < 4 px. The base season has none.
  - In all, 7 of the 50 year-2 detections are tied to a planet: the Venus ghost (1339, 3, 7) and planet columns
    (4228, 6878, 222, 352). Three more (208, 259, 352) keep a fixed offset from Mars.
- **Correction.** The entry above said the June–July 2010 detections fall in "the Milky Way crossing". That is
  wrong.
  - The HI-1A field's galactic latitude, from STEREO-A's position (Sun direction plus 4–24° east): +46 to +60° from
    June 1 to July 25, 2010.
  - The field crosses the Milky Way around April 1–15 (anticentre; base season the same) and mid-September 2010
    (centre).
  - So the June–July excess (31 of 50 between Jun 16 and Jul 31) coincides with Venus, Mars, Jupiter, Saturn and
    Mercury in or beside the field, not with star crowding. 7239 (Apr 21–23) and 6080 (Sep 18–19) do fall in or
    just after the crossings.
- **Report.** README updated for both seasons: the verdict, the combined headline limit (D90 5.32 km, as
  pre-registered), a per-season detection-rate table, and a year-2 candidates section. That section has the five
  best by the vet ranking (1339, 4228, 6080, 7239, 3), with track stacks (`top5_stacks.png`) and the Venus-ghost
  and Mercury-column plots (`planet_tests.png`, `scripts/y2010_figures.py`).
  - The merged `y2010/real_stage2.pkl` (95 MB) is not in git. It is the concatenation of the three committed
    `real_stage2_part*of3.pkl.gz` (`analyse.py merge2 real 3`).
  - Base-season cutouts still carry the "S/N 0.0" labels: those chunks' prepared frames are no longer on any
    machine, and the README says so.

## 2026-12-25 — Stopped after two seasons
The user chose to stop here rather than add a third HI-1A year. Final result: no vulcanoid. Headline limit
(both seasons, pre-registered): D90 5.32 km [4.96, 5.55], ε(5.7 km) 0.95, D50 4.59 km (albedo 0.05).
