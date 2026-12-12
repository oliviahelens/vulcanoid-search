# Vulcanoid search in STEREO HI-1 images, December 2008 – May 2009

## Verdict

**No vulcanoid was found.** This project searched 162 days of STEREO-A HI-1 images and 80 days of STEREO-B HI-1 images,
about 8,700 frames, by stacking them along about a million trial vulcanoid orbits.
- Five faint single-pass detections came out. None reappeared on any other pass, and none is a real object:
  - two are leftovers of bright stars;
  - one is a reflection ghost of Venus;
  - two are residual clutter in crowded or bright parts of the field.
- The same pipeline found no false alarms that passed the full test in three time-shuffled control runs.

**Size limit.** This assumes albedo 0.05, Mercury's phase curve and orbits with a = 0.07–0.21 AU, e ≤ 0.15,
i ≤ 15°.
- Any vulcanoid **5.2 km across or larger** would have been found with at least 90 % probability (16–84 % range
  4.9–5.6 km).
- One **5.7 km across**, the size limit of Steffl et al. 2013, would have been found with probability **94 %**
  (92–96 %).
- Half of all vulcanoids **4.5 km** across would have been found.

**Compared with Steffl et al. 2013 (5.7 km):** this limit is somewhat tighter, about 9 % smaller in diameter, or
0.2 mag fainter. It is not a large step.
- The two limits are defined differently. Steffl et al.'s 5.7 km is a 3σ by-eye limit. Mine is the size at which
  90 % of hidden synthetic vulcanoids passed the whole pipeline, including the multi-pass confirmation.
- The diameter scales as albedo^−½: 3.7 km for albedo 0.10, 6.8 km for 0.03.

All numbers below were measured on the hidden half of 1,200 synthetic vulcanoids. They were injected into the raw
images and never looked at while the pipeline was designed.

## Detection rate vs. diameter (hidden fakes only)

| Diameter (km) | Hidden fakes | Found once (stage 1) | Confirmed (≥ 3 other passes) |
|---|---|---|---|
| 0.5–1 | 98 | 0 (0%) | 0 (0%) |
| 1–2 | 117 | 0 (0%) | 0 (0%) |
| 2–3 | 75 | 0 (0%) | 0 (0%) |
| 3–4 | 48 | 5 (10%) | 0 (0%) |
| 4–5 | 44 | 27 (61%) | 19 (43%) |
| 5–6 | 25 | 20 (80%) | 20 (80%) |
| 6–8 | 45 | 44 (98%) | 44 (98%) |
| 8–10 | 25 | 23 (92%) | 22 (88%) |
| 10–14 | 54 | 52 (96%) | 52 (96%) |
| 14–20 | 69 | 69 (100%) | 68 (99%) |

![Detection efficiency](results/figures/efficiency.png)

Fitted curve and how the limit is defined (fixed in `NOTES.md` before the hidden fakes were scored):
- The confirmed fraction is fitted with ε(D) = ε_max / (1 + (D/D50)^−k), by maximum likelihood on all 600 hidden
  fakes.
- Ranges are bootstrap 16–84 %.
- Results: ε_max = 0.96 (0.94–0.97); D50 = 4.54 km (4.44–4.65); D90 = 5.23 km (4.94–5.55); ε(5.7 km) = 0.94
  (0.92–0.96).
- For a ≥ 0.10 AU only: D90 = 4.7 km and ε(5.7 km) = 0.99. That fit is a sharp step, so its error range is too
  narrow to mean much.

The innermost orbits are hardest:
- Hidden fakes of 6 km and up are confirmed 89 % of the time (50 of 56) at a = 0.07–0.10 AU, and 94–100 %
  beyond that.
- Close to the Sun, the passes are short and fast and sit against the brightest corona.
- Every hidden fake crossed a camera's field at least 4 times during the season, so the number of passes was not
  the limit.

False alarms come from the same pipeline run on the frames in shuffled time order. Shuffling destroys real moving
objects but keeps noise, warm pixels and streamers.
- Single-pass false alarms per season: 0, 1 and 0 in shuffles 1, 2 and 3.
- None passed the multi-pass test.
- The threshold rule was fixed in advance: keep "≥ 3 independent half-day windows" unless shuffles 2–3 average
  more than one false alarm per season. Shuffle 1 was used to design the cuts. The rule kept 3.

## The five candidates

These are every real-data detection that passed the single-pass stage (stage 1); there were five. The brief's
test then needs each to reappear at predicted positions on 3 or more other passes that were not used to fit its
orbit.

**None reappeared on any other pass**, so all five fail.
- The multi-pass test checked 5,163–8,283 chains from other passes against each detection (36,208 pairs in
  all). Not one fitted a common orbit with it.
- Each was also checked for every look-alike the brief names. The images are half-day stacks along each
  detection's own track, in S/N units from −3 to +6. Ignore the "S/N 0.0" row labels: that is a display bug.

| # | Camera, dates (2009) | Windows (independent) | Peak S/N | Motion (px/frame; stars ≈ 1.4) | Vulcanoid-range orbit fit | Other passes | What it is |
|---|---|---|---|---|---|---|---|
| 235 | A, Mar 29 – Apr 1 | 5 (4) | 11.7 | (1.14, −0.10) | a 0.35 (prior edge), e 0.40, i 17° | 0 | star-subtraction clutter, Milky Way field |
| 267 | A, Apr 14 – 17 | 6 (4) | 10.7 | (1.21, −0.26) | a 0.21, e 0.50 (prior edge), i 160° (retrograde) | 0 | star-subtraction clutter, Milky Way field |
| 155 | B, Feb 5 – 6 | 5 (3) | 11.9 | (1.05, 0.14) | a 0.35 (prior edge), e 0.35, i 167° (retrograde) | 0 | **a pair of bright stars** (checked in raw frames) |
| 1390 | A, Feb 2 – 4 | 4 (3) | 9.2 | (0.87, 0.04) | a 0.09, e 0.50 (prior edge), i 2° | 0 | artefact beside the bright inner corona |
| 2081 | B, Jan 26 – 27 | 4 (3) | 7.1 | (−1.90, −0.13) | a 0.22, e 0.50 (prior edge), i 14° | 0 | **reflection ghost of Venus** (checked in raw frames) |

Checks applied to all five:
- **Known asteroids and comets.** JPL's small-body identification service was run from each spacecraft's own
  position, using numerical orbits, down to V = 18 (`results/analysis/real_sbident.json`).
  - Nothing lies within 11 px of any detection. The nearest catalogued objects are 11–36 px away and too faint
    (V 14.5–17.8).
  - 267 passes within 5 px of 983 Gunila in one window. Gunila is V 15.7, too faint to give S/N 10.7, and its
    track is 12 px away on average.
  - Known asteroids of V ≈ 12.5–14 give these detections' S/N in this pipeline
    (`results/analysis/real_known_snr_vs_V.csv`). Every asteroid that bright is catalogued, so these are not
    unknown asteroids.
- **Sungrazing comets.** The 66 SOHO/STEREO sungrazers with perihelion in the season (MPC orbits) are vetoed in
  the pipeline. The nearest is 100–510 px away.
- **Planets.** Mercury is 300–1,100 px away. Venus is behind 2081, as a ghost (below).
- **Warm pixels.** All five move at 0.9–1.9 px/frame, so none is a stationary hot pixel.
- **Orbit plausibility.** All five fit only at the edge of the allowed orbit range, or only on a retrograde orbit.

### 235 and 267 (STEREO-A, chunk E)
![235](results/figures/candidates/real_c235_E.png)
![267](results/figures/candidates/real_c267_E.png)

In late March and April the HI-1A field crosses the Milky Way near the Galactic anticentre.
- Both detections are clusters of blobs and short streaks that change from window to window, not a steady point
  source.
- Their motion is 0.35–0.4 px/frame slower than the stars, about what star-subtraction residuals give.
- These two were judged from the processed images only.

### 155 (STEREO-B, chunk SB3): a pair of bright stars
![155](results/figures/candidates/real_c155_SB3.png)
![155 raw](results/figures/candidates/real_c155_raw_check.png)

The processed stacks show two blobs about 9 px apart in all five windows.
- I downloaded the 50 original frames and found two bright stars there (together V ≈ 7). Their sky position is
  constant to 0.02° over 33 h.
- The detection's fitted track slides across them. Their subtraction residuals were picked up at a speed
  0.36 px/frame off the star rate, just outside the tolerance of the star-motion veto.

### 1390 (STEREO-A, chunk C)
![1390](results/figures/candidates/real_c1390_C.png)

It sits at x ≈ 930–955 of 1024, next to the occulter, where the corona is brightest.
- The first window is a vertical bright/dark pair, and the later ones are faint noise blobs. One sub-window is
  masked.
- It is not a point source moving steadily.

### 2081 (STEREO-B, chunk SB2): a reflection ghost of Venus
![2081](results/figures/candidates/real_c2081_SB2.png)
![2081 raw](results/figures/candidates/real_c2081_venus_ghost.png)

Every stack shows a sharp vertical stripe.
- I shifted 29 original frames along the detection's track. They show a curved arc about 250 px long, concave
  toward Venus (V −4.5, just outside the search region). It moves at −1.9 px/frame while Venus moves at +1.7.
- The point-source filter picked up the vertical tip of the arc.

## What limited the search

1. **Depth of a single pass.** Nothing smaller than about 4 km was detected even once, at any orbit.
   - The stacks cover half a day (18 frames). A one-day stack would be √2 deeper, but vulcanoid tracks curve so
     much near the Sun that it would need far more than 10⁷ trial tracks per window, against 10⁶ for half a day.
   - Linking half-day detections into an orbit adds confirmation, not depth: each window must reach S/N 5 on its
     own.
   - This, more than anything else, sets the limit.
2. **Noise from star subtraction and the corona, not photon noise.**
   - Residuals of subtracted stars set the noise floor. That shows in the pilot's known-asteroid stacks, and in
     all five real detections.
   - Near the occulter the inner corona and streamers dominate. In late March–May the field crosses the Milky
     Way and is crowded with stars.
3. **Mercury and Venus.** The glare and ghosts of planets in or beside the field raise the noise:
   - in HI-1A, Mercury in late December–early January;
   - in HI-1B, Mercury and Venus in late January.

   They are masked identically in real data and fakes, so the detection rates include the loss.
4. **The innermost orbits (a < 0.10 AU):** short, fast passes against the brightest background (89 % vs 94–100 %
   for D ≥ 6 km).
5. **HI-1B is about 0.25 mag less sensitive than HI-1A** (measured on known asteroids in both cameras). Its fakes
   were injected with its own calibration. Its pointing also jitters more from frame to frame.
6. **The shuffled-time test cannot reproduce artefacts that stay coherent in time order**, such as star residuals
   or ghosts moving with a planet.
   - This is why the real data gave 5 single-pass detections against 0–1 per season in the shuffles.
   - The multi-pass requirement removes them, but it costs efficiency: a real vulcanoid must be seen at least 4
     times.
7. **One season.** Other years of HI-1 data (HI-1A from 2007 to today, HI-1B 2007–2014) would add independent
   chances to catch a rare object. Each 80-day season costs about 12 h of computing here. They would not make the limit
   deeper.

## How the search works

**Data.** STEREO SECCHI HI-1 Level-2 images (`*_24h1A_br11.fts` and `*_24h1B_br11.fts`).
- 40-minute cadence; each frame is the sum of 30 exposures; about 70″ pixels; a 20° field.
- Vulcanoids appear 4–13° from the Sun as seen from STEREO, so only the sunward half of each field was searched.
- STEREO-A: 2008-12-10 to 2009-05-20, 162 days, about 5,800 frames (chunks A–F).
- STEREO-B: 2008-12-10 to 2009-02-28, 80 days, about 2,900 frames (chunks SB1–SB3).

This covers Steffl et al.'s season (2008-12-08 to 2009-03-01, both spacecraft) and doubles it for STEREO-A.

**1. Clean each frame.**
1. **Stars.** For each 64-px tile, subtract the median of 7 frames taken 4–24 h earlier or later, warped onto this
   frame's star field. Stars drift about 1.4 px per frame across these Sun-fixed images, so an object moving
   differently survives.
2. **Smooth background and coronal streamers.** Subtract a 16-px block median, then a median along the Sun-radial
   direction.
3. **Masks.** Mask bright-star cores, planets and missing pixels.
4. **Noise and filter.** Convert to S/N with a noise model that includes star-subtraction residuals, through a
   filter matched to the point-spread function.

**2. Shift and stack.**
- Each half-day window (18 frames) is co-added along about 10⁶ trial vulcanoid tracks, curvature included. The
  tracks come from a Monte-Carlo library of orbits.
- Two levels: 4-hour sub-stacks along 570 straight-line velocities, then sums of three sub-stacks along each
  library track.
- Every local maximum with S/N ≥ 5 is kept. A new window starts every 6 h.

**3. Single pass ("stage 1").**
- Peaks are vetoed if they move like the stars (using the measured, time-dependent star drift of each camera) or
  match a known asteroid, comet, sungrazer or planet. Known positions are JPL Horizons positions as seen from each
  spacecraft.
- Peaks are then linked across windows into chains.
- A detection needs ≥ 3 independent half-day windows, a detection in the overlapping windows between them, and an
  orbit fit with rms < 0.6 px.

**4. Reappearance on 3+ other passes ("stage 2", the brief's rule).** For each stage-1 detection, a chain on
another pass from either spacecraft counts only if all three hold:
- it lies where that detection's possible orbits predict;
- one orbit fits it together with the detection and all other accepted passes;
- an orbit fitted without this pass predicts it within 2 px.

Passes are counted geometrically, so one long crossing cannot count twice. **Confirmed means 3 or more passes
besides the one used to find it.**

**5. Calibration.** 1,200 synthetic vulcanoids were added to the raw Level-2 frames before any background or star
removal. The whole pipeline was then run on them.
- Diameters 0.5–20 km, log-uniform; a 0.07–0.21 AU; e ≤ 0.15; i ≤ 15°.
- Albedo 0.05 and Mercury's phase curve.
- Each is trailed over the 30 exposures of every image.
- Each camera's own photometric zero point, measured on known asteroids.

Half were flagged hidden at creation and only scored at the end.

**6. False alarms and threshold.** Three time-shuffled runs, with the threshold rule fixed before any real-data
candidate was seen (above).

## What changed after real data were seen

**One bug was found through the real data.** The first real single-pass run gave 97 detections, 93 of them from
STEREO-B, all moving at about 1.40 px/frame.
- STEREO-B's star drift had been set from a single pair of frames, at 1.17 px/frame. The true value is
  1.31–1.41 px/frame, changing through the season. So the star-motion veto missed STEREO-B star residuals.
- Shuffles cannot reveal this, because star residuals are only coherent in time order.
- I measured the drift from every frame for both cameras and made it time-dependent.
- I then reran every analysis mode: truth, all three shuffles, all three fake sets, and real. The threshold rule
  was re-applied to the new shuffles before the new real run, and it gave the same threshold. The first real
  results were discarded.

The hidden fakes were scored only after this fix. Everything else was fixed before real candidates were seen; the
order of events is in `NOTES.md`.

## Prior art

Before starting I searched arXiv and the web, including ADS-indexed pages, for a shift-and-stack vulcanoid search
in STEREO data, and found none. ADS full text could not be queried directly. The closest is Steffl et al. 2013, a by-eye search of the same images. Details are in `NOTES.md`.

## Files

| What | Where |
|---|---|
| Log of what was tried and what failed | `NOTES.md` |
| Detection rates and limit fits | `results/analysis/summary.json`, `results/figures/efficiency.png` |
| Vetting of the five | `results/analysis/real_vet.json`, `real_sbident.json`, `results/figures/candidates/` |
| Pipeline | `vulcan/` (library), `scripts/run_chunk.py` (prep and stacking per chunk), `scripts/analyse.py` (linking, orbit fits, stages 1–2), `scripts/summary.py`, `scripts/vet.py`, `scripts/cutouts.py` |

Raw and prepared frames are not in git; `vulcan/fetch.py` re-downloads them.
