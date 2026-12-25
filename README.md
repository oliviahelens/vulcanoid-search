# Vulcanoid search in STEREO HI-1 images, December 2008 – December 2010

## Verdict

**No vulcanoid was found.** This project searched two seasons of STEREO HI-1 images by stacking them along about a
million trial vulcanoid orbits:
- **2008–09:** 162 days of STEREO-A HI-1 and 80 days of STEREO-B HI-1, about 8,700 frames.
- **2009–10:** a full year of STEREO-A HI-1 (2009-12-10 to 2010-12-08), about 12,800 frames.

Nothing passed the brief's test, a detection that reappears at predicted positions on 3 or more other passes.
- 2008–09: five faint single-pass detections. None reappeared on any other pass, and none is a real object:
  - two are leftovers of bright stars;
  - one is a reflection ghost of Venus;
  - two are residual clutter in crowded or bright parts of the field.
- 2009–10: 50 single-pass detections. None reappeared on more than one other pass.
  - The best are a reflection ghost of Venus, readout smear from Mercury and residual clutter.
  - 31 of the 50 fall between mid-June and July 2010, when Venus, Mars, Jupiter, Saturn and Mercury were all in or
    beside the field.
- The same pipeline found no false alarms that passed the full test in the time-shuffled control runs (three for
  2008–09, one for 2009–10).

**Size limit.** This assumes albedo 0.05, Mercury's phase curve and orbits with a = 0.07–0.21 AU, e ≤ 0.15,
i ≤ 15°. A synthetic vulcanoid counts as found if either season confirmed it.
- Any vulcanoid **5.3 km across or larger** would have been found with at least 90 % probability (16–84 % range
  5.0–5.5 km).
- One **5.7 km across**, the size limit of Steffl et al. 2013, would have been found with probability **95 %**
  (92–97 %).
- Half of all vulcanoids **4.6 km** across would have been found.
- Each season alone: 2008–09 gives 5.2 km (4.9–5.6) and 94 % at 5.7 km; 2009–10 gives 5.5 km (5.2–5.7) and 94 %.

**Why the second year did not tighten the limit.**
- The limit is set by how faint a vulcanoid can be and still show up in a single half-day stack. A second year
  gives more chances to see one, not a deeper look.
- HI-1A was also 0.17 mag less sensitive in 2009–10 than on the same days a year earlier (measured on known
  asteroids).
- What the year did add: it confirmed 4 large hidden fakes (7–18 km) that 2008–09 missed, 3 of them on the
  innermost orbits.
- The combined 90 % size is 0.1 km larger than 2008–09's alone. No synthetic vulcanoid does worse, but the
  fitted curve's plateau rose from 96 % to 98 %, which makes it a little shallower. The two ranges are almost the
  same. The combined number was chosen as the headline before scoring, so it stands.

**Compared with Steffl et al. 2013 (5.7 km):** this limit is somewhat tighter, about 7 % smaller in diameter, or
0.15 mag fainter. It is not a large step.
- The two limits are defined differently. Steffl et al.'s 5.7 km is a 3σ by-eye limit. Mine is the size at which
  90 % of hidden synthetic vulcanoids passed the whole pipeline, including the multi-pass confirmation.
- The diameter scales as albedo^−½: 3.8 km for albedo 0.10, 6.9 km for 0.03.

All numbers below were measured on the hidden half of 1,200 synthetic vulcanoids. They were injected into the raw
images and never looked at while the pipeline was designed. The same 1,200 orbits were injected into both seasons,
into 2009–10 with that year's lower sensitivity.

## Detection rate vs. diameter (hidden fakes only)

Confirmed means found on one pass and then seen again on 3 or more other passes.

| Diameter (km) | Hidden fakes | Found once, 2008–09 | Confirmed, 2008–09 | Confirmed, 2009–10 | Confirmed in either (headline) |
|---|---|---|---|---|---|
| 0.5–1 | 98 | 0 (0%) | 0 (0%) | 0 (0%) | 0 (0%) |
| 1–2 | 117 | 0 (0%) | 0 (0%) | 0 (0%) | 0 (0%) |
| 2–3 | 75 | 0 (0%) | 0 (0%) | 0 (0%) | 0 (0%) |
| 3–4 | 48 | 5 (10%) | 0 (0%) | 0 (0%) | 0 (0%) |
| 4–5 | 44 | 27 (61%) | 19 (43%) | 11 (25%) | 19 (43%) |
| 5–6 | 25 | 20 (80%) | 20 (80%) | 19 (76%) | 20 (80%) |
| 6–8 | 45 | 44 (98%) | 44 (98%) | 45 (100%) | 45 (100%) |
| 8–10 | 25 | 23 (92%) | 22 (88%) | 23 (92%) | 23 (92%) |
| 10–14 | 54 | 52 (96%) | 52 (96%) | 53 (98%) | 53 (98%) |
| 14–20 | 69 | 69 (100%) | 68 (99%) | 69 (100%) | 69 (100%) |

![Detection efficiency, seasons combined](results/figures/efficiency_combined_2009_2010.png)

Each season's own curve: `results/figures/efficiency.png` (2008–09) and `results/figures/y2010/efficiency.png`
(2009–10).

Fitted curve and how the limit is defined (fixed in `NOTES.md` before the hidden fakes were scored):
- The confirmed fraction is fitted with ε(D) = ε_max / (1 + (D/D50)^−k), by maximum likelihood on all 600 hidden
  fakes.
- Ranges are bootstrap 16–84 %.
- Combined (headline): ε_max = 0.98 (0.97–0.99); D50 = 4.59 km (4.48–4.69); D90 = 5.32 km (4.96–5.55);
  ε(5.7 km) = 0.95 (0.92–0.97).
- 2008–09: ε_max = 0.96 (0.94–0.97); D50 = 4.54 km (4.44–4.65); D90 = 5.23 km (4.94–5.55); ε(5.7 km) = 0.94
  (0.92–0.96).
- 2009–10: ε_max = 0.98 (0.97–0.99); D50 = 4.84 km (4.73–4.94); D90 = 5.47 km (5.15–5.68); ε(5.7 km) = 0.94
  (0.91–0.97).
- For a ≥ 0.10 AU only (2008–09): D90 = 4.7 km and ε(5.7 km) = 0.99. That fit is a sharp step, so its error range is too
  narrow to mean much.

The innermost orbits are hardest:
- Hidden fakes of 6 km and up are confirmed 89 % of the time (50 of 56) at a = 0.07–0.10 AU in 2008–09, and
  94–100 % beyond that. In 2009–10 the innermost bin reaches 95 % (53 of 56), and 100 % beyond.
- Close to the Sun, the passes are short and fast and sit against the brightest corona.
- Every hidden fake crossed a camera's field at least 4 times in each season, so the number of passes was not
  the limit.

False alarms come from the same pipeline run on the frames in shuffled time order. Shuffling destroys real moving
objects but keeps noise, warm pixels and streamers.
- 2008–09: single-pass false alarms 0, 1 and 0 in shuffles 1, 2 and 3.
- 2009–10 (one shuffle, a full year): 1 single-pass false alarm.
- None passed the multi-pass test.
- The threshold rule was fixed in advance: keep "≥ 3 independent half-day windows" unless shuffles 2–3 average
  more than one false alarm per season (2008–09) or the year-2 shuffle gives more than two (2009–10, the same rate).
  Shuffle 1 was used to design the cuts. The rule kept 3 both times.

## Candidates, 2008–09 (STEREO-A and -B)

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
- The 50 original frames show two bright stars there (together V ≈ 7). Their sky position is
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
- Shifting 29 original frames along the detection's track shows a curved arc about 250 px long, concave
  toward Venus (V −4.5, just outside the search region). It moves at −1.9 px/frame while Venus moves at +1.7.
- The point-source filter picked up the vertical tip of the arc.

## Candidates, 2009–10 (STEREO-A, one year)

50 detections passed the single-pass stage, against 1 in the time-shuffled control. **None passed the brief's
test.**
- The multi-pass test checked 656,325 detection–chain pairs. 40 pairs fitted a common orbit two at a time. In the
  joint fit, no detection kept more than one other pass: 46 kept none and 4 kept one. Three are needed.
- The excess over the shuffle is the kind a shuffle cannot reproduce: artefacts that stay coherent in time order.
  - 31 of the 50 fall between June 16 and July 31, 2010. Venus (V −4), Jupiter (−2.9), Mercury, Mars and Saturn
    were all in or beside the field then. The field was 40–60° from the Milky Way, so this was not star crowding.
  - 7 are tied directly to a planet. Three are a ghost image of Venus. Four are readout smear: HI has no shutter,
    so a bright planet smears along its CCD column while the detector is read out.
  - 38 of the 50 fit a vulcanoid-range orbit only at the outer edge of the allowed range (a > 0.3 AU, against
    0.21 AU for vulcanoids), and 14 fit only a retrograde one.

The five best are ranked by a rule fixed before vetting: other passes kept, then independent windows, then S/N.

| # | Dates (2010) | Windows (independent) | Peak S/N | Motion (px/frame; stars ≈ 1.46) | Other pass kept | What it is |
|---|---|---|---|---|---|---|
| 1339 | Jul 11–12 | 4 (3) | 13.1 | (0.18, 0.04) | 1: Apr 7, clutter | **reflection ghost of Venus** |
| 4228 | May 28–29 | 4 (3) | 7.4 | (2.47, 0.36) | 1: Oct 11–12, clumpy residue | **readout smear from Mercury** |
| 6080 | Sep 18–19 | 4 (3) | 6.7 | (−1.05, 0.16) | 1: Jun 28, readout smear from Saturn | extended clutter, Milky Way crossing |
| 7239 | Apr 21–23 | 4 (3) | 6.1 | (0.88, 0.05) | 1: May 28–29, a bright-star residual | faint, at the noise level |
| 3 (and 7) | Jul 12–26 | 26 (15) + 27 (14) | 12.1 | (0.28, 0.05) | 0 | **the same Venus ghost**, 14 days |

![Year-2 best detections](results/figures/candidates/y2010/top5_stacks.png)

Each row shows up to 8 half-day stacks along the detection's own track, in S/N units from −3 to +6. Each "other
pass" row is the chain from another pass that the multi-pass test linked to the detection above it. Full panels
per window and sub-window: `results/figures/candidates/y2010/real_c<id>_<chunk>.png`.

![Planet tests](results/figures/candidates/y2010/planet_tests.png)

### 1339, 3 and 7: a reflection ghost of Venus
One object crossed the field from July 11 to July 26: first 1339, then 3 and 7, split where the chain had a gap.
- It sits 4–19 px from Venus's position reflected through the image centre. For 14 days it follows that reflected
  track (scatter under 5 px), moving opposite to Venus. Venus, at V −4, was just outside the search region.
- The reflection centres fitted from the three tracks are (510, 510), (502, 509) and (515, 511) px, next to the
  image centre (511.5, 511.5).
- The stacks show a compact point, as a ghost would.
- 1339's one linked pass (April 7) is clumpy residue from the Milky Way crossing.

### 4228: readout smear from Mercury
- Over its 1.25 days, its x position matches Mercury's to 0.6 px (scatter 0.8 px), 369 px along Mercury's
  column. The stacks show a sharp vertical stripe.
- 6878 follows the same column the next day, 63 px from Mercury. 222 and 352 follow Mars's column in July.
- Its orbit fits are retrograde, as a sungrazing comet's would be. But no catalogued sungrazer comes within 570 px,
  and the column match explains it.
- Its linked pass (October 11–12) is clumpy residue moving 0.2 px/frame off the star rate.

### 6080: extended clutter
- It is a diffuse patch about 10 px wide, not a point source, flanked by dark bands where the background
  subtraction overshoots.
- On September 18–19 the field was crossing the Milky Way near the Galactic centre.
- Its one linked pass (June 28) lies exactly on Saturn's CCD column (0.1 px), so it is readout smear from Saturn.
  The link was chance.

### 7239: a faint detection at the noise level
- S/N 5–7 per window; it is barely visible in single stacks.
- It falls a week after the field crossed the Milky Way near the Galactic anticentre. 235 and 267 came from the
  same part of the sky at the same time of year in 2009.
- Its one linked pass (May 28–29) is a bright compact source moving within 0.15 px/frame of the stars, so it is a
  bright-star residual.

Checks applied to all 50:
- **Known asteroids, comets and sungrazers.** None is within 10 px of a detection except 872, which is 9.6 px from
  asteroid 288 in one window. 288 is V 15.4, too faint to produce that detection, and 24 px away on average. The
  median distance to the nearest known object is 47 px.
  - The 173 SOHO/STEREO sungrazers with perihelion in 2009–10 were vetoed in the pipeline.
  - The comet list had a gap: it missed periodic comets whose perihelion inside a season was not their latest, such
    as 2P/Encke in August 2010. Those (34 comets for 2009–10, 18 for 2008–09) were added for vetting. None is near
    any detection in either season.
- **Planets.** The ghost and column tests above; 7 of the 50 fail them. In the 2008–09 season none does.
- **Warm pixels.** All 50 move at 0.18 px/frame or more (median 0.77), so none is a stationary hot pixel.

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
3. **Planets.** The glare, ghosts and readout smear of planets in or beside the field raise the noise and make
   false detections:
   - in HI-1A, Mercury in late December–early January 2009;
   - in HI-1B, Mercury and Venus in late January 2009;
   - in HI-1A, Venus, Jupiter, Mars, Saturn and Mercury together from mid-June to July 2010. In 2009–10 the
     known-object veto removed 41 % of all candidate peaks in the shuffled run, nearly all of them planet
     residuals.

   They are masked identically in real data and fakes, so the detection rates include the loss.
4. **The innermost orbits (a < 0.10 AU):** short, fast passes against the brightest background (89 % vs 94–100 %
   for D ≥ 6 km).
5. **HI-1B is about 0.25 mag less sensitive than HI-1A** (measured on known asteroids in both cameras). Its fakes
   were injected with its own calibration. Its pointing also jitters more from frame to frame.
6. **The shuffled-time test cannot reproduce artefacts that stay coherent in time order**, such as star residuals,
   ghosts moving with a planet, or a planet's readout smear.
   - This is why the real data gave 5 single-pass detections against 0–1 per season in the shuffles in 2008–09,
     and 50 against 1 in 2009–10.
   - The multi-pass requirement removes them, but it costs efficiency: a real vulcanoid must be seen at least 4
     times.
7. **More years add chances, not depth.** The second year confirmed four large synthetic vulcanoids the first had
   missed, but it did not move the threshold.
   - HI-1A has data from 2007 to today and HI-1B from 2007 to 2014.
   - Later years are shallower. HI-1A lost 0.17 mag of sensitivity between the two seasons here.
   - A year also costs more than its length suggests. With 50 single-pass detections to cross-check, the
     multi-pass test alone took about 30 hours on three machines.

## How the search works

**Data.** STEREO SECCHI HI-1 Level-2 images (`*_24h1A_br11.fts` and `*_24h1B_br11.fts`).
- 40-minute cadence; each frame is the sum of 30 exposures; about 70″ pixels; a 20° field.
- Vulcanoids appear 4–13° from the Sun as seen from STEREO, so only the sunward half of each field was searched.
- STEREO-A: 2008-12-10 to 2009-05-20, 162 days, about 5,800 frames (chunks A–F).
- STEREO-B: 2008-12-10 to 2009-02-28, 80 days, about 2,900 frames (chunks SB1–SB3).
- STEREO-A, second year: 2009-12-10 to 2010-12-08, 364 days, about 12,800 frames (chunks Y01–Y13). It was run
  with the same pipeline and parameters. The threshold was fixed from its own shuffle before its real data were
  searched. Its detections were linked only to each other, not to the first season's.

The first season covers Steffl et al.'s (2008-12-08 to 2009-03-01, both spacecraft) and doubles it for STEREO-A.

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
- Each camera's own photometric zero point, measured on known asteroids. For 2009–10 it was lowered by the
  0.17 mag that HI-1A lost, measured on known asteroids on the same days as in 2008–09.
- The same 1,200 orbits were used in both seasons.

Half were flagged hidden at creation and only scored at the end.

**6. False alarms and threshold.** Three time-shuffled runs, with the threshold rule fixed before any real-data
candidate was seen (above).

## What changed after real data were seen

**One bug was found through the real data.** The first real single-pass run gave 97 detections, 93 of them from
STEREO-B, all moving at about 1.40 px/frame.
- STEREO-B's star drift had been set from a single pair of frames, at 1.17 px/frame. The true value is
  1.31–1.41 px/frame, changing through the season. So the star-motion veto missed STEREO-B star residuals.
- Shuffles cannot reveal this, because star residuals are only coherent in time order.
- The drift was measured from every frame for both cameras and made time-dependent.
- Every analysis mode was then rerun: truth, all three shuffles, all three fake sets, and real. The threshold rule
  was re-applied to the new shuffles before the new real run, and it gave the same threshold. The first real
  results were discarded.

The hidden fakes were scored only after this fix. Everything else was fixed before real candidates were seen; the
order of events is in `NOTES.md`.

**Second year.** The plan, the threshold rule and the scoring, including which number is the headline, were
written down before any year-2 frame was processed. Nothing in the pipeline changed after year-2 detections were
seen.
- The multi-pass test took about 30 hours, not the 17.5 estimated, because the estimate timed the orbit fits on
  all four cores of a machine. That is over the brief's 24-hour line, so it went ahead only with approval.
- After the year-2 detections were seen, three vetting tests were added: planet ghosts, planet readout columns,
  and periodic comets missing from the known-object list.
  - They explain detections. They change no pass or fail: all 50 had already failed the multi-pass rule.
  - The 2008–09 vetting was rerun with them and did not change.

## Prior art

Before starting, this project searched arXiv and the web, including ADS-indexed pages, for a shift-and-stack vulcanoid search
in STEREO data, and found none. ADS full text could not be queried directly. The closest is Steffl et al. 2013, a by-eye search of the same images. Details are in `NOTES.md`.

## Files

| What | Where |
|---|---|
| Log of what was tried and what failed | `NOTES.md` |
| Detection rates and limit fits | `results/analysis/summary.json`, `results/figures/efficiency.png` (2008–09); `results/analysis/y2010/summary.json`, `results/figures/y2010/efficiency.png` (2009–10); `results/analysis/combined_2009_2010.json`, `results/figures/efficiency_combined_2009_2010.png` (headline) |
| Vetting, 2008–09 | `results/analysis/real_vet.json`, `real_sbident.json`, `results/figures/candidates/` |
| Vetting, 2009–10 | `results/analysis/y2010/real_vet.json` (all 50), `results/figures/candidates/y2010/`, `results/known/periodic_*.npz` |
| Pipeline | `vulcan/` (library), `scripts/run_chunk.py` (prep and stacking per chunk), `scripts/analyse.py` (linking, orbit fits, stages 1–2), `scripts/summary.py`, `scripts/combine.py`, `scripts/vet.py`, `scripts/cutouts.py`, `scripts/periodic_comets.py`, `scripts/y2010_figures.py` |

Raw and prepared frames are not in git; `vulcan/fetch.py` re-downloads them.
