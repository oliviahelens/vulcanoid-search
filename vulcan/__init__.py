"""Vulcanoid shift-and-stack search in STEREO HI-1 Level-2 images (HI-1A; HI-1B for chunks named SB*)."""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "data"

# Spacecraft configuration. A pipeline run works on one spacecraft, chosen by the environment variable VULCAN_SC
# (the chunk scripts set it from the chunk name: SB1, SB2, SB3 = STEREO-B), default A. The season analysis
# (vulcan.link) uses SCCONF directly, per chunk.
#   region: stacking region (y0, y1, x0, x1) = vulcanoid zone (elongation 4.2-12.6 deg) + margin
#   u_grid, v_grid: Sun-fixed-frame velocity range of vulcanoids (px per 40-min frame), grid step 0.2
#   sid: star drift in the Sun-fixed frames (px/frame), season median; sun: Sun position in the frames (px)
#   sid_table: (JD, u, v) star drift at the region centre, medians over 9-day bins of 1-day WCS baselines of all
#       frames of chunks A-F and Y01-Y13 (HI-1A; scripts/drift_table.py) and SB1-SB3 (HI-1B). The sidereal vetoes interpolate it in time
#       (vulcan.link.sid_at). HI-1B's drift was first set to a constant (1.17, 0.13) from a single pair of frames;
#       it is really 1.31 -> 1.41 over the season (NOTES, final analysis).
#   zp: V magnitude of a 1 DN/s source used to inject fakes. A: 2022 S10 calibration (11.27; known asteroids give
#       11.49-11.51, so fakes are ~0.23 mag fainter than real objects: conservative). B: the same known-asteroid
#       measurement gives 0.25 mag less signal in HI-1B than in HI-1A, so B uses 11.27 - 0.25 (same margin; NOTES).
SCCONF = {
    "A": dict(naif="-234", raw=DATA / "raw" / "hi1a", tag="h1A", path="a", region=(280, 760, 480, 1024),
              u_grid=(-3.4, 4.0), v_grid=(-1.4, 1.4), sid=(1.46, 0.03), sun=(1224.7, 519.4), zp=11.27,
              sid_table=[(2454815.6, 1.447, 0.03), (2454824.7, 1.446, 0.03), (2454833.7, 1.447, 0.031), (2454842.8, 1.449, 0.031), (2454851.3, 1.45, 0.031), (2454861.3, 1.452, 0.031), (2454869.9, 1.454, 0.032), (2454878.6, 1.456, 0.031), (2454887.7, 1.458, 0.031), (2454896.0, 1.461, 0.031), (2454906.4, 1.464, 0.03), (2454915.3, 1.466, 0.03), (2454923.6, 1.469, 0.03), (2454932.9, 1.472, 0.029), (2454942.2, 1.474, 0.028), (2454950.3, 1.476, 0.028), (2454960.7, 1.478, 0.027), (2454968.1, 1.478, 0.026),
                         (2455179.5, 1.447, 0.029), (2455189.3, 1.449, 0.029), (2455198.2, 1.45, 0.03), (2455206.0, 1.452, 0.03), (2455215.5, 1.454, 0.03), (2455224.5, 1.456, 0.031), (2455233.0, 1.459, 0.03), (2455242.5, 1.462, 0.03), (2455251.6, 1.464, 0.03), (2455259.9, 1.467, 0.031), (2455269.5, 1.469, 0.03), (2455278.6, 1.472, 0.029), (2455287.5, 1.474, 0.029), (2455296.4, 1.476, 0.028), (2455305.3, 1.478, 0.029), (2455314.7, 1.479, 0.027), (2455323.7, 1.479, 0.027), (2455332.4, 1.48, 0.027), (2455342.3, 1.48, 0.026), (2455350.6, 1.48, 0.026), (2455359.5, 1.478, 0.025), (2455369.1, 1.477, 0.025), (2455377.5, 1.475, 0.025), (2455386.5, 1.473, 0.024), (2455396.2, 1.47, 0.024), (2455404.5, 1.468, 0.024), (2455413.5, 1.465, 0.024), (2455422.8, 1.462, 0.024), (2455431.1, 1.46, 0.024), (2455440.8, 1.457, 0.025), (2455449.5, 1.454, 0.024), (2455458.0, 1.452, 0.025), (2455467.6, 1.451, 0.025), (2455476.8, 1.449, 0.025), (2455485.0, 1.448, 0.026), (2455494.6, 1.447, 0.026), (2455503.6, 1.447, 0.027), (2455512.0, 1.447, 0.027), (2455521.8, 1.448, 0.028), (2455529.7, 1.449, 0.028), (2455538.1, 1.449, 0.028)]),
    "B": dict(naif="-235", raw=DATA / "raw" / "hi1b", tag="h1B", path="b", region=(280, 760, 0, 544),
              u_grid=(-3.6, 3.6), v_grid=(-1.4, 1.4), sid=(1.37, 0.02), sun=(-202.5, 508.4), zp=11.02,
              sid_table=[(2454815.2, 1.313, 0.019), (2454824.7, 1.324, 0.018), (2454833.9, 1.336, 0.018), (2454842.5, 1.355, 0.014), (2454851.2, 1.366, 0.023), (2454861.1, 1.385, 0.015), (2454869.6, 1.392, 0.013), (2454878.4, 1.4, 0.011), (2454887.0, 1.405, 0.009)]),
}


def sc_of_chunk(ch):
    return "B" if str(ch).upper().startswith("SB") else "A"


SC = os.environ.get("VULCAN_SC", "A")
CONF = SCCONF[SC]
RAW = CONF["raw"]

# Observing seasons. "2009" is the base season (chunks A-F of HI-1A, SB1-SB3 of HI-1B, 2008-12-10 -> 2009-05-20);
# "2010" is the second HI-1A year (chunks Y01-Y13, 2009-12-10 -> 2010-12-08). Seasons are searched and linked
# separately. An analysis run works on one season, chosen by VULCAN_SEASON (default 2009; run_chunk.py sets it from
# the chunk name) and writes to ANALYSIS.
#   span: observer tables (vulcan.link.observer_season); sg_window, sg_years: sungrazer perihelion window and NRL
#   tables (scripts/sungrazers.py); comet_tp: perihelion JD range of the comets in scripts/known_objects.py;
#   fa_max: most stage-1 false alarms in a shuffled season allowed at the n_ind threshold (1 per ~162-day base
#   season; 2 per 364-day year, the same rate, fixed before the year-2 data were stacked; NOTES).
#   zp: injection zero point per spacecraft for the season, replacing SCCONF's (seasons without it use SCCONF).
SEASONS = {
    "2009": dict(span=("2008-12-06", "2009-05-25"), sg_window=("2008-12-01", "2009-05-25"), sg_years=(2008, 2009),
                 comet_tp=(2454600, 2455100), fa_max=1),
    "2010": dict(span=("2009-12-05", "2010-12-13"), sg_window=("2009-12-01", "2010-12-15"), sg_years=(2009, 2010),
                 comet_tp=(2454990, 2455720), fa_max=2,
                 zp=dict(A=11.10)),     # injection ZP: HI-1A measured 0.17 mag less sensitive than in 2008-09 (NOTES)
}


def season_of_chunk(ch):
    return "2010" if str(ch).upper().startswith("Y") else "2009"


def season_of_chunks(chunks):
    s = {season_of_chunk(c) for c in chunks}
    assert len(s) == 1, f"chunks {chunks} span several seasons"
    return s.pop()


def sungrazer_file(sc, season):
    return REPO / "results" / "known" / ("sungrazers" + ("" if sc == "A" else f"_{sc}")
                                         + ("" if season == "2009" else f"_{season}") + ".npz")


SEASON_ID = os.environ.get("VULCAN_SEASON", "2009")
ANALYSIS = REPO / "results" / "analysis" if SEASON_ID == "2009" else REPO / "results" / "analysis" / f"y{SEASON_ID}"
