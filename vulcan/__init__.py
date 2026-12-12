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
#   sid: star drift in the Sun-fixed frames (px/frame); sun: Sun position in the frames (px)
#   zp: V magnitude of a 1 DN/s source used to inject fakes. A: 2022 S10 calibration (11.27; known asteroids give
#       11.49-11.51, so fakes are ~0.23 mag fainter than real objects: conservative). B: the same known-asteroid
#       measurement gives 0.25 mag less signal in HI-1B than in HI-1A, so B uses 11.27 - 0.25 (same margin; NOTES).
SCCONF = {
    "A": dict(naif="-234", raw=DATA / "raw" / "hi1a", tag="h1A", path="a", region=(280, 760, 480, 1024),
              u_grid=(-3.4, 4.0), v_grid=(-1.4, 1.4), sid=(1.43, 0.03), sun=(1224.7, 519.4), zp=11.27),
    "B": dict(naif="-235", raw=DATA / "raw" / "hi1b", tag="h1B", path="b", region=(280, 760, 0, 544),
              u_grid=(-3.6, 3.6), v_grid=(-1.4, 1.4), sid=(1.17, 0.13), sun=(-202.5, 508.4), zp=11.02),
}


def sc_of_chunk(ch):
    return "B" if str(ch).upper().startswith("SB") else "A"


SC = os.environ.get("VULCAN_SC", "A")
CONF = SCCONF[SC]
RAW = CONF["raw"]
