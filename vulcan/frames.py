"""Frame index: file list, times, WCS for HI-1A Level-2 images."""
import warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.filterwarnings("ignore", message=".*BLANK.*")


def list_frames(raw: Path, start=None, end=None):
    from . import CONF
    files = sorted(Path(raw).glob(f"*/*{CONF['tag']}_br11.fts"))
    if start or end:
        files = [f for f in files if (start is None or f.parent.name >= start) and (end is None or f.parent.name <= end)]
    return files


def header(f):
    return fits.getheader(f)


def wcs_radec(h):
    """RA/Dec WCS (alternate key A)."""
    return WCS(h, key="A")


def frame_times(h):
    """jd_start, jd_mid, jd_end (UTC)."""
    return (Time(h["DATE-OBS"]).jd, Time(h["DATE-AVG"]).jd, Time(h["DATE-END"]).jd)


def load(f):
    with fits.open(f, memmap=False) as hd:
        return hd[0].data.astype(np.float32), hd[0].header
