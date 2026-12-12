"""Gentle, resumable downloader for STEREO HI-1A Level-2 br11 files."""
import re
import time
import datetime as dt
from pathlib import Path

import requests

from . import CONF
BASE = f"https://stereo-ssc.nascom.nasa.gov/data/ins_data/secchi_hi/L2/{CONF['path']}/img/hi_1"
UA = {"User-Agent": "vulcanoid-search/0.1 (research; gentle sequential downloads)"}


def list_day(day: dt.date, variant: str = "24", session=None):
    s = session or requests.Session()
    url = f"{BASE}/{day:%Y%m%d}/"
    r = s.get(url, headers=UA, timeout=120)
    if r.status_code == 404:
        return []
    r.raise_for_status()
    pat = re.compile(r'href="(\d{8}_\d{6}_' + re.escape(variant) + CONF["tag"] + r'_br11\.fts)"')
    return sorted(set(pat.findall(r.text)))


def fetch_range(start: dt.date, end: dt.date, out: Path, variant="24", pause=1.0, log=print):
    s = requests.Session()
    day = start
    n_new = n_have = 0
    while day <= end:
        names = list_day(day, variant, s)
        ddir = out / f"{day:%Y%m%d}"
        ddir.mkdir(parents=True, exist_ok=True)
        for name in names:
            dest = ddir / name
            if dest.exists() and dest.stat().st_size > 0:
                n_have += 1
                continue
            url = f"{BASE}/{day:%Y%m%d}/{name}"
            for attempt in range(4):
                try:
                    r = s.get(url, headers=UA, timeout=300)
                    r.raise_for_status()
                    tmp = dest.with_suffix(".part")
                    tmp.write_bytes(r.content)
                    tmp.rename(dest)
                    n_new += 1
                    break
                except Exception as e:  # network hiccup: back off and retry
                    log(f"retry {attempt+1} {name}: {e}")
                    time.sleep(10 * 2 ** attempt)
            time.sleep(pause)
        log(f"{day} files={len(names)} new={n_new} have={n_have}")
        day += dt.timedelta(days=1)
        time.sleep(pause)
    return n_new, n_have
