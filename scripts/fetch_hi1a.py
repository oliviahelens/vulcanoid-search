#!/usr/bin/env python3
"""Usage: fetch_hi1a.py START END   (dates YYYY-MM-DD, inclusive)"""
import sys, datetime as dt
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from vulcan import RAW
from vulcan.fetch import fetch_range

start, end = (dt.date.fromisoformat(a) for a in sys.argv[1:3])
fetch_range(start, end, RAW, log=lambda m: print(m, flush=True))
