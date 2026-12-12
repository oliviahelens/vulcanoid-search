#!/usr/bin/env python3
"""Usage: fetch_hi1a.py START END [SC]   (dates YYYY-MM-DD, inclusive; SC = A (default) or B for HI-1B)"""
import sys, os, datetime as dt
from pathlib import Path
if len(sys.argv) > 3:
    os.environ["VULCAN_SC"] = sys.argv[3].upper()
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from vulcan import RAW
from vulcan.fetch import fetch_range

start, end = (dt.date.fromisoformat(a) for a in sys.argv[1:3])
fetch_range(start, end, RAW, log=lambda m: print(m, flush=True))
