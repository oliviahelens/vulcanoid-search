# Parallel runs: base season (2008-12-10 → 2009-02-28) and its extension to 2009-05-20

The season is split by date into three chunks, each run in its own cloud session.

| chunk | core dates (window start times) | download range (incl. 1-day margin) | session |
|---|---|---|---|
| A | 2008-12-10 → 2009-01-05 | 2008-12-10 → 2009-01-06 | coordinator (also does final linking) |
| B | 2009-01-06 → 2009-02-01 | 2009-01-05 → 2009-02-02 | worker B |
| C | 2009-02-02 → 2009-02-28 | 2009-02-01 → 2009-02-28 | worker C |
| D | 2009-03-01 → 2009-03-27 | 2009-02-28 → 2009-03-28 | worker B (season extension) |
| E | 2009-03-28 → 2009-04-23 | 2009-03-27 → 2009-04-24 | worker C (season extension) |
| F | 2009-04-24 → 2009-05-20 | 2009-04-23 → 2009-05-21 | coordinator (season extension) |
| SB1 | 2008-12-10 → 2009-01-05 | 2008-12-10 → 2009-01-06 | coordinator (STEREO-B HI-1) |
| SB2 | 2009-01-06 → 2009-02-01 | 2009-01-05 → 2009-02-02 | worker B (STEREO-B HI-1) |
| SB3 | 2009-02-02 → 2009-02-28 | 2009-02-01 → 2009-02-28 | worker C (STEREO-B HI-1) |

STEREO-B chunks: download with `scripts/fetch_hi1a.py START END B`; chunk names starting with SB select HI-1B
everywhere (vulcan.SCCONF).

## Rules for worker sessions
- Work only inside this repository folder. Data go under `data/` (git-ignored). Use at most ~25 GB of disk.
- Download gently: only with `scripts/fetch_hi1a.py` (sequential, pauses between files). One download at a time.
- Do not edit code under `vulcan/` or `scripts/`. The coordinator owns the code; report bugs to the coordinator instead.
- Push results only to your own chunk branch, only under `results/chunk_<X>/` (small files: tables, logs, PNGs).
- Do not contact anyone or submit anything outside this repository.
- Do not look at the hidden fakes (`hidden == 1` in the fake tables) or tune anything on them.

## Steps for a worker
1. Download: `python3 -I scripts/fetch_hi1a.py START END` with the chunk's download range (runs ~1.5 h).
2. When the coordinator says the pipeline is ready: fetch the coordinator branch, merge it, and run the chunk script it
   names. Push `results/chunk_<X>/` and report back.
