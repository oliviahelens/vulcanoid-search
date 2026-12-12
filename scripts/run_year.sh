#!/bin/bash
# Second HI-1A year, one session's share:  scripts/run_year.sh Y06 Y07 Y08 Y09
# Downloads each chunk's frames (one download at a time; the next chunk's runs while the current chunk is processed)
# and runs `run_chunk.py CHUNK all` with VULCAN_DROP_RAW=1 (raw frames deleted once preprocessed).
# Logs: logs/fetch_<CH>.log, logs/run_<CH>.log, logs/year.log. Rerunnable: finished stages are skipped.
set -u
cd "$(dirname "$0")/.."
mkdir -p logs
fetch() {
    local a b
    read -r a b < <(python3 -I scripts/run_chunk.py "$1" dates)
    python3 -I scripts/fetch_hi1a.py "$a" "$b" >> "logs/fetch_$1.log" 2>&1
}
chunks=("$@")
[ -e "results/chunk_${chunks[0]}/windows_real.csv" ] || fetch "${chunks[0]}"
for i in "${!chunks[@]}"; do
    ch=${chunks[$i]}
    nxt=${chunks[$((i + 1))]:-}
    fp=""
    if [ -n "$nxt" ] && [ ! -e "results/chunk_$nxt/windows_real.csv" ]; then fetch "$nxt" & fp=$!; fi
    echo "$(date '+%F %T') start $ch" >> logs/year.log
    VULCAN_DROP_RAW=1 python3 -I scripts/run_chunk.py "$ch" all >> "logs/run_$ch.log" 2>&1
    echo "$(date '+%F %T') $ch exit $?" >> logs/year.log
    [ -n "$fp" ] && wait "$fp"
done
echo "$(date '+%F %T') YEAR DONE ${chunks[*]}" >> logs/year.log
