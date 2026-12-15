#!/bin/sh
# Reduce every vesicle run that has finished to data/<run>.npz (see vesicle_reduce.py).
#   sh reduce_all.sh [runs root] [name pattern]
ROOT="${1:-$HOME/slimed_runs/vesicle_spectrum}"
PATTERN="${2:-*}"
HERE="$(cd "$(dirname "$0")" && pwd)"
for run in "$ROOT"/$PATTERN/; do
    name="$(basename "$run")"
    [ -f "$run/inputvertex_final.csv" ] || { echo "$name: still running, skipped"; continue; }
    "$HOME/anaconda3/bin/python" "$HERE/vesicle_reduce.py" "$run" "$HERE/data/$name.npz" --workers 4
done
