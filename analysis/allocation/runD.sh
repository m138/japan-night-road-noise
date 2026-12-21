#!/bin/bash
# usage: runD.sh city1 city2 ...  (per-receiver 4 m levels, 4 workers, resumable)
cd ~/plateau
mkdir -p logs
for C in "$@"; do
  for p in 0 1 2 3; do python3 code/tilesD.py $C $p 4 > logs/tilesD_${C}_$p.log 2>&1 & done; wait
  echo "$C done $(date +%H:%M) tiles $(ls workD/$C/tiles | wc -l) failed $(cat logs/tilesD_${C}_*.log | grep -c FAILED)"
done
