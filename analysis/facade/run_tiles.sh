#!/bin/bash
# usage: run_tiles.sh city (facade tiles with 4 workers; alloc must exist)
cd ~/plateau
for p in 0 1 2 3; do python3 code/tilesA.py $1 $p 4 > logs/tiles_$1_$p.log 2>&1 & done; wait
echo "$1 done $(date +%H:%M) tiles $(ls work/$1/tiles | wc -l) failed $(cat logs/tiles_$1_*.log | grep -c FAILED)"
