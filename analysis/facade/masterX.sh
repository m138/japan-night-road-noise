#!/bin/bash
cd ~/plateau
CITY_LIST=~/plateau/code/citylistX.txt nice -n 5 python3 code/make_sources.py ~/data ~/noise_lib ~/out/val_block_travel.csv ~/plateau/src > logs/sourcesX.log 2>&1 &
code/fetchX.sh &
code/queueX.sh &
wait
