#!/bin/bash
cd ~/plateau
python3 code/fetch.py tokyo23 $(seq -f "%05g" 13101 13123)
python3 code/fetch.py osaka 27100
python3 code/fetch.py nagoya 23100
python3 code/fetch.py fukuoka 40130
python3 code/fetch.py sapporo 01100
python3 code/fetch.py sendai 04100
python3 code/fetch.py hiroshima 34100
echo FETCH_ALL_DONE
