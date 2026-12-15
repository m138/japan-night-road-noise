#!/bin/bash
# download + parse PLATEAU bldg for the remaining cities, in list order (resumable)
cd ~/plateau/code
for c in $(cat ~/plateau/code/citylistX.txt); do
  grep -q "^$c ALL DONE" ~/plateau/logs/fetchX.log 2>/dev/null && continue
  NP=4 python3 fetch.py $c $c >> ~/plateau/logs/fetchX.log 2>&1
done
echo FETCHX_DONE >> ~/plateau/logs/fetchX.log
