#!/bin/bash
# runs pending cities, 4 at a time, stops starting new ones after BUDGET seconds
cd ~/stepwise; END=$(( $(date +%s) + ${BUDGET:-520} ))
while read c f; do
  [ -f decomp/${c}_bld.parquet ] && continue
  [ $(date +%s) -gt $END ] && break
  while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 1; done
  ( python3 decomp.py $c $f decomp >> logs_decomp.txt 2>&1 || echo "$c FAILED" >> logs_decomp.txt ) &
done < jobs.txt
wait
echo "done: $(ls decomp/*_bld.parquet | wc -l) / $(wc -l < jobs.txt)"
