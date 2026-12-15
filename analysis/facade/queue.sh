#!/bin/bash
# after Tokyo, run alloc + facade tiles for the other cities in turn (each waits for its download to finish)
cd ~/plateau
while ! grep -q "tokyo23 done" logs/run_tokyo23.log 2>/dev/null; do sleep 20; done
for c in osaka nagoya fukuoka sapporo sendai hiroshima; do
  while ! grep -q "^$c ALL DONE" logs/fetch.log; do sleep 20; done
  [ -f alloc/${c}_bldgA.parquet ] || python3 code/alloc.py $c ~/data ~/plateau/alloc > logs/alloc_$c.log 2>&1
  code/run_tiles.sh $c >> logs/queue.log 2>&1
done
echo QUEUE_DONE >> logs/queue.log
