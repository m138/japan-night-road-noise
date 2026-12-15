#!/bin/bash
# per city: wait for its download and the sources, allocate population; facade tiles first for cities where >= 90% of residents
# went to buildings recorded as residential ('main'), then for the rest ('deferred'). Resumable.
cd ~/plateau
resshare() { python3 -c "import pandas as pd;A=pd.read_csv('alloc/$1_smallareas.csv');t=A.JINKO[A.kind!='nopop'].sum();print(1 if t>0 and A.JINKO[A.kind=='res'].sum()/t>=0.9 else 0)"; }
: > logs/deferredX.txt.new
for c in $(cat code/citylistX.txt); do
  grep -q "^$c done" logs/queueX.log 2>/dev/null && continue
  while ! grep -q "^$c ALL DONE" logs/fetchX.log 2>/dev/null; do sleep 20; done
  [ -f alloc/${c}_bldgA.parquet ] || python3 code/alloc.py $c ~/data ~/plateau/alloc > logs/alloc_$c.log 2>&1 || { echo "$c alloc FAILED" >> logs/queueX.log; continue; }
  if [ "$(resshare $c)" = "1" ]; then code/run_tiles.sh $c >> logs/queueX.log 2>&1; else echo $c >> logs/deferredX.txt.new; echo "$c deferred" >> logs/queueX.log; fi
done
echo MAIN_DONE >> logs/queueX.log
for c in $(cat logs/deferredX.txt.new); do grep -q "^$c done" logs/queueX.log || code/run_tiles.sh $c >> logs/queueX.log 2>&1; done
echo QUEUEX_DONE >> logs/queueX.log
