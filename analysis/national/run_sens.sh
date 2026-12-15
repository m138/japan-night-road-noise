#!/usr/bin/env bash
# Sensitivity runs of the national model: main seed with a 500 m calculation range (s0), and seeds 1-3 with 200 m (s1-s3).
# Needs the validation files of the main settings and of the ASJ RTN-Model 2023 coefficient (see analysis/README.md).
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); LIB=$(cd "$H/../../src" && pwd); D=${DATA:-$HOME/data}; O=${OUT:-$HOME/out}
export PROFILE=block SPEED=travel
V=$O/val_block_travel.csv; V23=$O/val_block_travel_asj23.csv
mkdir -p "$O"/sens "$O"/logs
python3 "$H"/sens_rev.py "$D" "$LIB" "$V" "$V23" 20261106 500 "$O"/sens/s0 > "$O"/logs/sens_s0.log 2>&1 &
( for i in 1 2 3; do python3 "$H"/sens_rev.py "$D" "$LIB" "$V" "$V23" $i 200 "$O"/sens/s$i > "$O"/logs/sens_s$i.log 2>&1; done ) &
wait
echo "done: $O/sens"
