#!/usr/bin/env bash
# Whole experiment on lambda01, one step after the other, a done-file per step. Usage: nohup bash run.sh > run.log 2>&1 & echo $! > run.pid
set -euxo pipefail
source "$(dirname "$0")/config.sh"
cd $W
for s in 00-build 01-setup 02-runs; do
  if [ ! -e $s.done ]; then log "start $s"; bash $S/$s.sh > logs/$s.log 2>&1; touch $s.done; log "end $s"; fi
done
bash $S/yeast-tables.sh > logs/yeast-tables.log 2>&1
touch all.done
log "all done"
