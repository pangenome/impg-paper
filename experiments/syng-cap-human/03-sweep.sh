#!/usr/bin/env bash
# All settings, PAR at a time, 8 threads each: the PAF truth, impg main 9d150ec and fix 3bb2a37 with --syng-seed-walk-anchors 3,
# each at the default seed filter (--syng-seed-drop-top-fraction 0.0005) and with the cap c x 2 x NHAP (impg counts both GBWT
# orientations), c = 2, 3, 5, 10, 20, fraction 0 (as syng-offtarget-fixes cap<c>).
# Usage: 03-sweep.sh PAR   (skips settings whose done file holds 0)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
par=$1
{
  echo "paf BASE 8"
  for b in BASE FIX; do
    w=""; [ $b = FIX ] && w="--syng-seed-walk-anchors 3"
    l=$([ $b = BASE ] && echo main || echo fix3)
    echo "$l.default $b 8 $w"
    for c in 2 3 5 10 20; do echo "$l.cap$c $b 8 $w --syng-seed-drop-top-fraction 0 --syng-seed-max-occurrences $((c * 2 * NHAP))"; done
  done
} > $W/logs/sweep.all
while read lab rest; do [ "$(cat $W/runs/$lab.done 2>/dev/null)" = 0 ] || echo "$lab $rest"; done < $W/logs/sweep.all > $W/logs/sweep.todo
log "sweep: $(wc -l < $W/logs/sweep.todo) settings, $par at a time"
xargs -P $par -L 1 bash -c '"$0" "$@" > '$W'/logs/run.$1.log 2>&1; echo "$1 exit $?" >> '$W'/logs/sweep.exits' $W/scripts/02-run.sh < $W/logs/sweep.todo
log "end sweep"
