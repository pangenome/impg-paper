#!/usr/bin/env bash
# All settings on yeast11 (01-yeast11.sh, one after the other, 32 queries at a time) or sub48 (03-sub48.sh, PAR at a time, 8 threads
# each). Seed caps: --syng-seed-max-occurrences = c x 2 x N haplotypes (impg counts both GBWT orientations), N = 11 or 48, same c.
# Floors: --syng-min-scaffold-mass on de62091 (chains read up to the floor past each query edge) and on 6b3c7e9 (inside the query).
# Usage: 05-sweep.sh y11 | 05-sweep.sh s48 PAR   (skips settings whose done file holds 0)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
set=$1; par=${2:-1}
N=$([ $set = y11 ] && echo 11 || echo 48)
{
  echo "f0 $FLANK --syng-seed-drop-top-fraction 0"
  for f in 0.0005 0.001 0.002 0.005 0.01 0.02 0.05; do echo "frac${f#0.} $FLANK --syng-seed-drop-top-fraction $f"; done
  for c in 1.5 2 3 5 10 20; do echo "cap${c/./p} $FLANK --syng-seed-drop-top-fraction 0 --syng-seed-max-occurrences $(python3 -c "print(round($c*2*$N))")"; done
  for m in 2000 5000 10000 20000; do echo "flank$m $FLANK --syng-seed-drop-top-fraction 0 --syng-min-scaffold-mass $m"; done
  for m in 5000 10000; do echo "inside$m $FLOOR --syng-seed-drop-top-fraction 0 --syng-min-scaffold-mass $m"; done
  # combinations, chosen after the sweep above on the sub48 tuning half
  echo "cap3frac0005 $FLANK --syng-seed-drop-top-fraction 0.0005 --syng-seed-max-occurrences $((3*2*N))"
  echo "cap3flank5000 $FLANK --syng-seed-drop-top-fraction 0 --syng-seed-max-occurrences $((3*2*N)) --syng-min-scaffold-mass 5000"
  echo "cap5flank10000 $FLANK --syng-seed-drop-top-fraction 0 --syng-seed-max-occurrences $((5*2*N)) --syng-min-scaffold-mass 10000"
} > $W/logs/sweep.$set.all
if [ $set = y11 ]; then
  while read lab rest; do
    [ "$(cat $W/y11/$lab.done 2>/dev/null)" = 0 ] && continue
    $W/scripts/01-yeast11.sh $lab $rest > $W/logs/y11.$lab.log 2>&1
  done < $W/logs/sweep.y11.all
else
  while read lab bin rest; do
    [ "$(cat $W/s48/runs/syng.g50000.$lab.d10k.done 2>/dev/null)" = 0 ] || echo "$lab $bin 8 $rest"
  done < $W/logs/sweep.s48.all > $W/logs/sweep.s48.todo
  log "sweep s48: $(wc -l < $W/logs/sweep.s48.todo) settings, $par at a time"
  xargs -P $par -L 1 bash -c '"$0" "$@" > '$W'/logs/s48.$1.log 2>&1; echo "$1 exit $?" >> '$W'/logs/sweep.s48.exits' $W/scripts/03-sub48.sh < $W/logs/sweep.s48.todo
fi
log "end sweep $set"
