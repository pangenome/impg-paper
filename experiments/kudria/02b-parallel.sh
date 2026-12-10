#!/usr/bin/env bash
# Second runner, replacing 02-runs.sh after its wfmash -s 5000 runs proved serial-bound (one run near 1 core for > 20 min):
# run every pending (setting, target) of runs.tsv 4 at a time with 12 threads each (THREADS=12, recorded in TARGET.threads),
# then filter each setting's 4 PAFs with the sweepga CLI as 02-runs.sh. Pending = no non-empty TARGET.time and not in SKIP (a run still going).
# Usage: 02b-parallel.sh [SKIP_LABEL.TARGET ...]   Output as 02-runs.sh; $W/runs.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/kudria
SG=$W/sweepga-c512e41/target/release/sweepga
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
export LD_LIBRARY_PATH=/tmp/impg-paper/impg-2c123bf/deps/prefix/lib XDG_CACHE_HOME=$W/xdg-cache-sweepga THREADS=12
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -f $W/runs.done
skip=" $* "
: > $W/jobs.tsv
while IFS=$'\t' read -r label tool args; do for t in CR85 IFO1802 ZP591 CBS432; do
  [ -s "$W/raw/$label/$t.time" ] && continue
  [[ $skip == *" $label.$t "* ]] && { log "skip $label.$t (running elsewhere)"; continue; }
  printf "%s\t%s\t%s\t%s\n" "$label" "$tool" "$t" "$args" >> $W/jobs.tsv
done; done < $W/scripts/runs.tsv
log "$(wc -l < $W/jobs.tsv) pending jobs, 4 at a time, $THREADS threads each"
xargs -d '\n' -P 4 -n 1 bash $W/scripts/02c-job.sh < $W/jobs.tsv
for s in $skip; do l=${s%.*}; t=${s##*.}; until [ -s "$W/raw/$l/$t.time" ]; do sleep 30; done; log "skipped run $s finished"; done
while IFS=$'\t' read -r label tool args; do
  cat $W/raw/$label/{CR85,IFO1802,ZP591,CBS432}.paf > $W/raw/$label/all.paf
  F=$W/filt/$label; mkdir -p $F
  $TIME -v -o $F/filter.time $SG $W/raw/$label/all.paf --num-mappings many:many --output-file $F/all.paf -t 48 > $F/filter.log 2>&1
  log "$label: raw $(wc -l < $W/raw/$label/all.paf) records, filtered $(wc -l < $F/all.paf)"
done < $W/scripts/runs.tsv
touch $W/runs.done
log "all done"
