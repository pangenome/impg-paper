#!/usr/bin/env bash
# Run every impg align setting of runs.tsv (LABEL<TAB>ALIGNER<TAB>ARGS) one after the other; writes $W/runs.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -f $W/runs.done
n=0
while IFS=$'\t' read -r label al args; do
  n=$((n+1))
  if [ -f "$W/align/$label/stats.tsv" ]; then log "skip $label (done)"; continue; fi
  log "run $n $label"
  # shellcheck disable=SC2086
  $W/scripts/02-align.sh "$label" "$al" $args > "$W/logs/$label.log" 2>&1
done < "$W/scripts/runs.tsv"
log "all $n runs done"
touch $W/runs.done
