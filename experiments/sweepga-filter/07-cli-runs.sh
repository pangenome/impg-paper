#!/usr/bin/env bash
# Run every sweepga CLI filter setting of cli_runs.tsv (RAW_LABEL<TAB>LABEL<TAB>ARGS); writes $W/cli.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -f $W/cli.done
n=0
while IFS=$'\t' read -r raw label args; do
  n=$((n+1)); log "cli $n $label"
  # shellcheck disable=SC2086
  $W/scripts/06-filter-cli.sh "$raw" "$label" $args > "$W/logs/$label.log" 2>&1
done < "$W/scripts/cli_runs.tsv"
log "all $n cli runs done"
touch $W/cli.done
