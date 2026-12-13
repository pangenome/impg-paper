#!/usr/bin/env bash
# Runs 11-diagnose.sh on every sample-region of diag/select.tsv (12-diagnose.py select), one per lane, lanes = the listed
# cores; a failure is logged to diag/failed.tsv with its exit code and last log line.
# Usage: 13-diagnose-all.sh CORES
set -euxo pipefail
source "$(dirname "$0")/config.sh"
CPUS=$1; N=$(taskset -c "$CPUS" nproc); mkdir -p "$W/logs/diag"
log "start diagnosis: $(wc -l < "$W/diag/select.tsv") sample-regions, $N lanes on $CPUS"
taskset -c "$CPUS" xargs -P "$N" -L 1 bash -c '
  l='"$W"'/logs/diag/$0_$1_$2.$3.log; [ -f '"$W"'/diag/$0_$1_$2/$3/syng.default.all.tsv ] && exit 0
  rc=0; bash '"$S"'/11-diagnose.sh "$0" "$1" "$2" "$3" > "$l" 2>&1 || rc=$?
  [ "$rc" = 0 ] || echo -e "$0_$1_$2\t$3\texit $rc\t$(grep -v "^+" "$l" | tail -1)" >> '"$W"'/diag/failed.tsv
  exit 0' < "$W/diag/select.tsv"
log "end diagnosis: $(ls "$W"/diag/*/*/syng.default.all.tsv | wc -l) done, $(cat "$W/diag/failed.tsv" 2>/dev/null | wc -l) failed"
