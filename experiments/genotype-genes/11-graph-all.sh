#!/usr/bin/env bash
# Third path on both region sets: graph_region.sh on every region, one region per lane, lanes = the listed cores.
# A region whose graph_region.sh exits non-zero is logged with its exit code and its last log line (no call), never skipped
# silently. Regions with a done file are kept. Writes graph/done when both sets end.
# Usage: 11-graph-all.sh IMPG CORES
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; CPUS=$2; N=$(taskset -c "$CPUS" nproc)
export BIN
for set in complex all; do
  mkdir -p "$W/graph/$set"
  log "start graph path $set: $(wc -l < "$W/regions/$set.refined.bed") regions, $N lanes on $CPUS"
  cut -f1-3 "$W/regions/$set.refined.bed" | taskset -c "$CPUS" xargs -P "$N" -L 1 bash -c '
    d='"$W"'/graph/'"$set"'/$0_$1_$2; [ -f "$d/done" ] && exit 0; mkdir -p "$d"
    rc=0; bash '"$S"'/graph_region.sh '"$set"' "$0" "$1" "$2" "$BIN" > "$d.log" 2>&1 || rc=$?
    [ "$rc" = 0 ] || echo "$0_$1_$2 exit $rc: $(grep -v "^+" "$d.log" | tail -1)" >> '"$W"'/graph/'"$set"'.failed.tsv
    exit 0'
  log "end graph path $set: $(ls "$W"/graph/$set/*/done 2>/dev/null | wc -l) regions done, $(cat "$W/graph/$set.failed.tsv" 2>/dev/null | wc -l) failed"
done
echo 0 > "$W/graph/done"
