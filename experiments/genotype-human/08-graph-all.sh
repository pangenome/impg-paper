#!/usr/bin/env bash
# impg graph path on every CMRG region: impg index of COSIGT's minimap2 PAF per chromosome (once), then 05-graph-region.sh
# and the graph.cosigt diagnostic 05b-graph-cosigt.sh on each region, one region per lane, lanes = the listed cores, largest regions first. A region whose script exits
# non-zero is logged with its exit code and last log line (no call, scored as NO_CALL), never skipped silently.
# Regions with a done file are kept. Writes graph/done when all regions end.
# GRAPH_ONLY=1: build the region graphs only (05-graph-region.sh), no reads, no 05b.
# Usage: [SAMPLES=... SFX=...] [GRAPH_ONLY=1] 08-graph-all.sh CORES [REGION_LABEL...]
set -euxo pipefail
source "$(dirname "$0")/config.sh"
CPUS=$1; shift; N=$(taskset -c "$CPUS" nproc)
R=$W/cosigt-run/results; G2=$W/graph$SFX; mkdir -p "$W/impg-index" "$G2"
for c in $(cut -f1 "$RES/cmrgs_refined.hprcy1.bed" | sort -uV); do
  [ -s "$W/impg-index/$c.impg" ] || timed "$W/impg-index/steps.tsv" "$c.index" "$IMPG_BIN" index -a "$R/minimap2/$c/$c.paf.gz" -i "$W/impg-index/$c.impg" -t 4
done
awk -v OFS='\t' '{print $1, $2, $3, $3 - $2}' "$RES/cmrgs_refined.hprcy1.bed" | sort -k4,4nr | cut -f1-3 > "$G2/order.tsv"
if [ $# -gt 0 ]; then printf '%s\n' "$@" | tr '_' '\t' > "$G2/order.sel.tsv"; else cp "$G2/order.tsv" "$G2/order.sel.tsv"; fi
log "start graph path: $(wc -l < "$G2/order.sel.tsv") regions, $N lanes on $CPUS, impg $IMPG_BIN"
taskset -c "$CPUS" xargs -P "$N" -L 1 bash -c '
  d='"$G2"'/$0_$1_$2; mkdir -p "$d"
  if [ ! -f "$d/done" ]; then
    rc=0; bash '"$S"'/05-graph-region.sh "$0" "$1" "$2" > "$d.log" 2>&1 || rc=$?
    [ "$rc" = 0 ] || { echo -e "$0_$1_$2\t05 exit $rc\t$(grep -v "^+" "$d.log" | tail -1)" >> '"$G2"'/failed.tsv; exit 0; }
  fi
  [ -z "${GRAPH_ONLY:-}" ] || exit 0
  [ -f "$d/cosigt.done" ] && exit 0
  rc=0; bash '"$S"'/05b-graph-cosigt.sh "$0" "$1" "$2" > "$d.cosigt.log" 2>&1 || rc=$?
  [ "$rc" = 0 ] || echo -e "$0_$1_$2\t05b exit $rc\t$(grep -v "^+" "$d.cosigt.log" | tail -1)" >> '"$G2"'/failed.tsv
  exit 0' < "$G2/order.sel.tsv"
log "end graph path: $(ls "$G2"/*/done 2>/dev/null | wc -l) regions done, $(cat "$G2/failed.tsv" 2>/dev/null | wc -l) failed"
[ $# -gt 0 ] || [ -n "${GRAPH_ONLY:-}" ] || echo 0 > "$G2/done"
