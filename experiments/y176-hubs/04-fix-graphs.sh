#!/usr/bin/env bash
# Full pggb-engine graphs (`impg graph`, default two smoothing passes, gfaffix, sort) from the filtered PAF of 01-stages.sh,
# one seqwish option per variant; hub metric of each final GFA and its LV=0 sites (03-lv0.sh).
# The control must give the hub metric of 01-stages.sh 4-final.gfa.
# Usage: W=... 04-fix-graphs.sh <set name> <chrV fasta>   (on lambda01); writes $W/<set>/fix-graphs/, done-file there
set -euxo pipefail
export TZ=MST7
W=${W:-/scratch/guarracino/tmp/impg-paper/y176-hubs}; S=$(dirname "$(readlink -f "$0")"); N=$1; FA=$2; O=$W/$N/fix-graphs
IMPG=$W/impg-4c9ab4f/target/release/impg; T=${THREADS:-32}; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; rm -f "$O/done"
[ -s "$W/$N/debug/filtered.paf" ] || { log "missing $W/$N/debug/filtered.paf"; exit 1; }
VARIANTS=("control|" "min-map-length-5k|--min-map-length 5000" "repeat-max-1|--repeat-max 1" "min-repeat-dist-10k|--min-repeat-dist 10000")
log "start 04-fix-graphs $N: ${#VARIANTS[@]} variants in parallel, $T threads each"
run() {
  local name=${1%%|*} opts=${1#*|}; mkdir -p "$O/$name"
  log "variant $name: options '$opts'"
  $TIME -f '%e\t%M' -o "$O/$name/time" "$IMPG" graph --sequence-files "$FA" --paf-file "$W/$N/debug/filtered.paf" \
    -g "$O/$name/impg.gfa" --temp-dir "$O/$name" --deterministic -t "$T" $opts > "$O/$name/graph.log" 2>&1
  python3 "$S/hubs.py" "$O/$name/impg.gfa" "$REF" "$N:pggb:$name" > "$O/$name/hubs.row" 2> "$O/$name/hubs.log"
  "$S/03-lv0.sh" "$O/$name/impg.gfa" "$O/$name/impg" 2> "$O/$name/lv0.log"
  log "variant $name: graph $(tr '\t' ' ' < "$O/$name/time") (s, peak kB); $(cat "$O/$name/hubs.row"); $(cat "$O/$name/impg.lv0.txt")"
}
export -f run log; export O FA W N IMPG T REF TIME S
printf '%s\n' "${VARIANTS[@]}" | xargs -d '\n' -P "${#VARIANTS[@]}" -I{} bash -c 'set -euxo pipefail; run "$1"' _ {}
{ python3 "$S/hubs.py" --header; for v in "${VARIANTS[@]}"; do cat "$O/${v%%|*}/hubs.row"; done; } > "$O/hubs.tsv"
for v in "${VARIANTS[@]}"; do cat "$O/${v%%|*}/impg.lv0.txt"; done > "$O/lv0.tsv"
column -t "$O/hubs.tsv" >&2; cat "$O/lv0.tsv" >&2
log "end 04-fix-graphs $N"; touch "$O/done"
