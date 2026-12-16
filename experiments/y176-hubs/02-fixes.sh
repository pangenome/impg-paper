#!/usr/bin/env bash
# Candidate fixes at the seqwish stage: `impg graph --gfa-engine seqwish` (seqwish + unchop + gfaffix + sort) on the
# filtered PAF of 01-stages.sh, with one option changed per variant; hub metric of each GFA.
# The control (no option) must give the hub metric of 01-stages.sh 1n-seqwish-norm.gfa.
# Usage: W=... 02-fixes.sh <set name> <chrV fasta>   (on lambda01, after 01-stages.sh); writes $W/<set>/fixes/, done-file there
set -euxo pipefail
export TZ=MST7
W=${W:-/scratch/guarracino/tmp/impg-paper/y176-hubs}; S=$(dirname "$(readlink -f "$0")"); N=$1; FA=$2; O=$W/$N/fixes
IMPG=$W/impg-4c9ab4f/target/release/impg; T=${THREADS:-32}; P=${PAR:-3}; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; rm -f "$O/done"
[ -s "$W/$N/debug/filtered.paf" ] || { log "missing $W/$N/debug/filtered.paf"; exit 1; }
VARIANTS=(
  "control|"
  "min-match-len-47|--min-match-len 47"
  "min-match-len-101|--min-match-len 101"
  "min-map-length-1k|--min-map-length 1000"
  "min-map-length-5k|--min-map-length 5000"
  "repeat-max-1|--repeat-max 1"
  "min-repeat-dist-10k|--min-repeat-dist 10000"
)
log "start 02-fixes $N: paf $W/$N/debug/filtered.paf ($(wc -l < "$W/$N/debug/filtered.paf") records), ${#VARIANTS[@]} variants, $P at a time, $T threads each"
run() {
  local name=${1%%|*} opts=${1#*|}; mkdir -p "$O/$name"
  log "variant $name: options '$opts'"
  $TIME -f '%e\t%M' -o "$O/$name/time" "$IMPG" graph --sequence-files "$FA" --paf-file "$W/$N/debug/filtered.paf" --gfa-engine seqwish \
    -g "$O/$name/impg.gfa" --temp-dir "$O/$name" --deterministic -t "$T" $opts > "$O/$name/graph.log" 2>&1
  python3 "$S/hubs.py" "$O/$name/impg.gfa" "$REF" "$N:seqwish:$name" > "$O/$name/hubs.row" 2> "$O/$name/hubs.log"
  log "variant $name: $(tr '\t' ' ' < "$O/$name/time") (s, peak kB); $(cat "$O/$name/hubs.row")"
}
export -f run log; export O FA W N IMPG T REF TIME S
printf '%s\n' "${VARIANTS[@]}" | xargs -d '\n' -P "$P" -I{} bash -c 'set -euxo pipefail; run "$1"' _ {}
{ python3 "$S/hubs.py" --header; for v in "${VARIANTS[@]}"; do cat "$O/${v%%|*}/hubs.row"; done; } > "$O/hubs.tsv"
column -t "$O/hubs.tsv" >&2
log "end 02-fixes $N"; touch "$O/done"
