#!/usr/bin/env bash
# Per-stage GFAs of the impg graph pggb engine (stage_dump, impg 4c9ab4f) on one chrV set, and the hub metric of each stage.
# With CHECK=1 also runs `impg graph` (CLI, same options) and compares its GFA with the driver's 4-final.gfa.
# Usage: W=... 01-stages.sh <set name> <chrV fasta>   (on lambda01); writes $W/<set>/, done-file $W/<set>/done
set -euxo pipefail
export TZ=MST7
W=${W:-/scratch/guarracino/tmp/impg-paper/y176-hubs}; S=$(dirname "$(readlink -f "$0")"); N=$1; FA=$2; O=$W/$N
B=$W/impg-4c9ab4f/target/release; T=${THREADS:-32}; LENS=${LENS:-700,1100}; REF='S288C#0#chrV'
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; rm -f "$O/done"
log "start 01-stages $N: $FA ($(cut -f1 "$FA.fai" | wc -l) contigs, $(awk '{s += $2} END {print s}' "$FA.fai") bp), threads $T, target_poa_lengths $LENS, impg $(git -C "$W/impg-4c9ab4f" rev-parse HEAD)"
$TIME -f '%e\t%M' -o "$O/stage_dump.time" "$B/examples/stage_dump" "$FA" "$O" "$T" "$LENS" > "$O/stage_dump.log" 2>&1
log "stage_dump: $(tr '\t' ' ' < "$O/stage_dump.time") (s, peak kB)"
if [ "${CHECK:-0}" = 1 ]; then
  mkdir -p "$O/cli"
  $TIME -f '%e\t%M' -o "$O/cli/graph.time" "$B/impg" graph --sequence-files "$FA" -g "$O/cli/impg.gfa" --temp-dir "$O/cli" --deterministic -t "$T" --target-poa-length "$LENS" > "$O/cli/graph.log" 2>&1
  log "CLI impg graph: $(tr '\t' ' ' < "$O/cli/graph.time") (s, peak kB); md5 CLI $(md5sum < "$O/cli/impg.gfa" | cut -c1-12), driver 4-final $(md5sum < "$O/4-final.gfa" | cut -c1-12)"
fi
python3 "$S/hubs.py" --header > "$O/hubs.tsv"
for g in 1-seqwish 1n-seqwish-norm 2-sorted $(cd "$O" && ls 3-pass*.gfa | sed 's/\.gfa$//') 4-final $([ "${CHECK:-0}" = 1 ] && echo cli/impg); do
  python3 "$S/hubs.py" "$O/$g.gfa" "$REF" "$N:$g" >> "$O/hubs.tsv"
done
column -t "$O/hubs.tsv" >&2
log "end 01-stages $N"; touch "$O/done"
