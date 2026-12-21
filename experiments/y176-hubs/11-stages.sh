#!/usr/bin/env bash
# Per-stage GFAs of `impg graph` (pggb engine, impg 9d150ec, --deterministic) from stage_dump9, and the hub count of each stage.
# Check: the driver's 4-final.gfa must equal the CLI graph: md5 EXPECT_MD5 if given, else `impg graph` is run here.
# Usage: B=<build dir> [EXPECT_MD5=...] 11-stages.sh <set name> <chrV fasta> <threads> <outdir>   (octopus); done-file <outdir>/done
set -euxo pipefail
export TZ=CET-1   # the laptop's zone; octopus lacks the tzdata zone files
S=$(dirname "$(readlink -f "$0")"); N=$1; FA=$(readlink -f "$2"); T=$3; O=$(readlink -m "$4"); REF='S288C#0#chrV'
R=$B/target/release; TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; PY=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin/python3
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; rm -f "$O/done"
log "start 11-stages $N: host $(hostname), $FA ($(wc -l < "$FA.fai") contigs, $(awk '{s += $2} END {print s}' "$FA.fai") bp, md5 $(md5sum < "$FA" | cut -c1-12)), threads $T, $("$R/impg" --version), driver $R/examples/stage_dump9"
$TIME -f '%e\t%M' -o "$O/stage_dump9.time" "$R/examples/stage_dump9" "$FA" "$O" "$T" > "$O/stage_dump9.log" 2>&1
log "stage_dump9: $(tr '\t' ' ' < "$O/stage_dump9.time") (s, peak kB); debug files: $(ls "$O/debug" | tr '\n' ' ')"
if [ -z "${EXPECT_MD5:-}" ]; then
  mkdir -p "$O/cli"
  $TIME -f '%e\t%M' -o "$O/cli/graph.time" "$R/impg" graph --sequence-files "$FA" -g "$O/cli/impg.gfa" --temp-dir "$O/cli" --deterministic -t "$T" > "$O/cli/graph.log" 2>&1
  EXPECT_MD5=$(md5sum < "$O/cli/impg.gfa" | cut -d' ' -f1)
  log "CLI impg graph: $(tr '\t' ' ' < "$O/cli/graph.time") (s, peak kB), md5 $EXPECT_MD5"
fi
GOT=$(md5sum < "$O/4-final.gfa" | cut -d' ' -f1)
if [ "$GOT" = "$EXPECT_MD5" ]; then log "driver 4-final md5 $GOT = CLI graph"; ok=1; else log "ERROR: driver 4-final md5 $GOT differs from the CLI graph $EXPECT_MD5"; ok=0; fi
$PY -I "$S/hubcount.py" --header > "$O/hubs.tsv"
for g in 1-seqwish 2-sorted 3-pass1 3-pass2-in 3-pass2 4a-gfaffix 4b-selfloop 4c-unchop 4-final; do
  $PY -I "$S/hubcount.py" "$O/$g.gfa" "$REF" "$N:$g" >> "$O/hubs.tsv"
done
column -t "$O/hubs.tsv" >&2
log "end 11-stages $N"; touch "$O/done"; [ $ok = 1 ]
