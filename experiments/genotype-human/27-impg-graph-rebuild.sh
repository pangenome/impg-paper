#!/usr/bin/env bash
# Rebuilds the impg region graph of 05-graph-region.sh step 1 (same impg query command and inputs) with another impg
# build, to $W/cosigt-mode/graph-$TAG/REGION/g.gfa, timed (wall s, user s, sys s, peak RSS KiB) into time.tsv.
# Then 23-cosigt-mode-impg-graph.sh on it (output $W/cosigt-mode/impg-graph-$TAG).
# Usage: IMPG_GRAPH_BIN=... IMPG_COSIGT_BIN=... TAG=... 27-impg-graph-rebuild.sh REGION
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/config.sh"
r=$1; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; R=$W/cosigt-run/results; F=/moosefs/guarracino/impg-paper/genotype-human-full
D=$W/cosigt-mode/graph-$TAG/$r; mkdir -p "$D"; cd "$D"
if ! { [ -s time.tsv ] && grep -q "Query complete" query.log; }; then
log "start $r: impg $IMPG_GRAPH_BIN"
/usr/bin/time -f "$r\t%e\t%U\t%S\t%M" -o time.tsv "$IMPG_GRAPH_BIN" query -a "$R/minimap2/$C/$C.paf.gz" -i "$F/impg-index/$C.impg" \
  -r "grch38#1#$C:$ST-$EN" -d 200000 --subset-sequence-list "$F/graph/$r/subset.txt" \
  --sequence-files "$PART/$C.fa.gz" "$W/graph-ref/$C.grch38.fa.gz" -o gfa --force-large-region -O g.gfa -t 1 -v 1 > query.log 2>&1
fi
log "$r: $(grep -c '^S' g.gfa) nodes (4c9ab4f1 $(grep -c '^S' "$F/graph/$r/g.gfa")), $(grep -c '^P' g.gfa) paths, time $(cut -f2- time.tsv)"
GFA=$W/cosigt-mode/graph-$TAG OUT=$W/cosigt-mode/impg-graph-$TAG bash "$S/23-cosigt-mode-impg-graph.sh" "$r"
echo 0 > done
