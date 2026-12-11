#!/usr/bin/env bash
# paf_stats.py again on the 4 PAFs (the off-chromosome table gained the also_same_chrom columns during the run), then the
# README tables (summarize.py). Usage: 04-stats.sh   (on lambda01, after run-all.sh, 03-chrV.sh hapseeds_mm11, 02-timing.sh)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mapfile -t C < <(cut -d'|' -f1 <<< "$CONFIGS")
for cfg in "${C[@]}"; do python3 -I "$W/scripts/paf_stats.py" "$W/$cfg/aln/alignments.paf" "$SPECIES" "$FA.fai" "$W/$cfg/paf"; done
python3 -I "$W/scripts/summarize.py" "$W" "${C[@]}" > "$W/tables.md"
log "tables: $W/tables.md"
