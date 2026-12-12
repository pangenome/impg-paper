#!/usr/bin/env bash
# Defect (c) extent: for every finished region graph of genotype-genes, the P-lines longer than the S288C#0 P-line.
# Usage: 06-c-affected.sh OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=$1; mkdir -p "$O"
python3 -I "$(dirname "$0")/c_affected.py" $(ls -d "$GG"/graph/{complex,all}/*/ | while read -r d; do [ -f "$d/done" ] && echo "$d"; done) > "$O/c_affected.tsv"
log "region graphs: $(tail -n +2 "$O/c_affected.tsv" | wc -l); with at least one P-line longer than S288C#0: $(awk -F'\t' 'NR > 1 && $6 > 0' "$O/c_affected.tsv" | wc -l); per set: $(awk -F'\t' 'NR > 1 {n[$1]++; if ($6 > 0) a[$1]++} END {for (s in n) printf "%s %d of %d; ", s, a[s], n[s]}' "$O/c_affected.tsv")"
