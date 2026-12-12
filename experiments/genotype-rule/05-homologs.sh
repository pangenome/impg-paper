#!/usr/bin/env bash
# Homolog intervals of every region of a gene set on the FastGA PAF (impg query, blocks merged within 200 kb as COSIGT's
# rules/impg.smk), used only to label a called candidate as on the region's homolog axis or elsewhere in the analysis.
# Writes $R/cand/SET/homologs.tsv: region, contig, start, end.
# Usage: 05-homologs.sh SET BIN
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SET=$1; BIN=$2; O=$R/cand/$SET; mkdir -p "$O"
log "start homologs $SET: $BIN ($("$BIN" --version)), PAF $FASTGA_PAF"
: > "$O/homologs.tsv"
while IFS=$'\t' read -r c s e _; do
  taskset -c "$CORES" "$BIN" query -a "$FASTGA_PAF" -i "$GG/regions/fastga.impg" -r "S288C#0#$c:$s-$e" -d 200000 -o bed 2>> "$O/homologs.log" \
    | awk -F'\t' -v OFS='\t' -v r="${c}_${s}_${e}" '{print r, $1, $2, $3}' >> "$O/homologs.tsv"
done < "$GG/regions/$SET.refined.bed"
log "end homologs $SET: $(wc -l < "$O/homologs.tsv") intervals in $(cut -f1 "$O/homologs.tsv" | sort -u | wc -l) regions"
