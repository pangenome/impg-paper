#!/usr/bin/env bash
# One region of S288C chrV where PGGB -p 75 puts all 12 haplotypes on a node and the impg graph none of the 3
# S. kudriavzevii: where are the S. kudriavzevii homologs (impg query on the PGGB PAF), and does impg's FastGA PAF (raw,
# before the filter) align them to anything? Usage: 03-example.sh REGION   (on lambda01, after 01-build.sh)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=$ROOT/ci-tmp/sharing; R=$1; O=$W/example; mkdir -p "$O"
"$IMPG" query -a "$W/paf/pggb.p75.paf" -i "$O/pggb.p75.paf.impg" -r "$R" -d 1k -o bed -t 4 > "$O/homologs.bed" 2> "$O/query.log"
log "homologs of $R in the PGGB -p 75 PAF: $(wc -l < "$O/homologs.bed")"
cat "$O/homologs.bed" >&2
for p in raw filtered; do
  grep -E '^(CR85|IFO1802|ZP591)#' "$O/homologs.bed" | while read -r c s e rest; do
    n=$(awk -F'\t' -v c="$c" -v s="$s" -v e="$e" '($1 == c && $3 < e && $4 > s) || ($6 == c && $8 < e && $9 > s) {print ($1 == c ? $6 : $1)}' "$W/log/impg.fastga.debug/$p.paf" | sort | uniq -c | tr -s ' ' | paste -sd,)
    log "impg FastGA $p PAF: $c:$s-$e ($((e - s)) bp) aligned to: ${n:-nothing}"
  done
done
