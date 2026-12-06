#!/bin/bash
# Count copies of each candidate gene in every sequence of $FA (approximate match, identity >= 0.80).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
GENES="CUP1-1 ENA1 ASP3-1 MAL11 MAL12 MAL13 MAL31 MAL32 MAL33 ARR1 ARR2 ARR3 FLO1"
log "start copy counting, genes: $GENES"
mkdir -p $W/copies
cd $W/copies
printf '%s\n' $GENES | $TS xargs -P 16 -I{} sh -c "python3 -I $W/scripts/count_copies.py $SGD/saccharomyces_cerevisiae.gff.gz $FA {} 0.80 {}.tsv 2> {}.log"
for g in $GENES; do cat $g.log; done
awk 'FNR > 1 || NR == 1' $(printf '%s.tsv ' $GENES) > $W/copies.$(basename $FA .fa).tsv
log "copies per gene and haplotype"
awk -F'\t' 'NR > 1 {split($3, a, "#"); n[$1 "\t" a[1] "#" a[2]]++} END {for (k in n) print k "\t" n[k]}' $W/copies.$(basename $FA .fa).tsv | sort
log "end copy counting, $(($(wc -l < $W/copies.$(basename $FA .fa).tsv) - 1)) copies in $W/copies.$(basename $FA .fa).tsv"
