#!/usr/bin/env bash
# Independent copy truth of the 6,624 yeast genes: minimap2 2.26 -x asm20 -c --eqx -f 0 -N 500 -p 0.1, gene sequences of S288C#0 (query) onto
# each of the 47 other sub48 haplotypes. 08-yeast-copies.py counts the copies. Usage: 06-yeast-copies.sh   (writes $W/yeast/copies/HAP.paf, done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
export MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2 FA48 CORES
O=$W/yeast/copies; mkdir -p $O; cd $O; rm -f done
awk -F'\t' '$2 == "gene" {print $5 ":" $6 + 1 "-" $7 "\t" $1}' $S/regions/regions.tsv > genes.tsv
samtools faidx $FA48 $(cut -f1 genes.tsv) > genes.fa
cut -f1 $FA48.fai | cut -d'#' -f1,2 | sort -u | grep -vx 'S288C#0' > haps.txt
xargs -P 24 -I{} bash -c 'set -euo pipefail; h={}; samtools faidx $FA48 $(awk -v h="$h#" "index(\$1, h) == 1 {print \$1}" $FA48.fai) > "$h.fa"; taskset -c $CORES $MM2 -x asm20 -c --eqx -f 0 -N 500 -p 0.1 -t 2 "$h.fa" genes.fa > "$h.paf" 2> "$h.err"; rm "$h.fa"' < haps.txt
log "copies: $(cat *.paf | wc -l) hits, $(ls *.paf | wc -l) haplotypes"
echo 0 > done
