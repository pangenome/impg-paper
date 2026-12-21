#!/usr/bin/env bash
# Local identity of each region to each haplotype: minimap2 -x asm20 -c --eqx, the 7,191 S288C#0 region sequences (query)
# onto each of the 47 other haplotypes (target). 04-classify.py takes the best record on the truth contig that overlaps the
# truth homolog span. Usage: 03-identity.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2      # minimap2 2.26-r1175, as the truth
mkdir -p $W/ident
log "start identity: $($MM2 --version), regions $(wc -l < $W/regions/regions.bed)"
awk -F'\t' '{print $1":"$2+1"-"$3}' $W/regions/regions.bed > $W/ident/regions.list
samtools faidx $S/hap/S288C#0.fa -r $W/ident/regions.list | awk -v names=<(cut -f4 $W/regions/regions.bed) \
  'BEGIN {while ((getline n < names) > 0) nm[++i] = n} /^>/ {print ">" nm[++j]; next} {print}' > $W/ident/regions.fa
[ "$(grep -c '>' $W/ident/regions.fa)" = "$(wc -l < $W/regions/regions.bed)" ]
grep -vx 'S288C#0' $S/hap/haplotypes.txt | taskset -c $CORES xargs -P 8 -I{} sh -c \
  "[ -s $W/ident/{}.paf ] || { $MM2 -x asm20 -c --eqx -t 4 $S/hap/{}.fa $W/ident/regions.fa > $W/ident/{}.paf.tmp 2> $W/ident/{}.log && mv $W/ident/{}.paf.tmp $W/ident/{}.paf; }"
for h in $(grep -vx 'S288C#0' $S/hap/haplotypes.txt); do log "identity $h: $(wc -l < $W/ident/$h.paf) records, $(cut -f1 $W/ident/$h.paf | sort -u | wc -l) regions"; done
log "end identity"
