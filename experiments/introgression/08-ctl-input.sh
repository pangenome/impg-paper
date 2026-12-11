#!/bin/bash
# Positive-control input: the haplotypes of ctl.haplotypes.txt (4 Alpechin strains, the Mexican agave CPI_1c, DBVPG6765, S288C,
# 11 S. paradoxus, 3 S. kudriavzevii) taken by name from scrap135-outgroups.fa, with the species table.
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
log "start input: $FA_ALL, haplotypes $S/ctl.haplotypes.txt"
mkdir -p $W/input
H=$S/ctl.haplotypes.txt
awk 'NR==FNR{h[$1]=1; next} {split($1,a,"#"); if ((a[1]"#"a[2]) in h) print $1}' $H $FA_ALL.fai > $W/input/ctl.contigs.txt
awk 'NR==FNR{h[$1]=1; next} ($1 in h)' $H $SP_ALL > $W/input/ctl.species.tsv
log "contigs $(wc -l < $W/input/ctl.contigs.txt), haplotypes in species table $(wc -l < $W/input/ctl.species.tsv) of $(wc -l < $H)"
[ "$(wc -l < $W/input/ctl.species.tsv)" -eq "$(wc -l < $H)" ]
for h in $(cat $H); do grep -q "^$h#" $W/input/ctl.contigs.txt || { log "no contig for $h"; exit 1; }; done
samtools faidx $FA_ALL -r $W/input/ctl.contigs.txt > $W/input/ctl.fa
samtools faidx $W/input/ctl.fa
log "ctl.fa: $(wc -l < $W/input/ctl.fa.fai) contigs, $(awk '{s+=$2} END{print s}' $W/input/ctl.fa.fai) bp"
cut -f2 $W/input/ctl.species.tsv | sort | uniq -c >&2
log "end input"
