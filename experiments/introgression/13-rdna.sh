#!/bin/bash
# chrXII rDNA of AIS: how much rDNA each AIS haplotype and each S. kudriavzevii outgroup assembly holds, whether the AIS copies are closer to
# S. cerevisiae or S. kudriavzevii rDNA, what yeast12 untangle reports there, and whether the yeast12 FastGA alignments cover it.
# rDNA unit: SGD R64 chrXII 451,575-460,711 (ETS2-1 start to NTS1-2 end, one 9,137 bp repeat). R64 comes from the SGD GFF, because
# S288C#0 (Yue 2017 assembly) has an N gap there. minimap2 runs with -f 100000 so that the repeated rDNA minimizers are not filtered.
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/rdna
mkdir -p $O
log "start: minimap2 $(minimap2 --version), bedtools $(bedtools --version)"
sgd_fasta
samtools faidx $W/sgd/R64.fa "chrXII:451575-460711" | sed '1s/.*/>rDNA_unit_R64/' > $O/unit.fa
samtools faidx $O/unit.fa
log "unit: $(cut -f2 $O/unit.fa.fai) bp, N bp $(grep -v '>' $O/unit.fa | tr -cd 'Nn' | wc -c)"
HAPS="S288C#0 AIS#1 AIS#2 CR85#0 IFO1802#0 ZP591#0 CBS432#0"
grep -E "^($(echo $HAPS | sed 's/ /#|/g')#)" $FA_ALL.fai | cut -f1 > $O/haps.contigs.txt
samtools faidx $FA_ALL -r $O/haps.contigs.txt > $O/haps.fa
samtools faidx $O/haps.fa
log "haplotype set: $(wc -l < $O/haps.contigs.txt) contigs, $(awk '{s+=$2} END{print s}' $O/haps.fa.fai) bp"
# every unit copy (and partial copy) on every contig
minimap2 -c -x asm20 -f 100000 -t $T -N 5000 -p 0.01 --secondary=yes $O/haps.fa $O/unit.fa > $O/unit.vs_haps.paf 2> $O/unit.vs_haps.log
log "unit hits: $(wc -l < $O/unit.vs_haps.paf) PAF records"
# rDNA span per contig (target intervals of unit hits >= 1 kb, merged across gaps <= 10 kb)
awk -F'\t' '$11>=1000{print $6"\t"$8"\t"$9}' $O/unit.vs_haps.paf | sort -k1,1 -k2,2n | bedtools merge -d 10000 -i - > $O/rdna.span.bed
cat $O/rdna.span.bed >&2
# 1 kb windows over the AIS spans, each compared with the S288C span and the S. kudriavzevii spans (minimap2 best identity per source)
grep -E '^(CR85#0|IFO1802#0|ZP591#0|CBS432#0)#' $O/rdna.span.bed | awk '{print $1":"$2+1"-"$3}' > $O/ref.regions.txt
log "S. kudriavzevii / S. paradoxus rDNA regions used as references: $(tr '\n' ' ' < $O/ref.regions.txt)"
# S. cerevisiae reference rDNA: the two R64 copies, chrXII 451,575-468,931
{ samtools faidx $W/sgd/R64.fa "chrXII:451575-468931" | sed '1s/.*/>R64#0#chrXII:451575-468931/'; samtools faidx $O/haps.fa -r $O/ref.regions.txt; } > $O/ref.rdna.fa
grep -E '^AIS#' $O/rdna.span.bed | bedtools makewindows -b - -w 1000 > $O/ais.windows.bed
awk '{print $1":"$2+1"-"$3}' $O/ais.windows.bed > $O/ais.windows.txt
samtools faidx $O/haps.fa -r $O/ais.windows.txt > $O/ais.windows.fa
minimap2 -c -x asm20 -f 100000 -t $T -N 200 -p 0.01 --secondary=yes $O/ref.rdna.fa $O/ais.windows.fa > $O/ais.windows.vs_ref.paf 2> $O/ais.windows.vs_ref.log
log "AIS windows $(wc -l < $O/ais.windows.bed), hits $(wc -l < $O/ais.windows.vs_ref.paf)"
python3 -I $S/13-rdna.py $O $Y12/fastga.none.paf/untangle $ROOT/align/yeast12/fastga/none/paf/aln/alignments.paf $SP_ALL > $O/rdna.log 2>&1
cat $O/rdna.log >&2
log "end"
