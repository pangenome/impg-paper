#!/bin/bash
# Check the S. paradoxus / S. kudriavzevii calls at contig ends of yeast12 (07-fig5.sh): for the called segment and 10 kb flanks,
# identity to the nearest S. paradoxus, S. kudriavzevii and S. cerevisiae haplotype of scrap135-outgroups (minimap2 -x asm20, best hit per
# haplotype), and overlap with S288C X and Y' elements (SGD R64 GFF, sequences cut from S288C#0 and mapped onto the pieces).
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/endcalls
mkdir -p $O
log "start: minimap2 $(minimap2 --version), samtools $(samtools --version | head -1)"
# calls: name, contig, start, end (0-based half-open, from analysis/yeast12/fig5/introgression/segments.*.tsv)
cat > $O/calls.tsv <<'C'
CIH1_chrVI_1	CIH#1#chrVI_1	4000	14000
ABA0_chrXIII	ABA#0#chrXIII	910000	925000
ABA0_chrVII	ABA#0#chrVII	0	12000
C
grep -h -E 'CIH#1#chrVI_1|ABA#0#chrXIII|ABA#0#chrVII' $Y12/introgression/segments.*.tsv | awk -F'\t' '$12=="yes"' | sort -u >&2
: > $O/pieces.bed
while read -r n c s e; do
  L=$(awk -v c=$c '$1==c{print $2}' $Y12FA.fai)
  log "$n: $c:$s-$e, contig length $L"
  printf '%s\t%d\t%d\t%s.segment\n' $c $s $e $n >> $O/pieces.bed
  [ $s -gt 0 ] && printf '%s\t%d\t%d\t%s.left10k\n' $c $(( s>10000 ? s-10000 : 0 )) $s $n >> $O/pieces.bed
  [ $e -lt $L ] && printf '%s\t%d\t%d\t%s.right10k\n' $c $e $(( e+10000<L ? e+10000 : L )) $n >> $O/pieces.bed
done < $O/calls.tsv
cat $O/pieces.bed >&2
: > $O/pieces.fa
while read -r c s e n; do samtools faidx $Y12FA "$c:$((s+1))-$e" | sed "1s/.*/>$n/" >> $O/pieces.fa; done < $O/pieces.bed
samtools faidx $O/pieces.fa
# identity to every haplotype of scrap135-outgroups
[ -s $W/all.asm20.mmi ] || /usr/bin/time -v -o $O/mmi.time minimap2 -x asm20 -t $T -d $W/all.asm20.mmi $FA_ALL 2> $O/mmi.log
minimap2 -c -x asm20 -t $T -N 500 -p 0.01 --secondary=yes $W/all.asm20.mmi $O/pieces.fa > $O/pieces.vs_all.paf 2> $O/pieces.vs_all.log
log "pieces vs all: $(wc -l < $O/pieces.vs_all.paf) PAF records"
# the outgroups alone (20 haplotypes): with 156 S. cerevisiae haplotypes in the index, -N keeps the S. cerevisiae secondaries first
minimap2 -c -x asm20 -t $T -N 50 -p 0.01 --secondary=yes $ROOT/input/outgroups.fa $O/pieces.fa > $O/pieces.vs_out.paf 2> $O/pieces.vs_out.log
log "pieces vs outgroups: $(wc -l < $O/pieces.vs_out.paf) PAF records"
# SGD R64 sequence (the ##FASTA part of the SGD GFF): S288C#0 is the Yue 2017 assembly, not R64, so SGD coordinates apply only to R64
sgd_fasta
minimap2 -c -x asm20 -t $T $W/sgd/R64.fa $O/pieces.fa > $O/pieces.vs_sgd.paf 2> $O/pieces.vs_sgd.log
log "pieces vs R64: $(wc -l < $O/pieces.vs_sgd.paf) PAF records"
zcat $GFF | awk -F'\t' '$3=="X_element"||$3=="Y_prime_element"{match($9,/Name=[^;]+/); print $1"\t"$4-1"\t"$5"\t"$3"|"substr($9,RSTART+5,RLENGTH-5)}' > $O/sgd.xy.bed
log "SGD elements: $(cut -f4 $O/sgd.xy.bed | cut -d'|' -f1 | sort | uniq -c | tr '\n' ' ')"
: > $O/sgd.xy.fa
while read -r c s e n; do samtools faidx $W/sgd/R64.fa "$c:$((s+1))-$e" | sed "1s/.*/>$n/" >> $O/sgd.xy.fa; done < $O/sgd.xy.bed
minimap2 -c -x asm20 -t $T -N 50 -p 0.01 --secondary=yes $O/pieces.fa $O/sgd.xy.fa > $O/xy.vs_pieces.paf 2> $O/xy.vs_pieces.log
log "X/Y' elements on pieces: $(wc -l < $O/xy.vs_pieces.paf) PAF records"
python3 -I $S/12-endcalls.py $O $SP_ALL $GFF > $O/endcalls.log 2>&1
cat $O/endcalls.log >&2
log "end"
