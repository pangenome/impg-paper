#!/usr/bin/env bash
# places.bed: sequence, start, end, place. Lines are in rising priority, compare.cpp gives each base the last one.
# chromosome_end and contig_end: 30 kb from each end of a sequence (contig_end: names with a _N suffix, pieces of a chromosome). mitochondrion: chrMT.
# Ty_LTR: copies of the R64 Ty and LTR features (experiments/sub48/ty, 01-run.sh). rDNA: copies of the R64 rDNA unit, chrXII 451,575 to 460,711 (35S, NTS2, 5S, NTS1).
# Usage: sbatch -p allnodes -w octopus02 -c 4 --mem 20G --wrap "bash 03-places.sh"
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; M=/moosefs/guarracino/tmp/impg-paper
T=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; mkdir -p $W/places; cd $W/places
trap 'touch "$W/03.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
zcat $M/quickcheck/ref/sgd/saccharomyces_cerevisiae.gff.gz | sed '1,/^##FASTA/d' > r64.fa
$T/samtools faidx r64.fa chrXII:451575-460711 > rdna.fa
[ "$(grep -v '^>' rdna.fa | tr -d '\n' | wc -c)" = 9137 ]
$T/minimap2 -c -x asm20 -P -t 4 $IN/sub48.fa rdna.fa > rdna.paf 2> rdna.err
{ awk -F'\t' -v OFS='\t' '{p = $1 ~ /_[0-9]+$/ ? "contig_end" : "chromosome_end"; e = $2 < 30000 ? $2 : 30000; print $1, 0, e, p; print $1, $2 - e, $2, p}' $IN/sub48.fa.fai
  awk -F'\t' -v OFS='\t' '$1 ~ /#chrMT/ {print $1, 0, $2, "mitochondrion"}' $IN/sub48.fa.fai
  awk -F'\t' -v OFS='\t' '$4 == "Ty" || $4 == "LTR" {print $1, $2, $3, "Ty_LTR"}' $M/ty48/out/repeats.bed
  awk -F'\t' -v OFS='\t' '$11 >= 500 && $10 >= 0.8 * $11 {print $6, $8, $9, "rDNA"}' rdna.paf; } > places.bed
for p in chromosome_end contig_end mitochondrion Ty_LTR rDNA; do
  log "$p: $(awk -v p=$p '$4 == p' places.bed | LC_ALL=C sort -k1,1 -k2,2n | $T/bedtools merge -i - | awk '{n += $3 - $2; k = substr($1, 1, index($1, "#")); if (!(k in h)) {h[k]; c++}} END {print n + 0 " bp in " c + 0 " samples"}')"
done
log "end"; touch "$W/03.done"
