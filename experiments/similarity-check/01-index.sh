#!/usr/bin/env bash
# Index of sub48.paf, the 10 kb windows of the 16 nuclear chromosomes of S288C, and the homologs of every region as BED.
# Usage: sbatch -p highmem -w octopus02 -c 24 --mem 100G --wrap "bash $W/scripts/01-index.sh"
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
rm -f $W/01.done $W/01.failed; trap 'touch $W/01.failed' ERR
mkdir -p $W/index $W/logs $W/bed $W/bin; cp $IMPG0 $BUILD/gfaffix $W/bin/; cmp $IMPG0 $BUILD/impg
log "start on $(hostname), $($IMPG --version), $(cat $(dirname $IMPG0)/BUILD.txt)"; md5sum $W/bin/* >&2
timed index $IMPG index -a $PAF -i $IDX --sequence-files $FA -t 24 2> $W/logs/index.log
# the last window of a chromosome joins the previous one when it is shorter than 101 bp, the minimum of impg query
awk -F'\t' '$1 ~ /^S288C#0#chr/ && $1 !~ /chrMT$/ {for (s = 0; s < $2; s = e) {e = (s + 10101 > $2 ? $2 : s + 10000); print $1 "\t" s "\t" e "\tw" ++n}}' $FA.fai > $W/bed/windows.bed
cut -f1-4 $GENES > $W/bed/genes.bed
log "$(wc -l < $W/bed/windows.bed) windows, $(awk '{s += $3 - $2} END {print s}' $W/bed/windows.bed) bp, $(wc -l < $W/bed/genes.bed) gene regions"
for s in genes windows; do
  timed bed.$s $IMPG query -a $PAF -i $IDX --sequence-files $FA -b $W/bed/$s.bed -d $D -o bed -t 24 > $W/bed/$s.d25k.bed 2> $W/logs/bed.$s.log
  timed bed0.$s $IMPG query -a $PAF -i $IDX --sequence-files $FA -b $W/bed/$s.bed --no-merge --consider-strandness -o bed -t 24 > $W/bed/$s.raw.bed 2> $W/logs/bed0.$s.log
  # unmerged alignments: region, sequence, its start, end and strand, and the part of the region they cover
  timed cov.$s $IMPG query -a $PAF -i $IDX --sequence-files $FA -b $W/bed/$s.bed --no-merge -o paf -t 24 2> $W/logs/cov.$s.log | awk -F'\t' -v OFS='\t' '{n = ""; for (i = 13; i <= NF; i++) if ($i ~ /^an:Z:/) n = substr($i, 6); if (n == "") exit 1; print n, $1, $3, $4, $5, $8, $9}' > $W/bed/$s.cov.tsv
  log "$s: $(wc -l < $W/bed/$s.d25k.bed) homologs at -d $D, $(wc -l < $W/bed/$s.raw.bed) unmerged, $(wc -l < $W/bed/$s.cov.tsv) alignments"
done
touch $W/01.done; log done
