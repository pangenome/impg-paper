#!/usr/bin/env bash
# Truth sets: impg query (same impg) on the FastGA and wfmash yeast11 PAFs for the 129 S288C#0 tiles and the allele regions, -d 0 (tiles, regions) and -d 10000 (regions).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 01-paf: impg $IMPG_COMMIT ($($IMPG --version))"
for al in fastga wfmash; do
  O=$W/out/paf/$al; mkdir -p $O/tiles $O/regions
  PAF=$D/paf/$al.paf
  log "$al: index $PAF ($(wc -l < $PAF) records)"
  $IMPG index -a $PAF -i $O/aln.impg -t 8 2> $O/index.err
  awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' $WIN | while IFS=$'\t' read -r i win; do
    $IMPG query -a $PAF -i $O/aln.impg -r "$win" -o bed -d 0 --sequence-files $FA -t 1 > $O/tiles/$i.bed 2> $O/tiles/$i.err
  done
  log "$al tiles: $(ls $O/tiles/*.bed | wc -l) files, $(cat $O/tiles/*.bed | wc -l) rows"
  tail -n +2 $W/regions.tsv | while IFS=$'\t' read -r name r rest; do
    for d in 0 10000; do
      $IMPG query -a $PAF -i $O/aln.impg -r "$r" -o bed -d $d --sequence-files $FA -t 1 > $O/regions/$name.d$d.bed 2> $O/regions/$name.d$d.err
    done
  done
  log "$al regions: $(ls $O/regions/*.d0.bed | wc -l) regions, $(cat $O/regions/*.d0.bed | wc -l) rows at -d 0"
done
log "end 01-paf"
