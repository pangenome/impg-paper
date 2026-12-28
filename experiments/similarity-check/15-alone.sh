#!/usr/bin/env bash
# The same two haplotypes alone and among all 48: impg similarity of S288C and one other haplotype (--subset-sequence-list) against the row of
# the full run and against ksw2 (15-alone.py): every haplotype in the five gene regions, and in the windows every pair of one sequence each that
# differs from ksw2 by more than 0.01 (list of 09-identity.py). Usage: 15-alone.sh PROCESSES (up to 25 GB each); one pair: 15-alone.sh one REGION HAPLOTYPE
set -euxo pipefail
[ "$1" != one ] || set +x
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/alone
if [ "$1" = one ]; then
  awk -F'\t' -v r=$2 -v h=$3 '$4 == r {split($1, x, "#"); k = x[1] "#" x[2]; if (k == "S288C#0" || k == h) print $1}' $W/bed/{genes,windows}.d25k.bed | sort -u > $O/$2.$3.list
  r=$(awk -v n=$2 '$4 == n {print $1 ":" $2 "-" $3}' $W/bed/{genes,windows}.bed)
  $IMPG similarity -a $PAF -i $IDX --sequence-files $FA -r "$r" -d $D -t 1 --gfa-engine poa --delim '#' --delim-pos 2 --subset-sequence-list $O/$2.$3.list > $O/$2.$3.tsv 2> $O/$2.$3.log
  exit
fi
log "start on $(hostname)"; rm -rf $O; mkdir -p $O
awk -F'\t' '{split($1, x, "#"); k = x[1] "#" x[2]; if (k != "S288C#0" && !s[$4, k]++) print $4, k}' $W/bed/genes.d25k.bed > $O/genes.list
timed alone_genes xargs -P $(($1 < 6 ? $1 : 6)) -L 1 bash $W/scripts/15-alone.sh one < $O/genes.list
timed alone_windows xargs -P $1 -L 1 bash $W/scripts/15-alone.sh one < $L/alone.windows.list
timed alone_join $PY $W/scripts/15-alone.py $W $L
# Pairs of one homolog each that still differ from ksw2 by more than 0.01 when they are alone: the score of the alignment of impg against the best score
awk -F'\t' 'function a(x) {return x < 0 ? -x : x} NR > 1 && $3 == 1 && (a($7 - $8) > .01 || a($10 - $11) > .01) {print $1, $2}' $W/tables/b.alone.tsv > $O/ties.list
while read -r r h; do
  $IMPG query -a $PAF -i $IDX --sequence-files $FA -r "$(awk -v n=$r '$4 == n {print $1 ":" $2 "-" $3}' $W/bed/{genes,windows}.bed)" -d $D -t 1 -o maf --force-large-region --subset-sequence-list $O/$r.$h.list > $O/$r.$h.maf 2> $O/$r.$h.maf.log
  echo -e "$r $h\t$O/$r.$h.maf"
done < $O/ties.list > $O/ties.maf.list
$W/bin/pairs $1 < $O/ties.maf.list > $O/ties.tsv
awk -F'\t' -v OFS='\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; print "region", "haplotype", "matches_impg_alone", "matches_ksw2", "score_impg_alone", "score_ksw2"; next} {split($1, x, " "); print x[1], x[2], $c["msa_eq"], $c["af_eq"], $c["msa_score"], $c["af_score"]}' $O/ties.tsv > $W/tables/b.alone.scores.tsv
log "$(awk -F'\t' 'NR > 1 {n++; s += $5 == $6} END {print n " pairs, " s " with the same score"}' $W/tables/b.alone.scores.tsv)"
