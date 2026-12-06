#!/bin/bash
# impg refine on each candidate: gene span alone and gene span + 5 kb flanks, at merge distances 0, 10k and 20k.
# Usage: 04-refine.sh LABEL   (LABEL names the impg build, e.g. before = main without the refine fix, after = with it)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
LABEL=$1
COMMIT=$(impg_commit)
IDX=$W/$(basename $FA .fa).fastga.paf.${COMMIT:0:7}.impg
O=$W/refine/$LABEL
OUT=$W/refine.$LABEL.tsv
mkdir -p $O
log "start refine $LABEL: impg $COMMIT ($IMPG, $($IMPG --version)), candidates $W/screen/candidates.bed"
printf 'label\timpg_commit\tcandidate\tinput\tmerge_distance\tinput_region\trefined_region\tsupport_before\tsupport_after\tleft_ext_bp\tright_ext_bp\tspanning_haplotypes\n' > $OUT
while IFS=$'\t' read -r ctg a b name gs ge; do
  for input in genes flanked; do
    if [ $input = genes ]; then R="$ctg:$gs-$ge"; else R="$ctg:$a-$b"; fi
    for d in 0 10k 20k; do
      p=$O/$name.$input.d$d
      $TS $IMPG refine -a $PAF -i $IDX -r "$R" -d $d --pansn-mode haplotype -t $T --support-output $p.support.bed > $p.tsv 2> $p.log
      row=$(grep -v '^#' $p.tsv)
      [ "$(echo "$row" | wc -l)" -eq 1 ]
      haps=$(cut -f1 $p.support.bed | cut -d'#' -f1,2 | sort -u | paste -sd, -)
      echo "$row" | awk -F'\t' -v l=$LABEL -v c=${COMMIT:0:7} -v n=$name -v i=$input -v d=$d -v r="$R" -v h="${haps:-none}" \
        'BEGIN {OFS = "\t"} {print l, c, n, i, d, r, $1 ":" $2 "-" $3, $5, $6, $7, $8, h}' >> $OUT
      log "$LABEL $name $input -d $d: $(tail -1 $OUT)"
    done
  done
done < $W/screen/candidates.bed
log "end refine $LABEL: $(($(wc -l < $OUT) - 1)) rows in $OUT"
