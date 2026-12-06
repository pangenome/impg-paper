#!/bin/bash
# impg refine on each candidate: gene span alone and gene span + 5 kb flanks, at merge distances 10k and 20k.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
IDX=$W/yeast7.fastga.paf.impg
O=$W/refine
mkdir -p $O
log "start refine"
printf 'candidate\tinput\tmerge_distance\tinput_region\trefined_region\tsupport_before\tsupport_after\tleft_ext_bp\tright_ext_bp\tspanning_haplotypes\n' > $W/refine.tsv
while IFS=$'\t' read -r ctg a b name gs ge; do
  for input in genes flanked; do
    if [ $input = genes ]; then R="$ctg:$gs-$ge"; else R="$ctg:$a-$b"; fi
    for d in 10k 20k; do
      p=$O/$name.$input.d$d
      $TS $IMPG refine -a $PAF -i $IDX -r "$R" -d $d --pansn-mode haplotype -t $T --support-output $p.support.bed > $p.tsv 2> $p.log
      row=$(grep -v '^#' $p.tsv)
      [ "$(echo "$row" | wc -l)" -eq 1 ]
      haps=$(cut -f1 $p.support.bed | cut -d'#' -f1,2 | sort -u | paste -sd, -)
      echo "$row" | awk -F'\t' -v n=$name -v i=$input -v d=$d -v r="$R" -v h="${haps:-none}" \
        'BEGIN {OFS = "\t"} {print n, i, d, r, $1 ":" $2 "-" $3, $5, $6, $7, $8, h}' >> $W/refine.tsv
      log "$name $input -d $d: $(tail -1 $W/refine.tsv)"
    done
  done
done < $W/screen/candidates.bed
log "end refine"
