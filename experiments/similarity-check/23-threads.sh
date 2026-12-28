#!/usr/bin/env bash
# The paper runs impg similarity with 32 threads (yeast235/05-region.sh), and we ran it with one: the rows of both commands of the paper with
# -t 8 against ours, in the five gene regions. Usage: 23-threads.sh (up to 131 GB); one command on one region: 23-threads.sh one REGION hap|pca; the table alone: 23-threads.sh table
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/threads
if [ "${1:-}" = one ]; then
  x=(); if [ $3 = pca ]; then x=(--pca); fi
  $IMPG similarity -a $PAF -i $IDX --sequence-files $FA -r "$(awk -v n=$2 '$4 == n {print $1 ":" $2 "-" $3}' $W/bed/genes.bed)" -d $D -t 8 --gfa-engine poa --delim '#' --delim-pos 2 "${x[@]}" > $O/$2.$3 2> $O/$2.$3.log; exit
fi
mkdir -p $O; log "start on $(hostname)"
[ "${1:-}" = table ] || for p in hap pca; do timed threads_$p xargs -P 5 -I{} bash $W/scripts/23-threads.sh one {} $p < <(cut -f4 $W/bed/genes.bed); done
{ echo -e "region\tcommand\trows\trows_only_in_one"
  for p in hap pca; do for n in $(cut -f4 $W/bed/genes.bed); do echo -e "$n\t$p\t$(($(wc -l < $O/$n.$p) - 1))\t$(comm -3 <(sort $O/$n.$p) <(sort $L/impg/$n/$p) | wc -l)"; done; done; } | tee $W/tables/threads.tsv
