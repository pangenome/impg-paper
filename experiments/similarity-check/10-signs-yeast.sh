#!/usr/bin/env bash
# The signs of the axes on yeast: the same command 6 times on the windows of S288C chrI, chrIII and chrVI that need less than 7 GB, then 3 times with --polarize-n-prev 0.
# Usage: 10-signs-yeast.sh THREADS, on octopus02 after 02-impg.sh; writes tables/signs.yeast.tsv
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/signs; mkdir -p $O; log "start on $(hostname)"
awk -F'\t' 'NR == FNR {if ($2 == "hap") m[$1] = $7 / 1048576; next} $1 ~ /chr(I|III|VI)$/ {n++; if (m[$4] < 7) {print; k++}} END {print k " of " n " windows" > "/dev/stderr"}' $W/runs.tsv $W/bed/windows.bed > $O/yeast.bed
for k in on.1 on.2 on.3 on.4 on.5 on.6 off.1 off.2 off.3; do
  x=(); if [ ${k%.*} = off ]; then x=(--polarize-n-prev 0); fi
  timed signs.$k $IMPG similarity -a $PAF -i $IDX --sequence-files $FA -b $O/yeast.bed -d $D -t $1 --gfa-engine poa --delim '#' --delim-pos 2 --pca "${x[@]}" > $O/$k.tsv 2> $O/$k.log
done
$PY $W/scripts/signs.py runs $O on off | tee $W/tables/signs.yeast.tsv; log done
